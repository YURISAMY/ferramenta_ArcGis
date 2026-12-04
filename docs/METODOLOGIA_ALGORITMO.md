# Metodologia e Lógica Interna do Algoritmo: Guia Intuitivo e Técnico

Este documento explica, passo a passo e sem "caixa-preta", como o algoritmo implementado em `FerramentaRioPrincipal.pyt` e `script_original_standalone.py` extrai os rios principais e as métricas morfométricas de uma bacia hidrográfica a partir de um **Modelo Digital de Elevação preenchido (`Fill`)** e de um **raster de acumulação de fluxo (`FlowAccumulation`)**.

---

## Visão Geral: Por que não rodar um `FlowDirection` comum?

Na hidrologia computacional clássica, usamos o modelo **D8** (*8-Direction Flow Model*): a grade do mapa é vista como um tabuleiro de pixels quadrados onde cada célula tem **8 vizinhos imediatos** (4 ortogonais — Norte, Sul, Leste, Oeste — com passo de $30\text{ m}$, e 4 diagonais com passo de $30\sqrt{2} \approx 42,43\text{ m}$). A regra D8 diz que **100% da água de um pixel escoa para apenas um desses 8 vizinhos**, formando uma árvore convergente sem bifurcações.

Quando trabalhamos com recortes de bacias que já possuem um **MDE preenchido** (`fill`) e um raster de **Acumulação de Fluxo** (`flowacc`) validados, mas que também contêm **espelhos d'água de açudes e reservatórios**, a superfície da água parada é **completamente plana** (todos os pixels dentro do lago têm exatamente a mesma altitude $z$). Se rodarmos um `FlowDirection` comum apenas olhando para a altura do terreno, a declividade empata em zero para todos os lados dentro do açude e pode quebrar a rede de drenagem.

Para resolver isso, o algoritmo realiza uma **engenharia reversa determinística** em **5 blocos lógicos**: em vez de tentar adivinhar a drenagem do zero, ele usa o `FlowAccumulation` já validado da bacia para reconstruir exatamente para qual vizinho cada pixel desaguou e, em seguida, extrai os rios principais de toda a bacia e de cada sub-bacia em tempo linear ($O(N)$).

---

## Bloco 1 — Ingestão, Limpeza do Tabuleiro e Indexação Linear (1D)

Os rasters de entrada (`fill_pentecoste.tif` e `flowacc_pentecoste.tif`) são matrizes 2D gigantes (milhões de linhas e colunas), mas boa parte dessa matriz retangular fica fora do contorno da bacia (células `NoData`).

1. **Leitura dos Rasters e Filtro de Células Válidas:** Os arquivos `fill` (altitudes $z$) e `flowacc` (acumulação de fluxo) são convertidos para matrizes NumPy (`float64`), descartando tudo que for `NoData` e mantendo apenas os pixels reais dentro da bacia (no caso de Pentecoste, mais de **3,42 milhões de células** de $30\text{ m} \times 30\text{ m}$).
2. **Mapeamento 2D $\rightarrow$ 1D (`posicao_no_grafo`):** Cada pixel válido ganha um número de identificação único de `0` até $N-1$, transformando o mapa 2D em vetores 1D contíguos na memória. Isso permite que o NumPy processe milhões de pixels em frações de segundo.
3. **Vetor de Correspondência (`celula_jusante`):** Como no modelo D8 cada pixel deságua em **no máximo 1** vizinho, toda a rede hidrográfica ramificada da bacia (com milhares de nascentes e confluências convergindo para o exutório) pode ser armazenada em um único vetor 1D de ponteiros para o nó pai (`celula_jusante[i] = destino`):

```text
Nascente 0 ──┐
Nascente 1 ──┼──► Confluência 3 ──► Exutório 4
Nascente 2 ──┘
```

Na memória 1D, essa árvore ramificada vira apenas uma lista de correspondência (`ID origem -> ID destino`):
* `celula_jusante[0] = 3`
* `celula_jusante[1] = 3`
* `celula_jusante[2] = 3`
* `celula_jusante[3] = 4`
* `celula_jusante[4] = -1` (raiz / exutório final)

---

## Bloco 2 — Reconstrução da Árvore D8 e o Caso dos Espelhos d'Água

Agora precisamos descobrir, para cada pixel `c`, **para qual dos seus 8 vizinhos a água vai**. Para isso, o algoritmo aplica três filtros sucessivos:

### 1. Poda pelos Vizinhos Mais Baixos (`A_vizinho > A_atual`)
Olhando os 8 vizinhos ao redor do pixel atual:
* Como o escoamento é convergente, quem está a jusante (mais abaixo no terreno) necessariamente acumula mais fluxo. Se um vizinho tem **acumulação de fluxo maior** que o pixel atual (`A_vizinho > A_atual`), significa fisicamente que ele está mais abaixo no terreno.
* Ao exigir `A_vizinho > A_atual`, a grande maioria dos 8 vizinhos (quem está encosta acima ou nas laterais) já é eliminada logo de cara — sobrando geralmente apenas **1, 2 ou no máximo 3 candidatos** na direção da descida.

### 2. Desempate e Ordenação pela Declividade
Entre esses poucos candidatos que sobraram, calcula-se a declividade descendente:
$$\text{declividade} = \frac{z_{\text{atual}} - z_{\text{vizinho}}}{\Delta s}$$
Os candidatos são ordenados da maior para a menor declividade (`n0`, `n1`, `n2`, `n3`). Na imensa maioria do terreno inclinado normal, o candidato `n0` (maior declividade) já é escolhido diretamente como o próximo nó do grafo.

### 3. Engenharia Reversa da Soma (Solução para Espelhos d'Água / Áreas Planas)
E quando a água entra no **espelho plano de um açude**?
* Lá dentro, todos os pixels vizinhos têm a mesma altitude (ex.: $z = 120,0\text{ m}$), então a declividade empata em `0.0` para todos os candidatos.
* Para desempatar sem quebrar a árvore nem criar ciclos, o algoritmo usa a **conservação de massa do `FlowAcc`**: no raster original, o valor de `FlowAcc` de um pixel de destino é o resultado da soma de todos os afluentes que desaguaram nele, sendo que cada célula entrega o que já acumulou somado a $+1$ (ela própria): $\text{entrega} = \text{FlowAcc}[c] + 1$.
* O algoritmo processa as células da **maior acumulação para a menor** (`ordem_decrescente`, dos canais principais para as bordas). Quando o pixel atual `c` testa seu 1º destino candidato (`nd0`), ele subtrai `FlowAcc[c] + 1` da capacidade disponível daquele destino (`R_lista[nd0]`):
  * **Se couber (`R_lista[nd0] >= FlowAcc[c] + 1`):** A conexão é confirmada e o valor é descontado do destino.
  * **Se não couber (o 1º destino já teve toda a sua soma preenchida por outros afluentes):** O algoritmo **pula para o 2º candidato** (`nd1`, depois `nd2`, `nd3`) da lista ordenada e faz o mesmo teste.
  * **Exemplo numérico:** Suponha um pixel destino **D1** com `FlowAcc = 10` em uma área plana. Se o **Afluente X** (`FlowAcc = 6`, entrega `7`) se conecta em **D1**, restam `3` unidades (`10 - 7 = 3`) a serem explicadas em **D1**. Se logo depois o **Afluente Y** (`FlowAcc = 5`, entrega `6`) tentar entrar em **D1**, o algoritmo bloqueia (`6 > 3`, pois $7 + 6 = 13$ violaria o `10` original) e redireciona **Y** para o seu 2º candidato (**D2**). Em seguida, um **Afluente Z** (`FlowAcc = 2`, entrega `3`) fecha exatamente a conta de **D1** ($7 + 3 = 10$).
  * **Rede de segurança (*fallback*):** Caso em algum empate extremo nenhum candidato tenha folga na soma, o código força deterministicamente a conexão no 1º candidato (`nd0`, que tem `A_vizinho > A_atual`), garantindo que nenhum pixel fique órfão, que o fluxo nunca pare e que não se formem ciclos.

### 4. Resultado na Memória (`celula_jusante`)
No final do Bloco 2, toda a rede de drenagem — com milhares de nascentes e ramificações convergindo para o exutório — está armazenada na lista de correspondência 1D `celula_jusante`, onde o **índice `i`** é o ID do pixel atual e **`celula_jusante[i]`** é o ID do único pixel de destino onde ele deságua.

---

## Bloco 3 — Programação Dinâmica em Ordem Topológica ($O(N)$)

Com a árvore `celula_jusante` montada, poderíamos tentar seguir cada nascente até o exutório para descobrir qual rio é mais longo — mas isso levaria uma eternidade repetindo os mesmos trechos de canal. O Bloco 3 resolve tudo em **uma única passada ($O(N)$)** usando **Ordem Topológica + Programação Dinâmica**:

1. **Ordem Topológica (`ordem_montante_para_jusante`):** O código ordena todos os pixels da **menor acumulação para a maior** (`0, 1, 2...`). Como a água sempre corre para quem tem acumulação maior, essa fila garante matematicamente que toda célula a montante seja calculada antes da célula a jusante.
2. **O Filtro Eliminatório nas Confluências (`max`):** Cada pixel `i` empurra sua distância acumulada para o seu destino `j = celula_jusante[i]`:
   $$\text{comprimento}[j] = \max\Big(\text{comprimento}[j],\; \text{comprimento}[i] + \Delta s_i\Big)$$
   Quando dois riachos se encontram em um mesmo pixel `j`, a função `max()` retém automaticamente apenas o recorde do braço mais longo e descarta o braço menor ali mesmo.
3. **Dois Recordes Calculados Simultaneamente — Global (`Lmont`) vs. Local (`Llfp`):**
   * **`maior_comprimento_a_montante` (`Lmont`):** Propaga a distância continuamente sem parar nas fronteiras das sub-bacias (mede desde a nascente mais distante de toda a bacia até aquele pixel).
   * **`maior_comprimento_local` (`Llfp`):** Só repassa a distância se o destino pertencer à **mesma sub-bacia** (`rotulo[j] == rotulo[i]`), reiniciando a contagem ao cruzar a fronteira de um polígono e medindo o maior percurso interno de cada sub-bacia isolada.
4. **Índice Invertido:** Como `celula_jusante` só aponta para baixo (montante $\rightarrow$ jusante), ao final do bloco constrói-se um índice invertido (`origens`, `destinos`, `inicio_montante`, `fim_montante` via `np.searchsorted`) que permite consultar instantaneamente quais pixels afluentes deságuam em qualquer pixel `c` durante a subida do rio.

---

## Bloco 4 — Segmentação por Sub-bacias, Topologia e *Backtracking*

Agora o algoritmo cruza a árvore de drenagem com os polígonos das sub-bacias (`subbacias_pg_cop_revised_734.shp`):

1. **Carimbo dos Polígonos (`PolygonToRaster` / `rotulo`):** Os polígonos são convertidos para uma grade alinhada exatamente ao MDE (`snapRaster` e `extent`). Todos os pixels que caem dentro da sub-bacia `k` recebem a etiqueta `rotulo = k` (correspondente ao `gridcode`).
2. **Exutório e Conectividade entre Sub-bacias (`sub_jus` e `n_mont`):**
   * Dentro de cada sub-bacia `k`, o pixel com o **maior `FlowAcc`** é identificado como o seu **exutório** (o funil por onde toda a água daquela sub-bacia sai).
   * Olhando em `celula_jusante[exutorio]` para qual pixel a água vai logo após sair, e lendo o `rotulo` desse pixel de destino, descobrimos em qual sub-bacia (**`sub_jus`**) a sub-bacia `k` deságua.
   * Contando quantas sub-bacias têm `sub_jus == k`, obtemos **`n_mont`** (o número de sub-bacias afluentes a montante que deságuam diretamente em `k`).
3. **Subindo o Rio Pixel a Pixel (*Backtracking*):**
   Como toda a física do relevo (altitudes e declividades) já foi embutida no grafo nos Blocos 2 e 3, para desenhar a linha do rio não precisamos mais recalcular alturas — basta partir do **exutório de `k`** e subir usando o índice invertido:
   * **Tipo `1-nascente` (cabeceira):** Ocorre quando nenhuma sub-bacia deságua em `k` (`n_mont == 0`) ou quando o canal principal nasce internamente. O algoritmo sobe mantendo-se dentro de `rotulo == k` e escolhendo sempre o vizinho afluente com maior `maior_comprimento_local + passo`, até atingir o pixel de **`nascente`**.
   * **Tipo `2-atravessa` (rio de passagem):** Ocorre quando `n_mont > 0` e o rio principal vem de uma sub-bacia a montante e apenas atravessa `k`. Partindo do exutório, o algoritmo sobe escolhendo sempre o vizinho afluente de **maior `FlowAcc`** até dar o primeiro passo que cruza a fronteira (`rotulo != k`). O último pixel visitado ainda dentro de `k` é registrado como o ponto de **`entrada`**, e o comprimento `L_km` mede exatamente esse trecho interno (`entrada` $\rightarrow$ `exutorio`).

---

## Bloco 5 — Métricas Físicas, Auditoria (`qc_pct`) e Exportação

Por fim, o código transforma cada lista de pixels traçada em dados geográficos e tabelas prontas para análise:

1. **Métricas Morfométricas:**
   * **`L_km`:** Soma real dos passos ortogonais ($30\text{ m}$) e diagonais ($42,43\text{ m}$) ao longo do rio principal da sub-bacia, convertida em quilômetros.
   * **`z_ini` e `z_fim`:** Altitudes lidas no MDE preenchido exatamente no ponto inicial (`nascente` ou `entrada`) e no `exutorio`.
   * `decl_m_km`: Declividade média do canal em metros por quilômetro:

$$\mathrm{decl\_m\_km} = \frac{z_{\mathrm{ini}} - z_{\mathrm{fim}}}{L_{\mathrm{km}}}$$

2. **Controle de Qualidade (`qc_pct`):** Calcula a porcentagem de células dentro de cada sub-bacia `k` que efetivamente drenam (pela árvore D8 reconstruída) até o exutório da própria sub-bacia — funcionando como uma auditoria automática do encaixe geométrico entre o traçado vetorial dos polígonos e o relevo do MDE.
3. **Georreferenciamento e Saídas:** Converte os índices `(linha, coluna)` de cada caminho para coordenadas métricas projetadas `(X, Y)` no sistema de referência do MDE (`SpatialReference`) e exporta:
   * `rios_principais_subbacias.shp` (polilinhas dos rios principais por sub-bacia)
   * `pontos_rios_subbacias.shp` (pontos notáveis: `nascente`, `entrada` e `exutorio`)
   * `rio_principal_bacia.shp` (polilinha contínua do rio principal da bacia inteira, quando habilitado)
   * `rios_principais_subbacias.xlsx` (planilha completa com aba `rios_subbacias` e aba metodológica `leia-me`)
