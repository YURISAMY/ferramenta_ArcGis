# Metodologia do algoritmo

Este documento explica como o algoritmo implementado em `FerramentaRioPrincipal.pyt` e `script_original_standalone.py` extrai os rios principais e as métricas morfométricas de uma bacia hidrográfica a partir de um MDE preenchido (`fill`) e de um raster de acumulação de fluxo (`flowacc`).

---

## Visão geral: por que reconstruir o grafo D8

Na hidrologia computacional, o **modelo D8** (*8-Direction Flow Model*) representa o escoamento superficial em uma grade raster assumindo que toda a água de uma célula drena para apenas um dos seus 8 vizinhos adjacentes. Quatro vizinhos são ortogonais (Norte, Sul, Leste e Oeste, com passo de $30\text{ m}$) e quatro são diagonais (com passo de $30\sqrt{2} \approx 42,43\text{ m}$). Dessa forma, a drenagem forma uma árvore convergente sem bifurcações.

Quando trabalhamos com recortes de bacias que já possuem um MDE preenchido (`fill`) e uma acumulação de fluxo (`flowacc`) validados, rodar um `FlowDirection` padrão do zero pode gerar inconsistências em áreas planas, como o espelho d'água de açudes e reservatórios. Nessas regiões, todas as células vizinhas têm a mesma altitude ($z$) e a declividade empata em zero.

Para contornar esse problema, o algoritmo não tenta descobrir a drenagem do zero. Ele parte do `FlowAccumulation` já validado e reconstrói, a partir dele, para qual vizinho cada célula deságua. Em seguida, extrai os rios principais de toda a bacia e de cada sub-bacia em tempo linear ($O(N)$). O processo tem cinco blocos.

![Três camadas de entrada alinhadas](img/tres_camadas.svg)

---

## Bloco 1: leitura dos rasters e indexação em 1D

Os rasters de entrada (`fill_pentecoste.tif` e `flowacc_pentecoste.tif`) são matrizes 2D com milhões de linhas e colunas, mas boa parte da grade fica fora do contorno da bacia e contém apenas `NoData`.

O código lê os dois arquivos e os converte em matrizes NumPy (`float64`), descartando as células `NoData`. Apenas as células válidas dentro da bacia permanecem na memória (no caso de Pentecoste, mais de 3,42 milhões de células de $30\text{ m} \times 30\text{ m}$).

Em seguida, cada célula válida recebe um identificador único, de `0` a $N-1$, armazenado em `posicao_no_grafo`. Com isso, o mapa 2D vira vetores 1D contíguos na memória, o que facilita e acelera o processamento com NumPy.

Como no modelo D8 cada célula deságua em no máximo um vizinho, toda a rede de drenagem da bacia, com suas nascentes e confluências, cabe em um único vetor 1D chamado `celula_jusante`, onde `celula_jusante[i]` guarda o identificador do destino da célula `i`.

```text
Nascente 0 ──┐
Nascente 1 ──┼──► Confluência 3 ──► Exutório 4
Nascente 2 ──┘
```

Na memória 1D, essa árvore é representada como uma lista de correspondência (`ID origem -> ID destino`):
* `celula_jusante[0] = 3`
* `celula_jusante[1] = 3`
* `celula_jusante[2] = 3`
* `celula_jusante[3] = 4`
* `celula_jusante[4] = -1` (raiz ou exutório final)

---

## Bloco 2: reconstrução da árvore D8 e áreas planas

Para definir para qual dos 8 vizinhos cada célula `c` aponta, o algoritmo aplica três etapas em sequência.

### 1. Poda pela acumulação (`A_vizinho > A_atual`)

Como o escoamento é convergente, uma célula a jusante acumula mais fluxo do que a célula a montante. Ao exigir que o vizinho tenha acumulação estritamente maior que a célula atual (`A_vizinho > A_atual`), os vizinhos de encosta acima ou laterais são descartados logo no início. Na prática, sobram de 1 a 3 candidatos na direção da descida.

### 2. Ordenação pela declividade

Entre os candidatos que restaram, o código calcula a declividade descendente:

$$\text{declividade} = \frac{z_{\text{atual}} - z_{\text{vizinho}}}{\Delta s}$$

Os candidatos são ordenados da maior para a menor declividade (`n0`, `n1`, `n2`, `n3`). Em terreno inclinado normal, o primeiro candidato (`n0`, de maior declividade) costuma ser escolhido diretamente como o próximo nó do grafo.

![Como a ferramenta decide por onde o rio passa](img/passo_a_passo_rio_principal.svg)

### 3. Conservação de massa em espelhos d'água

Dentro de um espelho d'água, o problema é outro. Todas as células vizinhas têm a mesma altitude (por exemplo, $z = 120,0\text{ m}$), então a declividade é `0.0` para todos os candidatos e não serve para desempatar.

Para resolver o empate sem quebrar a árvore nem criar ciclos, o algoritmo usa a conservação de massa do `FlowAccumulation`. No raster original, a acumulação de uma célula de destino é a soma do fluxo entregue por todos os seus afluentes. Cada célula `c` entrega para o seu destino o que já acumulou mais ela própria ($\text{entrega} = \text{FlowAcc}[c] + 1$).

O algoritmo percorre as células em ordem decrescente de acumulação (`ordem_decrescente`), dos canais principais para as bordas. Ao testar o primeiro candidato (`nd0`), ele verifica se a capacidade disponível daquele destino (`R_lista[nd0]`) ainda comporta a entrega (`R_lista[nd0] >= FlowAcc[c] + 1`). Se couber, a conexão é confirmada e o valor é descontado de `R_lista[nd0]`. Se não couber, o destino já teve sua soma preenchida por outros afluentes, então o algoritmo testa o segundo candidato (`nd1`) e assim por diante (`nd2`, `nd3`).

Por exemplo, considere uma célula destino **D1** com `FlowAcc = 10` em uma área plana. Se o **Afluente X** (`FlowAcc = 6`, entrega `7`) se conecta a **D1**, restam `3` unidades (`10 - 7 = 3`) disponíveis em **D1**. Se em seguida o **Afluente Y** (`FlowAcc = 5`, entrega `6`) tentar entrar em **D1**, o algoritmo bloqueia a conexão porque `6 > 3` (a soma $7 + 6 = 13$ passaria do `10` original) e redireciona **Y** para o seu segundo candidato (**D2**). Depois, um **Afluente Z** (`FlowAcc = 2`, entrega `3`) fecha a conta de **D1** ($7 + 3 = 10$).

Caso em algum empate nenhum candidato tenha folga na soma, o código aplica um *fallback* e conecta a célula ao primeiro candidato (`nd0`), que ainda satisfaz `A_vizinho > A_atual`. Isso evita células órfãs, mantém o fluxo sempre para acumulação crescente e impede a formação de ciclos.

Ao final do Bloco 2, toda a rede de drenagem está armazenada no vetor `celula_jusante`.

---

## Bloco 3: maior caminho em ordem topológica

Com o vetor `celula_jusante` pronto, seria possível seguir cada nascente até o exutório para achar o maior caminho (*longest flow path*), mas isso repetiria os mesmos trechos de canal milhares de vezes. O algoritmo evita esse custo calculando tudo em uma única passada ($O(N)$) com ordenação topológica e programação dinâmica.

Primeiro, o código ordena todas as células da menor acumulação para a maior (`ordem_montante_para_jusante`). Como a água corre sempre para acumulações maiores, essa ordem garante que toda célula a montante seja processada antes da célula a jusante.

Percorrendo a lista de cima para baixo, cada célula `i` atualiza o seu destino `j = celula_jusante[i]`:

$$\text{comprimento}[j] = \max\Big(\text{comprimento}[j],\; \text{comprimento}[i] + \Delta s_i\Big)$$

Quando dois canais se encontram em uma confluência `j`, a função `max()` mantém apenas o maior comprimento acumulado e descarta o menor.

Dois comprimentos são calculados ao mesmo tempo durante essa passada:
* **`maior_comprimento_a_montante` (`Lmont`):** propaga a distância continuamente sem parar nas divisas das sub-bacias, medindo o percurso desde a nascente mais distante da bacia até a célula.
* **`maior_comprimento_local` (`Llfp`):** só repassa a distância se o destino pertencer à mesma sub-bacia (`rotulo[j] == rotulo[i]`), reiniciando a contagem ao cruzar a fronteira de um polígono e medindo o maior percurso interno de cada sub-bacia.

Por fim, como `celula_jusante` só aponta de montante para jusante, o código monta um índice invertido (`origens`, `destinos`, `inicio_montante`, `fim_montante` via `np.searchsorted`). Essa estrutura permite consultar rapidamente quais células afluentes deságuam em qualquer célula `c` durante a etapa seguinte.

---

## Bloco 4: segmentação por sub-bacias e *backtracking*

Neste bloco, a árvore de drenagem é cruzada com os polígonos das sub-bacias (`subbacias_pg_cop_revised_734.shp`).

Os polígonos são rasterizados (`PolygonToRaster`) com o mesmo alinhamento do MDE (`snapRaster` e `extent`). Cada célula dentro da sub-bacia `k` recebe o rótulo `rotulo = k`, correspondente ao seu `gridcode`.

Em cada sub-bacia `k`, a célula com maior `FlowAccumulation` é identificada como o exutório. Olhando para onde esse exutório deságua (`celula_jusante[exutorio]`) e lendo o `rotulo` da célula de destino, o código define `sub_jus`, que indica em qual sub-bacia a sub-bacia `k` deságua. Contando quantas sub-bacias têm `sub_jus == k`, obtém-se `n_mont`, o número de sub-bacias afluentes a montante.

Para traçar o rio principal de cada sub-bacia, o algoritmo parte do exutório de `k` e sobe a rede pixel a pixel usando o índice invertido (*backtracking*). Não é preciso consultar altitudes novamente, pois as direções já estão definidas no grafo. O traçado segue dois casos:
* **Tipo `1-nascente`:** ocorre quando nenhuma sub-bacia deságua em `k` (`n_mont == 0`) ou quando o canal principal nasce dentro dela. O algoritmo sobe mantendo-se dentro de `rotulo == k` e escolhendo sempre a célula afluente com maior `maior_comprimento_local + passo`, até chegar à nascente.
* **Tipo `2-atravessa`:** ocorre quando `n_mont > 0` e o rio principal vem de uma sub-bacia a montante, apenas atravessando `k`. Partindo do exutório, o algoritmo sobe escolhendo a célula afluente de maior `FlowAccumulation` até dar o primeiro passo fora do polígono (`rotulo != k`). A última célula visitada ainda dentro de `k` é marcada como o ponto de entrada, e o comprimento `L_km` mede esse trecho interno da entrada até o exutório.

---

## Bloco 5: métricas morfométricas, `qc_pct` e exportação

Na última etapa, as sequências de células traçadas são convertidas em métricas físicas e arquivos georreferenciados.

Para cada sub-bacia, o código calcula o comprimento real `L_km` somando os passos ortogonais ($30\text{ m}$) e diagonais ($42,43\text{ m}$) ao longo do trecho e convertendo o total para quilômetros. As cotas `z_ini` e `z_fim` são lidas diretamente no MDE preenchido nos pontos inicial (nascente ou entrada) e final (exutório). A partir delas, calcula-se a declividade média do canal em metros por quilômetro:

$$\mathrm{decl} = \frac{z_{\mathrm{ini}} - z_{\mathrm{fim}}}{L_{\mathrm{km}}}$$

O controle de qualidade (`qc_pct`) mede a porcentagem de células da sub-bacia `k` que, seguindo a árvore D8 reconstruída, chegam de fato ao exutório da própria sub-bacia. Esse valor serve para verificar a coerência geométrica entre os polígonos vetoriais e o relevo do MDE.

Por fim, os índices `(linha, coluna)` de cada caminho são convertidos para coordenadas projetadas `(X, Y)` no sistema de referência do MDE (`SpatialReference`), gerando os arquivos de saída:
* `rios_principais_subbacias.shp` (polilinhas dos rios principais por sub-bacia)
* `pontos_rios_subbacias.shp` (pontos notáveis: `nascente`, `entrada` e `exutorio`)
* `rio_principal_bacia.shp` (polilinha contínua do rio principal da bacia inteira, quando habilitado)
* `rios_principais_subbacias.xlsx` (planilha com a aba `rios_subbacias` e a aba metodológica `leia-me`)
