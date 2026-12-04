# Extrator de Rios Principais e Métricas Morfométricas por Sub-bacia

Ferramenta desenvolvida em Python (`ArcPy` + `NumPy` + `Pandas`) como **Python Toolbox (`.pyt`) para ArcGIS Pro** e script *standalone* de linha de comando para extração automatizada dos rios principais, pontos notáveis e métricas morfométricas por sub-bacia hidrográfica.

- **Estudo de caso incluído (`dados_base/`):** Bacia do Açude Pentecoste (734 sub-bacias, MDE Copernicus 30 m, sistema de coordenadas projetado SIRGAS 2000 / UTM Zona 24S).

---

## Como Importar e Executar a Ferramenta no ArcGIS Pro

1. **Salve o arquivo da ferramenta:** Coloque o arquivo `FerramentaRioPrincipal.pyt` em uma pasta local de sua preferência.
2. **Abra o Painel do Catálogo:** No menu superior do ArcGIS Pro, acesse a aba **Exibir** e clique em **Painel do Catálogo** para abrir a janela lateral direita.
   ![Abrir Painel do Catálogo](docs/img/01_abrir_painel_catalogo.jpg)
3. **Adicione a Caixa de Ferramentas:** No painel **Catálogo**, clique com o botão direito sobre **Caixas de Ferramentas** e selecione **Adicionar Caixa de Ferramentas**.
   ![Adicionar Caixa de Ferramentas](docs/img/02_adicionar_caixa_ferramentas.png)
4. **Selecione o arquivo `.pyt`:** Navegue até a pasta onde você salvou o arquivo, selecione `FerramentaRioPrincipal.pyt` e clique em **OK**.
   ![Selecionar Arquivo PYT](docs/img/03_selecionar_arquivo_pyt.png)
5. **Abra a ferramenta e preencha os parâmetros:** Expanda `FerramentaRioPrincipal.pyt` dentro de **Caixas de Ferramentas** e dê um duplo clique em **Calcular Rio Principal das Sub-bacias**. No painel **Geoprocessamento** à direita, informe:
   - **1. Raster MDE Corrigido (Fill):** O raster que fornece a topografia e as altitudes de cada pixel da bacia (ex.: `fill_pentecoste.tif`).
   - **2. Raster de Acumulação de Fluxo:** O raster referente ao *Flow Accumulation* (ex.: `flowacc_pentecoste.tif`).
   - **3. Shapefile das Sub-bacias:** O arquivo vetorial de polígonos das sub-bacias (ex.: `subbacias_pg_cop_revised_734.shp`).
   - **4. Pasta de Saída:** O diretório onde serão salvos a planilha `.xlsx` e os shapefiles gerados.
   - **5. Gerar também Rio Principal da Bacia Inteira (opcional):** Marque caso deseje exportar também a polilinha contínua do rio principal de toda a bacia (`rio_principal_bacia.shp`).
   ![Preencher Parâmetros da Ferramenta](docs/img/04_preencher_parametros_ferramenta.jpg)
6. **Visualize os resultados no mapa:** Ao clicar em **Executar**, a ferramenta processa os dados e adiciona automaticamente os shapefiles resultantes no painel **Conteúdo** do mapa ativo.
   ![Resultado Geral na Bacia](docs/img/05_resultado_bacia_arcgis.jpg)
   ![Detalhe dos Rios Principais por Sub-bacia](docs/img/06_detalhe_rios_subbacias.jpg)

---

## Estrutura do Repositório

```text
├── FerramentaRioPrincipal.pyt          # Python Toolbox pronta para uso no ArcGIS Pro
├── script_original_standalone.py       # Script Python original (referência de linha de comando)
├── dados_base/                         # Dados de entrada essenciais (Bacia do Açude Pentecoste)
│   ├── fill_pentecoste.*               # MDE preenchido (30 m, UTM 24S)
│   ├── flowacc_pentecoste.*            # Raster de acumulação de fluxo
│   └── subbacias_pg_cop_revised_734.*  # Polígonos das 734 sub-bacias
├── docs/                               # Documentação teórica e capturas de tela
│   ├── METODOLOGIA_ALGORITMO.md        # Explicação detalhada dos 5 blocos do algoritmo D8
│   └── img/                            # Capturas de tela do tutorial no ArcGIS Pro
├── .gitignore                          # Ignora arquivos temporários (.lock, __pycache__, etc.)
└── README.md                           # Documentação principal e tutorial visual
```

> **Nota sobre execução:** Ao rodar a ferramenta no ArcGIS Pro apontando para uma pasta de saída (por exemplo, `resultados/`), serão gerados os shapefiles `rios_principais_subbacias.*`, `pontos_rios_subbacias.*`, `rio_principal_bacia.*` (opcional) e a planilha `rios_principais_subbacias.xlsx`.

---

## Dicionário de Dados das Saídas

### 1. Rios Principais por Sub-bacia (`rios_principais_subbacias.shp` e aba `rios_subbacias` do `.xlsx`)

| Coluna | Descrição |
| :--- | :--- |
| `gridcode` | Código identificador único da sub-bacia (chave de ligação com o shapefile de entrada). |
| `Id` | Identificador numérico sequencial da feição no shapefile de sub-bacias. |
| `FID_reserv` | Identificador associado ao reservatório/feição original no polígono de entrada. |
| `tipo` | Classificação do trecho na sub-bacia: `1-nascente` (rio nasce na sub-bacia) ou `2-atravessa` (rio vem de montante). |
| `L_km` | Comprimento real do trecho do rio principal dentro da sub-bacia (km), somando passos ortogonais e diagonais. |
| `Llfp_km` | Maior percurso interno (*Longest Flow Path* local) dentro dos limites da sub-bacia (km). |
| `Lmont_km` | Maior percurso acumulado a montante desde a nascente mais distante da bacia até o exutório da sub-bacia (km). |
| `z_ini` | Cota altimétrica (m) no ponto inicial do trecho (`nascente` ou `entrada`). |
| `z_fim` | Cota altimétrica (m) no ponto final do trecho (`exutorio`). |
| `decl_m_km` | Declividade média do canal na sub-bacia ($\text{m/km}$): $(z_{\text{ini}} - z_{\text{fim}}) / L_{\text{km}}$. |
| `area_km2` | Área da sub-bacia em quilômetros quadrados ($\text{km}^2$). |
| `sub_jus` | `gridcode` da sub-bacia imediatamente a jusante para onde esta sub-bacia drena. |
| `n_mont` | Quantidade de sub-bacias afluentes que deságuam diretamente a montante desta sub-bacia. |
| `Lrio_orig` | Comprimento de referência original registrado no atributo de entrada (quando presente). |
| `qc_pct` | Controle de qualidade (%): percentual de pixels da sub-bacia que drenam pela árvore D8 até o seu próprio exutório. |

### 2. Pontos Notáveis (`pontos_rios_subbacias.shp`)

| Campo `ponto` | Significado |
| :--- | :--- |
| `nascente` | Ponto inicial do rio principal em sub-bacias do tipo `1-nascente`. |
| `entrada` | Ponto onde o rio principal vindo de montante entra na sub-bacia em sub-bacias do tipo `2-atravessa`. |
| `exutorio` | Ponto de maior acumulação de fluxo (`FlowAcc`) por onde a água deixa a sub-bacia. |

---

## Metodologia do Algoritmo

Para entender em detalhes como o algoritmo reconstrói o grafo de drenagem D8 a partir do `FlowAccumulation` (incluindo o tratamento determinístico para áreas planas de açudes/reservatórios) e calcula o maior caminho em tempo linear $O(N)$, consulte a documentação completa em:

- [docs/METODOLOGIA_ALGORITMO.md](docs/METODOLOGIA_ALGORITMO.md)
