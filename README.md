# Extrator de rios principais e métricas morfométricas por sub-bacia

Esta ferramenta, escrita em Python (`ArcPy`, `NumPy` e `Pandas`), funciona como uma Python Toolbox (`.pyt`) para o ArcGIS Pro e também conta com um script *standalone* de linha de comando. Ela extrai os rios principais, pontos notáveis e métricas morfométricas de uma bacia hidrográfica e de suas sub-bacias.

O repositório inclui os dados de entrada da Bacia do Açude Pentecoste como estudo de caso, com 734 sub-bacias, MDE Copernicus de 30 m e sistema de coordenadas projetado SIRGAS 2000 / UTM Zona 24S.

---

## Como importar e executar a ferramenta no ArcGIS Pro

1. **Salve o arquivo da ferramenta:** Coloque o arquivo `FerramentaRioPrincipal.pyt` em uma pasta local de sua preferência.
2. **Abra o Painel do Catálogo:** No menu superior do ArcGIS Pro, acesse a aba **Exibir** e clique em **Painel do Catálogo** para abrir a janela lateral direita.
   ![Abrir Painel do Catálogo](code_explanation/img/01_abrir_painel_catalogo.jpg)
3. **Adicione a Caixa de Ferramentas:** No painel **Catálogo**, clique com o botão direito sobre **Caixas de Ferramentas** e selecione **Adicionar Caixa de Ferramentas**.
   ![Adicionar Caixa de Ferramentas](code_explanation/img/02_adicionar_caixa_ferramentas.png)
4. **Selecione o arquivo `.pyt`:** Navegue até a pasta onde você salvou o arquivo, selecione `FerramentaRioPrincipal.pyt` e clique em **OK**.
   ![Selecionar Arquivo PYT](code_explanation/img/03_selecionar_arquivo_pyt.png)
5. **Abra a ferramenta e preencha os parâmetros:** Expanda `FerramentaRioPrincipal.pyt` dentro de **Caixas de Ferramentas** e dê um duplo clique em **Calcular Rio Principal das Sub-bacias**. No painel **Geoprocessamento** à direita, informe:
   - **1. Raster MDE Corrigido (Fill):** o raster de MDE preenchido (`fill`) com as altitudes de cada célula da bacia (por exemplo, `fill_pentecoste.tif`).
   - **2. Raster de Acumulação de Fluxo:** o raster de acumulação de fluxo (`flowacc`) (por exemplo, `flowacc_pentecoste.tif`).
   - **3. Shapefile das Sub-bacias:** o arquivo vetorial de polígonos das sub-bacias (por exemplo, `subbacias_pg_cop_revised_734.shp`).
   - **4. Pasta de Saída:** o diretório onde serão salvos os shapefiles, a planilha `.xlsx` e a tabela `.csv` gerados.
   - **5. Gerar também Rio Principal da Bacia Inteira (opcional):** marque se quiser exportar também a polilinha contínua do rio principal de toda a bacia (`rio_principal_bacia.shp`).
   ![Preencher Parâmetros da Ferramenta](code_explanation/img/04_preencher_parametros_ferramenta.jpg)
6. **Visualize os resultados no mapa:** Ao clicar em **Executar**, a ferramenta processa os dados e adiciona os shapefiles resultantes no painel **Conteúdo** do mapa ativo.
   ![Resultado Geral na Bacia](code_explanation/img/05_resultado_bacia_arcgis.jpg)
   ![Detalhe dos Rios Principais por Sub-bacia](code_explanation/img/06_detalhe_rios_subbacias.jpg)

---

## Estrutura do repositório

```text
├── FerramentaRioPrincipal.pyt          # Python Toolbox para uso no ArcGIS Pro
├── script_original_standalone.py       # Script Python original (referência de linha de comando)
├── dados_base/                         # Dados de entrada (Bacia do Açude Pentecoste)
│   ├── fill_pentecoste.*               # MDE preenchido (30 m, UTM 24S)
│   ├── flowacc_pentecoste.*            # Raster de acumulação de fluxo
│   └── subbacias_pg_cop_revised_734.*  # Polígonos das 734 sub-bacias
├── code_explanation/                   # Documentação e capturas de tela
│   ├── METODOLOGIA_ALGORITMO.md        # Explicação dos 5 blocos do algoritmo D8
│   └── img/                            # Capturas de tela do tutorial no ArcGIS Pro
├── .gitignore                          # Ignora arquivos temporários (.lock, __pycache__, etc.)
└── README.md                           # Documentação principal e tutorial de uso
```

Ao rodar a ferramenta no ArcGIS Pro e apontar para uma pasta de saída (como `resultados/`), o código grava os shapefiles `rios_principais_subbacias.*`, `pontos_rios_subbacias.*`, `rio_principal_bacia.*` (quando habilitado), a planilha `rios_principais_subbacias.xlsx` e a tabela `rios_principais_subbacias.csv`.

---

## Dicionário de dados das saídas

### 1. Rios principais por sub-bacia (`rios_principais_subbacias.xlsx`, `.csv` e `.shp`)

| Coluna (Planilha / CSV) | Campo (`.shp`) | Descrição |
| :--- | :--- | :--- |
| `gridcode` | `gridcode` | Identificador único da sub-bacia, usado como chave de ligação com o shapefile de entrada. |
| `gridcode_desague` | `sub_jus` | `gridcode` da sub-bacia imediatamente a jusante para onde esta sub-bacia drena (`-1` no exutório da bacia). |
| `Id` | `Id` | Identificador numérico sequencial da feição no shapefile de sub-bacias. |
| `tipo` | `tipo` | Classificação do trecho na sub-bacia. Pode ser `1-nascente` (rio nasce na sub-bacia) ou `2-atravessa` (rio vem de montante). |
| `comprimento_rio_principal_km` | `L_km` | Comprimento real do trecho do rio principal dentro da sub-bacia, em km, somando passos ortogonais e diagonais. |
| `maior_rio_interno_km` | `Llfp_km` | Maior percurso interno (*longest flow path* local) dentro dos limites da sub-bacia, em km. |
| `maior_percurso_ate_cabeceira_km` | `Lmont_km` | Maior percurso acumulado a montante, medido desde a nascente mais distante da bacia até o exutório da sub-bacia, em km. |
| `altura_nascente_m` | `z_ini` | Cota altimétrica, em metros, no ponto inicial do trecho (`nascente` ou `entrada`). |
| `altura_exutorio_m` | `z_fim` | Cota altimétrica, em metros, no ponto final do trecho (`exutorio`). |
| `declividade_media_m_km` | `decl_m_km` | Declividade média do canal na sub-bacia, em $\text{m/km}$, calculada por $(z_{\text{ini}} - z_{\text{fim}}) / L_{\text{km}}$. |
| `area_subbacia_km2` | `area_km2` | Área da sub-bacia em $\text{km}^2$. |
| `n_subbacias_desaguam` | `n_mont` | Quantidade de sub-bacias afluentes que deságuam diretamente a montante desta sub-bacia. |

### 2. Pontos notáveis (`pontos_rios_subbacias.shp`)

| Campo `ponto` | Significado |
| :--- | :--- |
| `nascente` | Ponto inicial do rio principal em sub-bacias do tipo `1-nascente`. |
| `entrada` | Ponto onde o rio principal vindo de montante entra na sub-bacia em sub-bacias do tipo `2-atravessa`. |
| `exutorio` | Ponto de maior acumulação de fluxo (`flowacc`) por onde a água deixa a sub-bacia. |

---

## Metodologia do algoritmo

A explicação detalhada de como o algoritmo reconstrói o grafo de drenagem D8 a partir da acumulação de fluxo (`flowacc`), trata áreas planas de espelhos d'água e calcula o maior caminho em ordem topológica ($O(N)$) está em [code_explanation/METODOLOGIA_ALGORITMO.md](code_explanation/METODOLOGIA_ALGORITMO.md).
