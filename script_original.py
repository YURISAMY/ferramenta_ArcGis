"""
Rio principal (caminho de fluxo mais longo) da bacia de Pentecoste
=================================================================

Entradas (já existentes na pasta de shapefiles)
  - fill_pentecoste.tif     MDE corrigido (Fill), Copernicus 30 m, UTM 24S
  - flowacc_pentecoste.tif  Acumulação de fluxo (nº de células a montante)
  - (opcional) fdr_pentecoste.tif  Direção de fluxo D8 do ArcGIS (códigos 1, 2, 4, ..., 128)

Se o raster de direção de fluxo não existir, ele é reconstruído a partir do
Fill + FlowAcc (descida mais íngreme, escolhendo apenas vizinhas com acumulação
maior e "capacidade" de receber o fluxo). Para um resultado 100% idêntico ao
ArcGIS, gere o Flow Direction no ArcGIS (Spatial Analyst > Hydrology >
Flow Direction sobre o fill_pentecoste.tif) e passe-o em --fdr.

Algoritmo
  1. Grafo de drenagem: cada célula aponta para 1 vizinha a jusante (D8).
  2. Ordenando as células por acumulação crescente (ordem topológica),
     propaga-se para jusante o maior comprimento a montante.
         maior_comprimento[jusante] = max(maior_comprimento[jusante],
                                          maior_comprimento[celula] + passo)
     passo = tamanho da célula (ortogonal) ou tamanho * raiz(2) (diagonal).
  3. O valor no exutório é o comprimento do rio principal.
  4. Do exutório para montante, segue-se sempre a vizinha que realiza esse
     máximo, até chegar à nascente (célula sem contribuição).

Este script trata só a bacia inteira. O rio de cada sub-bacia é calculado pela
Python Toolbox FerramentaRioPrincipal.pyt, que usa a mesma ideia com uma
reconstrução da direção D8 feita de forma vetorizada.

Uso
  python script_original.py --dir "C:/caminho/Shapefiles"
  python script_original.py --dir . --fdr fdr_pentecoste.tif
  python script_original.py --dir . --exutorio 470804 9579791   # outro exutório

Dependências: rasterio, numpy (geopandas + shapely opcionais para salvar .shp)
"""
import argparse
import logging
import os
import time

import numpy as np
import rasterio

try:
    import geopandas as gpd
    from shapely.geometry import LineString
except ImportError:  # sem geopandas só o CSV é gravado
    gpd = None

log = logging.getLogger("rio_principal")

# Códigos D8 do ArcGIS -> (delta_linha, delta_coluna)
CODIGOS_D8 = {1: (0, 1), 2: (1, 1), 4: (1, 0), 8: (1, -1),
              16: (0, -1), 32: (-1, -1), 64: (-1, 0), 128: (-1, 1)}

SEM_ACUMULACAO = -1.0              # acumulação atribuída a células fora da bacia
SEM_CANDIDATA = -1e18              # declividade inicial (menor que qualquer real)
TOLERANCIA_DECLIVIDADE = 1e-6      # declividades até -1e-6 ainda contam como "descida"
M_POR_KM = 1000.0


def ler_raster(caminho):
    """Lê a banda 1 com NoData como NaN. Retorna (valores, transformação, crs)."""
    with rasterio.open(caminho) as origem:
        banda = origem.read(1, masked=True)
        return np.ma.filled(banda.astype("float64"), np.nan), origem.transform, origem.crs


def reconstruir_direcao_d8(mde, acumulacao):
    """D8 coerente com a acumulação.

    Para cada célula (da maior para a menor acumulação) escolhe a vizinha mais
    íngreme que ainda tem "espaço" para receber o fluxo (a soma das
    contribuições não pode exceder a acumulação dela). Se nenhuma tiver espaço,
    usa a mais íngreme entre as de acumulação maior.

    Retorna a matriz de códigos D8 (0 = sem direção, como no exutório).
    """
    n_linhas, n_colunas = mde.shape
    celula_valida = ~np.isnan(acumulacao)
    mde_lista = np.where(celula_valida, mde, np.nan).ravel().tolist()
    acumulacao_lista = np.where(celula_valida, acumulacao, SEM_ACUMULACAO).ravel().tolist()
    capacidade_restante = list(acumulacao_lista)
    direcao = [0] * (n_linhas * n_colunas)

    indices_validos = np.flatnonzero(celula_valida)
    ordem_decrescente = indices_validos[
        np.argsort(-acumulacao.ravel()[indices_validos], kind="stable")].tolist()

    # (deslocamento no vetor 1D, código, distância em células, delta_linha, delta_coluna)
    vizinhas = [
        (d_linha * n_colunas + d_coluna, codigo, (2 ** 0.5 if d_linha and d_coluna else 1.0),
         d_linha, d_coluna)
        for codigo, (d_linha, d_coluna) in CODIGOS_D8.items()
    ]

    for posicao in ordem_decrescente:
        acumulacao_celula = acumulacao_lista[posicao]
        linha, coluna = divmod(posicao, n_colunas)
        mde_celula = mde_lista[posicao]

        mais_ingreme, melhor_declividade = None, SEM_CANDIDATA
        mais_ingreme_com_folga, melhor_declividade_com_folga = None, SEM_CANDIDATA
        for deslocamento, codigo, distancia, d_linha, d_coluna in vizinhas:
            linha_viz, coluna_viz = linha + d_linha, coluna + d_coluna
            if linha_viz < 0 or linha_viz >= n_linhas or coluna_viz < 0 or coluna_viz >= n_colunas:
                continue
            posicao_viz = posicao + deslocamento
            if acumulacao_lista[posicao_viz] <= acumulacao_celula:  # a jusante a acumulação é maior
                continue
            declividade = (mde_celula - mde_lista[posicao_viz]) / distancia
            if declividade > melhor_declividade:
                melhor_declividade, mais_ingreme = declividade, (posicao_viz, codigo)
            tem_folga = capacidade_restante[posicao_viz] >= acumulacao_celula + 1
            if (tem_folga and declividade >= -TOLERANCIA_DECLIVIDADE
                    and declividade > melhor_declividade_com_folga):
                melhor_declividade_com_folga = declividade
                mais_ingreme_com_folga = (posicao_viz, codigo)

        escolha = mais_ingreme_com_folga or mais_ingreme
        if escolha is None:  # exutório
            continue
        posicao_destino, codigo = escolha
        direcao[posicao] = codigo
        capacidade_restante[posicao_destino] -= acumulacao_celula + 1
    return np.array(direcao, dtype=np.uint8).reshape(n_linhas, n_colunas)


def tracar_rio_principal(direcao, acumulacao, tamanho_celula, exutorio_linha_coluna=None):
    """Maior caminho de fluxo da bacia.

    Retorna `(celulas, comprimento_m)`, com as posições (linha * n_colunas +
    coluna) da nascente até o exutório.
    """
    n_linhas, n_colunas = direcao.shape
    celula_valida = ~np.isnan(acumulacao)
    indices_validos = np.flatnonzero(celula_valida)
    n_celulas = len(indices_validos)

    posicao_no_grafo = np.full(n_linhas * n_colunas, -1)
    posicao_no_grafo[indices_validos] = np.arange(n_celulas)
    linha, coluna = np.divmod(indices_validos, n_colunas)

    # Destino (jusante) de cada célula a partir do código D8
    codigo_direcao = direcao.ravel()[indices_validos]
    delta_linha = np.zeros(n_celulas, int)
    delta_coluna = np.zeros(n_celulas, int)
    for codigo, (d_linha, d_coluna) in CODIGOS_D8.items():
        eh_esta_direcao = codigo_direcao == codigo
        delta_linha[eh_esta_direcao] = d_linha
        delta_coluna[eh_esta_direcao] = d_coluna
    linha_jusante, coluna_jusante = linha + delta_linha, coluna + delta_coluna
    dentro_da_grade = ((codigo_direcao > 0) & (linha_jusante >= 0) & (linha_jusante < n_linhas)
                       & (coluna_jusante >= 0) & (coluna_jusante < n_colunas))
    jusante = np.full(n_celulas, -1)
    jusante[dentro_da_grade] = posicao_no_grafo[
        linha_jusante[dentro_da_grade] * n_colunas + coluna_jusante[dentro_da_grade]]

    passo = np.where((delta_linha != 0) & (delta_coluna != 0), tamanho_celula * np.sqrt(2), tamanho_celula)
    passo[jusante < 0] = 0.0

    # Propagação em ordem topológica (acumulação crescente)
    ordem_montante_para_jusante = np.argsort(acumulacao.ravel()[indices_validos], kind="stable").tolist()
    jusante_lista, passo_lista = jusante.tolist(), passo.tolist()
    maior_comprimento_lista = [0.0] * n_celulas
    for celula in ordem_montante_para_jusante:
        destino = jusante_lista[celula]
        if destino >= 0:
            candidato = maior_comprimento_lista[celula] + passo_lista[celula]
            if candidato > maior_comprimento_lista[destino]:
                maior_comprimento_lista[destino] = candidato
    maior_comprimento_a_montante = np.array(maior_comprimento_lista)

    # Índice invertido: quem deságua em cada célula
    tem_jusante = jusante >= 0
    origens = np.flatnonzero(tem_jusante)
    destinos = jusante[tem_jusante]
    ordem_destinos = np.argsort(destinos, kind="stable")
    origens, destinos = origens[ordem_destinos], destinos[ordem_destinos]
    todas_as_celulas = np.arange(n_celulas)
    inicio_montante = np.searchsorted(destinos, todas_as_celulas)
    fim_montante = np.searchsorted(destinos, todas_as_celulas, side="right")

    if exutorio_linha_coluna is None:
        celula = int(np.argmax(acumulacao.ravel()[indices_validos]))
    else:
        celula = int(posicao_no_grafo[exutorio_linha_coluna[0] * n_colunas + exutorio_linha_coluna[1]])
        if celula < 0:
            raise ValueError("Exutório fora da bacia")

    caminho = [celula]
    while inicio_montante[celula] < fim_montante[celula]:
        afluentes = origens[inicio_montante[celula]:fim_montante[celula]]
        celula = int(afluentes[np.argmax(maior_comprimento_a_montante[afluentes] + passo[afluentes])])
        caminho.append(celula)
    caminho = np.array(caminho[::-1])  # nascente -> exutório
    comprimento_m = passo[caminho[:-1]].sum()
    return indices_validos[caminho], comprimento_m


def main():
    logging.basicConfig(level=logging.INFO, format="%(message)s")

    parser = argparse.ArgumentParser(description="Rio principal da bacia (caminho de fluxo mais longo).")
    parser.add_argument("--dir", default=".")
    parser.add_argument("--fill", default="fill_pentecoste.tif")
    parser.add_argument("--acc", default="flowacc_pentecoste.tif")
    parser.add_argument("--fdr", default=None)
    parser.add_argument("--exutorio", nargs=2, type=float, default=None,
                        metavar=("X", "Y"), help="coordenadas UTM do exutório")
    parser.add_argument("--saida", default="rio_principal")
    args = parser.parse_args()

    mde, transformacao, crs = ler_raster(os.path.join(args.dir, args.fill))
    acumulacao, _, _ = ler_raster(os.path.join(args.dir, args.acc))
    acumulacao = np.where(np.isnan(mde), np.nan, acumulacao)  # só células com MDE e acumulação
    tamanho_celula = abs(transformacao.a)
    n_linhas, n_colunas = mde.shape

    inicio = time.perf_counter()
    if args.fdr:
        direcao, _, _ = ler_raster(os.path.join(args.dir, args.fdr))
        direcao = np.nan_to_num(direcao).astype(np.uint8)
        log.info("Direção de fluxo lida de %s", args.fdr)
    else:
        log.info("Reconstruindo direção de fluxo D8 a partir de Fill + FlowAcc ...")
        direcao = reconstruir_direcao_d8(mde, acumulacao)
    log.info("  (%.0f s)", time.perf_counter() - inicio)

    exutorio_linha_coluna = None
    if args.exutorio:
        coluna, linha = ~transformacao * (args.exutorio[0], args.exutorio[1])
        exutorio_linha_coluna = (int(linha), int(coluna))

    celulas, comprimento_m = tracar_rio_principal(
        direcao, acumulacao, tamanho_celula, exutorio_linha_coluna)
    linhas, colunas = np.divmod(celulas, n_colunas)
    xs, ys = rasterio.transform.xy(transformacao, linhas, colunas)
    xs, ys = np.asarray(xs), np.asarray(ys)
    cotas = mde.ravel()[celulas]
    passos_horizontais = np.hypot(np.diff(xs), np.diff(ys))
    distancia_da_nascente = np.concatenate([[0], np.cumsum(passos_horizontais)])
    distancia_reta = np.hypot(xs[0] - xs[-1], ys[0] - ys[-1])
    desnivel = cotas[0] - cotas[-1]

    log.info("")
    log.info("Comprimento do rio principal: %.2f km", comprimento_m / M_POR_KM)
    log.info("Nascente : X=%.0f  Y=%.0f  cota=%.1f m", xs[0], ys[0], cotas[0])
    log.info("Exutório : X=%.0f  Y=%.0f  cota=%.1f m", xs[-1], ys[-1], cotas[-1])
    log.info("Desnível : %.1f m   Declividade média: %.2f m/km",
             desnivel, desnivel / comprimento_m * M_POR_KM)
    log.info("Sinuosidade (L / distância reta): %.2f", comprimento_m / distancia_reta)

    # Perfil longitudinal em CSV
    caminho_csv = os.path.join(args.dir, args.saida + "_perfil.csv")
    np.savetxt(caminho_csv, np.column_stack([distancia_da_nascente, xs, ys, cotas]),
               delimiter=",", header="dist_nascente_m,x,y,cota_m", comments="", fmt="%.2f")
    log.info("Perfil salvo em %s", caminho_csv)

    # Linha em shapefile (se o geopandas estiver instalado)
    if gpd is None:
        log.info("geopandas não instalado: só o CSV foi salvo.")
        return
    rio = gpd.GeoDataFrame(
        {"comp_km": [comprimento_m / M_POR_KM], "z_nasc": [cotas[0]], "z_exut": [cotas[-1]]},
        geometry=[LineString(zip(xs, ys))], crs=crs)
    caminho_shp = os.path.join(args.dir, args.saida + ".shp")
    rio.to_file(caminho_shp)
    log.info("Linha salva em %s", caminho_shp)


if __name__ == "__main__":
    main()