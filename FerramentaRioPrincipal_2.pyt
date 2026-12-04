# -*- coding: utf-8 -*-
"""
Rio principal por sub-bacia (Python Toolbox para ArcGIS Pro)
============================================================

Extrai o rio principal da bacia inteira e de cada sub-bacia a partir de um MDE
preenchido (Fill) e de um raster de acumulação de fluxo (FlowAccumulation).
A explicação completa do método está em docs/METODOLOGIA_ALGORITMO.md.

Resumo das etapas (as mesmas seis que aparecem na barra de progresso)
  1. Leitura dos rasters e indexação das células válidas em vetores 1D.
  2. Reconstrução da direção de fluxo D8 a partir do Fill e do FlowAccumulation.
  3. Maior comprimento a montante (programação dinâmica em ordem topológica)
     e rio principal da bacia inteira.
  4. Rasterização das sub-bacias.
  5. Exutórios, topologia entre sub-bacias e traçado do rio de cada uma.
  6. Exportação da planilha Excel e dos shapefiles.

A parte numérica (funções que só usam NumPy) não depende do ArcPy.
"""
import math
import os
from dataclasses import asdict, dataclass

import arcpy
import numpy as np
import pandas as pd

# ============================================================================
# Constantes
# ============================================================================
TOTAL_ETAPAS = 6
M_POR_KM = 1000.0
M2_POR_KM2 = 1e6

# Direções D8 como (delta_linha, delta_coluna), começando em Leste e girando no
# sentido horário. A ordem importa porque desempata declividades iguais.
DIRECOES_D8 = ((0, 1), (1, 1), (1, 0), (1, -1), (0, -1), (-1, -1), (-1, 0), (-1, 1))

# Quantos destinos cada célula testa, em ordem decrescente de declividade,
# antes de recorrer ao primeiro candidato. Só entram vizinhas com acumulação
# maior, então na prática sobram poucas.
N_CANDIDATAS = 4
SEM_CANDIDATA = -np.inf

LIMITE_NODATA_MDE = -1e10   # valores abaixo disso são tratados como NoData
SEM_ROTULO = -1             # célula fora de qualquer polígono de sub-bacia
RAIO_PREENCHIMENTO = 2      # raio da janela (5 x 5) usada para rotular células sem polígono

CAMPOS_RIOS = [
    ("gridcode", "LONG", None), ("Id", "LONG", None), ("FID_reserv", "LONG", None),
    ("tipo", "TEXT", 12), ("L_km", "DOUBLE", None), ("Llfp_km", "DOUBLE", None),
    ("Lmont_km", "DOUBLE", None), ("z_ini", "DOUBLE", None), ("z_fim", "DOUBLE", None),
    ("decl_m_km", "DOUBLE", None), ("area_km2", "DOUBLE", None),
    ("sub_jus", "LONG", None), ("n_mont", "LONG", None),
    ("Lrio_orig", "DOUBLE", None), ("qc_pct", "DOUBLE", None),
]
CAMPOS_PONTOS = [("gridcode", "LONG", None), ("ponto", "TEXT", 10), ("cota_m", "DOUBLE", None)]

# Casas decimais de cada saída (o valor guardado em memória não é arredondado).
CASAS_SHAPEFILE = {"L_km": 3, "Llfp_km": 3, "Lmont_km": 3, "z_ini": 1, "z_fim": 1,
                   "decl_m_km": 3, "area_km2": 4, "Lrio_orig": 2, "qc_pct": 1}
CASAS_EXCEL = {"L_km": 3, "Llfp_km": 3, "Lmont_km": 3, "z_ini": 3, "z_fim": 3,
               "decl_m_km": 3, "area_km2": 3, "Lrio_orig": 2, "qc_pct": 1}

# Nome de cada coluna do Excel (a chave é o nome do campo no shapefile).
COLUNAS_EXCEL = {
    "gridcode": "gridcode",
    "Id": "Id",
    "FID_reserv": "FID_reserv",
    "tipo": "tipo",
    "L_km": "L_km (rio principal)",
    "Llfp_km": "Llfp_km (maior rio desde nascente interna)",
    "Lmont_km": "Lmont_km (maior percurso total até o exutório)",
    "z_ini": "z_inicio_m",
    "z_fim": "z_exutorio_m",
    "decl_m_km": "declividade_m_km",
    "area_km2": "area_km2",
    "sub_jus": "sub_bacia_jusante (gridcode)",
    "n_mont": "n_sub_bacias_montante",
    "Lrio_orig": "Lrio_original",
    "qc_pct": "qc_pct_area_drenando_ao_exutorio",
}


# ============================================================================
# Estruturas de dados
# ============================================================================
@dataclass
class GradeValida:
    """Células válidas da bacia (com MDE e acumulação), indexadas de 0 a N-1."""
    n_linhas: int
    n_colunas: int
    tamanho_celula: float
    x_minimo: float
    y_maximo: float
    indices_planos: np.ndarray    # posição (linha * n_colunas + coluna) de cada célula válida
    posicao_no_grafo: np.ndarray  # inverso do anterior; -1 fora da bacia
    linha: np.ndarray
    coluna: np.ndarray
    mde: np.ndarray
    acumulacao: np.ndarray

    @property
    def n_celulas(self) -> int:
        return len(self.indices_planos)

    def coordenadas_do_centro(self, celulas):
        """Coordenadas (x, y) do centro de cada célula informada."""
        x = self.x_minimo + (self.coluna[celulas] + 0.5) * self.tamanho_celula
        y = self.y_maximo - (self.linha[celulas] + 0.5) * self.tamanho_celula
        return x, y


@dataclass
class IndiceAfluentes:
    """Índice invertido de `celula_jusante`: quem deságua em cada célula."""
    origens: np.ndarray
    inicio: np.ndarray
    fim: np.ndarray

    def afluentes_de(self, celula: int) -> np.ndarray:
        return self.origens[self.inicio[celula]:self.fim[celula]]


@dataclass
class ModeloDrenagem:
    """Árvore de drenagem D8 e os comprimentos calculados sobre ela."""
    grade: GradeValida
    celula_jusante: np.ndarray             # destino de cada célula (-1 no exutório da bacia)
    passo_ate_jusante: np.ndarray          # distância (m) até esse destino
    ordem_montante_para_jusante: list      # células da menor para a maior acumulação
    afluentes: IndiceAfluentes
    maior_comprimento_a_montante: np.ndarray   # Lmont, atravessa as fronteiras das sub-bacias


@dataclass
class Subbacias:
    """Informações de cada sub-bacia, indexadas pelo gridcode."""
    rotulo: np.ndarray                 # gridcode de cada célula válida
    exutorio: dict                     # gridcode -> célula de maior acumulação
    subbacia_a_jusante: dict           # gridcode -> gridcode da sub-bacia a jusante (-1 se não houver)
    n_montante: dict                   # gridcode -> nº de sub-bacias que deságuam nela
    maior_comprimento_local: np.ndarray  # Llfp, reinicia ao cruzar a fronteira
    qc_pct: dict                       # gridcode -> % de células que chegam ao exutório


@dataclass
class RioSubbacia:
    """Resultado de uma sub-bacia. A ordem dos campos é a ordem das colunas de saída."""
    gridcode: int
    Id: int
    FID_reserv: int
    tipo: str
    L_km: float
    Llfp_km: float
    Lmont_km: float
    z_ini: float
    z_fim: float
    decl_m_km: float
    area_km2: float
    sub_jus: int
    n_mont: int
    Lrio_orig: float
    qc_pct: float

    def arredondado(self, casas: dict) -> dict:
        valores = asdict(self)
        for campo, n_casas in casas.items():
            valores[campo] = round(valores[campo], n_casas)
        return valores


# ============================================================================
# Núcleo numérico (sem ArcPy)
# ============================================================================
def montar_grade_valida(mde_2d, acumulacao_2d, tamanho_celula, x_minimo, y_maximo) -> GradeValida:
    """Descarta células NoData e numera as válidas de 0 a N-1."""
    with np.errstate(invalid="ignore"):
        mde_2d = np.where(mde_2d < LIMITE_NODATA_MDE, np.nan, mde_2d)
        acumulacao_2d = np.where(acumulacao_2d < 0, np.nan, acumulacao_2d)

    n_linhas, n_colunas = mde_2d.shape
    celula_valida = ~np.isnan(acumulacao_2d) & ~np.isnan(mde_2d)
    indices_planos = np.flatnonzero(celula_valida.ravel())

    posicao_no_grafo = np.full(n_linhas * n_colunas, -1, dtype=np.int32)
    posicao_no_grafo[indices_planos] = np.arange(len(indices_planos), dtype=np.int32)
    linha, coluna = np.divmod(indices_planos, n_colunas)

    return GradeValida(
        n_linhas=n_linhas, n_colunas=n_colunas, tamanho_celula=tamanho_celula,
        x_minimo=x_minimo, y_maximo=y_maximo,
        indices_planos=indices_planos, posicao_no_grafo=posicao_no_grafo,
        linha=linha, coluna=coluna,
        mde=mde_2d.ravel()[indices_planos],
        acumulacao=acumulacao_2d.ravel()[indices_planos],
    )


def passos_d8(tamanho_celula: float) -> np.ndarray:
    """Distância percorrida em cada direção D8 (ortogonal ou diagonal)."""
    return np.array([
        tamanho_celula if (d_linha == 0 or d_coluna == 0) else tamanho_celula * math.sqrt(2)
        for d_linha, d_coluna in DIRECOES_D8
    ])


def reconstruir_arvore_d8(grade: GradeValida):
    """Descobre para qual vizinha cada célula deságua.

    Só são candidatas as vizinhas com acumulação maior que a da célula. Elas são
    ordenadas pela declividade. Em áreas planas (espelhos d'água) a declividade
    empata, então cada célula, da maior acumulação para a menor, escolhe o
    primeiro candidato que ainda tem "capacidade" para receber o que ela entrega
    (acumulação + 1). Se nenhum tiver, usa o primeiro candidato.

    Retorna `(celula_jusante, passo_ate_jusante)`.
    """
    n = grade.n_celulas
    passos = passos_d8(grade.tamanho_celula)

    vizinha = np.full((8, n), -1, dtype=np.int32)
    declividade = np.full((8, n), SEM_CANDIDATA, dtype=np.float64)
    for direcao, (d_linha, d_coluna) in enumerate(DIRECOES_D8):
        linha_vizinha = grade.linha + d_linha
        coluna_vizinha = grade.coluna + d_coluna
        dentro_da_grade = (
            (linha_vizinha >= 0) & (linha_vizinha < grade.n_linhas)
            & (coluna_vizinha >= 0) & (coluna_vizinha < grade.n_colunas)
        )
        indice_plano = np.where(dentro_da_grade, linha_vizinha * grade.n_colunas + coluna_vizinha, 0)
        no_vizinha = np.where(dentro_da_grade, grade.posicao_no_grafo[indice_plano], -1)
        vizinha_valida = no_vizinha >= 0
        acumulacao_vizinha = np.where(
            vizinha_valida, grade.acumulacao[np.maximum(no_vizinha, 0)], -1.0)
        eh_candidata = vizinha_valida & (acumulacao_vizinha > grade.acumulacao)

        vizinha[direcao, eh_candidata] = no_vizinha[eh_candidata]
        declividade[direcao, eh_candidata] = (
            (grade.mde[eh_candidata] - grade.mde[no_vizinha[eh_candidata]]) / passos[direcao]
        )

    # Ordenação estável (mergesort) para o resultado ser reprodutível.
    ranking = np.argsort(-declividade, axis=0, kind="mergesort")[:N_CANDIDATAS]
    celulas = np.arange(n)
    destinos = [linha.tolist() for linha in vizinha[ranking, celulas]]
    desce = [linha.tolist() for linha in (declividade[ranking, celulas] >= 0.0)]
    direcoes = [linha.tolist() for linha in ranking]
    del vizinha, declividade, ranking

    capacidade_restante = grade.acumulacao.tolist()
    fluxo_entregue = (grade.acumulacao + 1.0).tolist()
    jusante = [-1] * n
    direcao_escolhida = [-1] * n

    ordem_decrescente = np.argsort(-grade.acumulacao, kind="mergesort").tolist()
    for celula in ordem_decrescente:
        if destinos[0][celula] < 0:
            continue  # sem vizinha a jusante (exutório da bacia)
        entrega = fluxo_entregue[celula]

        rank_escolhido = 0  # reserva: o primeiro candidato, mesmo sem folga
        for rank in range(N_CANDIDATAS):
            destino = destinos[rank][celula]
            if destino >= 0 and desce[rank][celula] and capacidade_restante[destino] >= entrega:
                rank_escolhido = rank
                break

        destino = destinos[rank_escolhido][celula]
        jusante[celula] = destino
        direcao_escolhida[celula] = direcoes[rank_escolhido][celula]
        capacidade_restante[destino] -= entrega

    direcao_escolhida = np.array(direcao_escolhida, dtype=np.int8)
    passo_ate_jusante = np.where(
        direcao_escolhida >= 0, passos[np.maximum(direcao_escolhida, 0)], 0.0)
    return np.array(jusante, dtype=np.int32), passo_ate_jusante


def propagar_maior_comprimento(ordem_montante_para_jusante, celula_jusante, passo_ate_jusante,
                               rotulo=None):
    """Maior distância de qualquer nascente até cada célula (programação dinâmica).

    Com `rotulo`, a distância só passa adiante dentro da mesma sub-bacia e
    reinicia ao cruzar a fronteira (maior caminho local). Sem `rotulo`, ela
    atravessa as fronteiras (maior caminho a montante).
    """
    jusante_lista = celula_jusante.tolist()
    passo_lista = passo_ate_jusante.tolist()
    rotulo_lista = rotulo.tolist() if rotulo is not None else None

    comprimento = [0.0] * len(jusante_lista)
    for celula in ordem_montante_para_jusante:
        jusante = jusante_lista[celula]
        if jusante < 0:
            continue
        if rotulo_lista is not None and rotulo_lista[jusante] != rotulo_lista[celula]:
            continue
        candidato = comprimento[celula] + passo_lista[celula]
        if candidato > comprimento[jusante]:
            comprimento[jusante] = candidato
    return np.array(comprimento, dtype=np.float64)


def indexar_afluentes(celula_jusante) -> IndiceAfluentes:
    """Inverte `celula_jusante` para consultar rapidamente os afluentes de uma célula."""
    tem_jusante = celula_jusante >= 0
    origens = np.flatnonzero(tem_jusante)
    destinos = celula_jusante[tem_jusante]
    ordem = np.argsort(destinos, kind="mergesort")
    origens, destinos = origens[ordem], destinos[ordem]
    todas_as_celulas = np.arange(len(celula_jusante))
    return IndiceAfluentes(
        origens=origens,
        inicio=np.searchsorted(destinos, todas_as_celulas),
        fim=np.searchsorted(destinos, todas_as_celulas, side="right"),
    )


def subir_rio_mais_longo(exutorio, afluentes, comprimento_acumulado, passo_ate_jusante,
                         rotulo=None, gridcode=None):
    """Sobe do exutório escolhendo sempre o afluente do maior caminho.

    Com `rotulo` e `gridcode`, só considera afluentes da própria sub-bacia.
    Retorna as células da nascente até o exutório.
    """
    celula = exutorio
    caminho = [celula]
    while True:
        candidatas = afluentes.afluentes_de(celula)
        if rotulo is not None:
            candidatas = candidatas[rotulo[candidatas] == gridcode]
        if len(candidatas) == 0:
            break
        valores = comprimento_acumulado[candidatas] + passo_ate_jusante[candidatas]
        celula = int(candidatas[np.argmax(valores)])
        caminho.append(celula)
    return np.array(caminho[::-1])


def subir_rio_que_atravessa(exutorio, gridcode, modelo: ModeloDrenagem, rotulo):
    """Sobe do exutório pelo afluente de maior acumulação até sair da sub-bacia.

    O primeiro vértice do caminho devolvido é a célula já fora da sub-bacia
    (vizinha da fronteira), e o comprimento inclui o passo que cruza a fronteira.
    Retorna `(caminho, comprimento_m, achou_entrada)`.
    """
    celula = exutorio
    caminho = [celula]
    comprimento = 0.0
    while True:
        candidatas = modelo.afluentes.afluentes_de(celula)
        if len(candidatas) == 0:
            return np.array(caminho[::-1]), comprimento, False
        celula = int(candidatas[np.argmax(modelo.grade.acumulacao[candidatas])])
        comprimento += float(modelo.passo_ate_jusante[celula])
        caminho.append(celula)
        if rotulo[celula] != gridcode:
            return np.array(caminho[::-1]), comprimento, True


def preencher_rotulos_vazios(rotulo_2d, grade: GradeValida):
    """Rótulo (gridcode) de cada célula válida. Quem ficou sem polígono recebe o
    rótulo mais frequente na janela 5 x 5 ao redor.

    Retorna `(rotulo, n_preenchidas)`.
    """
    rotulo = rotulo_2d.ravel()[grade.indices_planos]
    sem_rotulo = np.flatnonzero(rotulo < 0)
    n_preenchidas = 0
    for celula in sem_rotulo:
        linha, coluna = grade.linha[celula], grade.coluna[celula]
        janela = rotulo_2d[max(linha - RAIO_PREENCHIMENTO, 0):linha + RAIO_PREENCHIMENTO + 1,
                           max(coluna - RAIO_PREENCHIMENTO, 0):coluna + RAIO_PREENCHIMENTO + 1].ravel()
        janela = janela[janela >= 0]
        if len(janela) > 0:
            valores, contagens = np.unique(janela, return_counts=True)
            rotulo[celula] = valores[contagens.argmax()]
            n_preenchidas += 1
    return rotulo, n_preenchidas


def encontrar_exutorios(rotulo, acumulacao) -> dict:
    """Exutório de cada sub-bacia: a célula de maior acumulação dentro dela."""
    ordem = np.lexsort((acumulacao, rotulo))
    rotulo_ordenado = rotulo[ordem]
    eh_ultima_do_grupo = np.r_[rotulo_ordenado[1:] != rotulo_ordenado[:-1], True]
    return dict(zip(rotulo_ordenado[eh_ultima_do_grupo].tolist(),
                    ordem[eh_ultima_do_grupo].tolist()))


def calcular_qc_pct(rotulo, exutorios, celula_jusante, ordem_montante_para_jusante) -> dict:
    """% das células de cada sub-bacia que chegam ao exutório dela pela árvore D8."""
    jusante_lista = celula_jusante.tolist()
    rotulo_lista = rotulo.tolist()

    alcanca_o_exutorio = [False] * len(rotulo_lista)
    for exutorio in exutorios.values():
        alcanca_o_exutorio[exutorio] = True
    for celula in reversed(ordem_montante_para_jusante):
        jusante = jusante_lista[celula]
        if (jusante >= 0 and rotulo_lista[jusante] == rotulo_lista[celula]
                and alcanca_o_exutorio[jusante]):
            alcanca_o_exutorio[celula] = True
    return (pd.Series(alcanca_o_exutorio).groupby(rotulo).mean() * 100.0).to_dict()


def relacionar_subbacias(exutorios, celula_jusante, rotulo):
    """Para onde cada sub-bacia deságua e quantas deságuam diretamente nela."""
    subbacia_a_jusante = {}
    for gridcode, exutorio in exutorios.items():
        destino = celula_jusante[exutorio]
        subbacia_a_jusante[gridcode] = int(rotulo[destino]) if destino >= 0 else -1

    n_montante = {gridcode: 0 for gridcode in exutorios}
    for destino in subbacia_a_jusante.values():
        if destino >= 0 and destino in n_montante:
            n_montante[destino] += 1
    return subbacia_a_jusante, n_montante


def analisar_subbacias(modelo: ModeloDrenagem, rotulo) -> Subbacias:
    exutorios = encontrar_exutorios(rotulo, modelo.grade.acumulacao)
    subbacia_a_jusante, n_montante = relacionar_subbacias(exutorios, modelo.celula_jusante, rotulo)
    return Subbacias(
        rotulo=rotulo,
        exutorio=exutorios,
        subbacia_a_jusante=subbacia_a_jusante,
        n_montante=n_montante,
        maior_comprimento_local=propagar_maior_comprimento(
            modelo.ordem_montante_para_jusante, modelo.celula_jusante,
            modelo.passo_ate_jusante, rotulo),
        qc_pct=calcular_qc_pct(rotulo, exutorios, modelo.celula_jusante,
                               modelo.ordem_montante_para_jusante),
    )


def tracar_rios_subbacias(modelo: ModeloDrenagem, subbacias: Subbacias, atributos: dict):
    """Traça o rio principal de cada sub-bacia.

    Retorna `(resultados, caminhos, sem_atributos)`, onde `caminhos` mapeia o
    gridcode ao vetor de células da nascente (ou entrada) até o exutório.
    """
    grade = modelo.grade
    rotulo = subbacias.rotulo
    local = subbacias.maior_comprimento_local
    resultados, caminhos, sem_atributos = [], {}, []

    for gridcode in sorted(subbacias.exutorio):
        if gridcode < 0:
            continue
        exutorio = subbacias.exutorio[gridcode]

        tipo = "2-atravessa"
        achou_entrada = False
        if subbacias.n_montante[gridcode] > 0:
            caminho, comprimento_m, achou_entrada = subir_rio_que_atravessa(
                exutorio, gridcode, modelo, rotulo)
        if not achou_entrada:
            tipo = "1-nascente"
            caminho = subir_rio_mais_longo(
                exutorio, modelo.afluentes, local, modelo.passo_ate_jusante, rotulo, gridcode)
            comprimento_m = float(local[exutorio])

        cota_inicio = float(grade.mde[caminho[0]])
        cota_fim = float(grade.mde[caminho[-1]])
        comprimento_km = comprimento_m / M_POR_KM
        declividade = (cota_inicio - cota_fim) / comprimento_km if comprimento_km > 0 else 0.0

        if gridcode in atributos:
            original = atributos[gridcode]
        else:
            sem_atributos.append(gridcode)
            original = {"Id": gridcode, "FID_reserv": gridcode, "area_km2": 0.0, "Lrio_orig": 0.0}

        resultados.append(RioSubbacia(
            gridcode=gridcode,
            Id=original["Id"],
            FID_reserv=original["FID_reserv"],
            tipo=tipo,
            L_km=comprimento_km,
            Llfp_km=float(local[exutorio]) / M_POR_KM,
            Lmont_km=float(modelo.maior_comprimento_a_montante[exutorio]) / M_POR_KM,
            z_ini=cota_inicio,
            z_fim=cota_fim,
            decl_m_km=declividade,
            area_km2=original["area_km2"],
            sub_jus=int(subbacias.subbacia_a_jusante[gridcode]),
            n_mont=int(subbacias.n_montante[gridcode]),
            Lrio_orig=original["Lrio_orig"],
            qc_pct=float(subbacias.qc_pct.get(gridcode, 100.0)),
        ))
        caminhos[gridcode] = caminho
    return resultados, caminhos, sem_atributos


# ============================================================================
# Leitura e validação das entradas (ArcPy)
# ============================================================================
def ler_como_array(raster) -> np.ndarray:
    return arcpy.RasterToNumPyArray(raster, nodata_to_value=np.nan).astype(np.float64)


def validar_rasters(raster_mde, raster_acumulacao, messages):
    """Interrompe com uma mensagem clara se as entradas não forem compatíveis."""
    tamanho = float(raster_mde.meanCellWidth)
    tolerancia = 0.01 * tamanho

    if abs(float(raster_mde.meanCellHeight) - tamanho) > 1e-6 * tamanho:
        raise ValueError("O MDE precisa ter células quadradas (largura = altura).")

    mesma_grade = (
        raster_mde.width == raster_acumulacao.width
        and raster_mde.height == raster_acumulacao.height
        and abs(float(raster_mde.extent.XMin) - float(raster_acumulacao.extent.XMin)) <= tolerancia
        and abs(float(raster_mde.extent.YMax) - float(raster_acumulacao.extent.YMax)) <= tolerancia
        and abs(float(raster_acumulacao.meanCellWidth) - tamanho) <= 1e-6 * tamanho
    )
    if not mesma_grade:
        raise ValueError(
            "O MDE e o raster de acumulação de fluxo precisam ter o mesmo número de "
            "linhas e colunas, a mesma origem e o mesmo tamanho de célula.")

    referencia = raster_mde.spatialReference
    if referencia.type == "Geographic":
        raise ValueError(
            "O MDE está em coordenadas geográficas (graus). Reprojete para um sistema "
            "projetado em metros, caso contrário os comprimentos ficam errados.")
    if abs(referencia.metersPerUnit - 1.0) > 1e-9:
        messages.addWarningMessage(
            f"A unidade linear do sistema de coordenadas não é o metro "
            f"({referencia.linearUnitName}). Os comprimentos serão calculados nessa unidade "
            f"e rotulados como se fossem metros.")


def ler_atributos_subbacias(shapefile, messages) -> dict:
    """Atributos de cada sub-bacia, indexados pelo gridcode.

    O campo de área, se existir, é assumido em m². Sem ele, a área vem da
    geometria (unidade do sistema de coordenadas do shapefile).
    """
    campos = {campo.name.lower(): campo.name for campo in arcpy.ListFields(shapefile)}
    if "gridcode" not in campos:
        raise ValueError("O shapefile das sub-bacias não possui o campo 'gridcode'.")
    campo_gridcode = campos["gridcode"]

    campo_id = campos.get("id")
    campo_fid_reserv = campos.get("fid_reserv")
    campo_area = campos.get("area")
    campo_lrio = campos.get("lrio")

    if campo_id is None:
        messages.addWarningMessage("Campo 'Id' não encontrado nas sub-bacias. Usando o gridcode.")
        campo_id = campo_gridcode
    if campo_fid_reserv is None:
        messages.addWarningMessage("Campo 'FID_reserv' não encontrado nas sub-bacias. Usando o gridcode.")
        campo_fid_reserv = campo_gridcode
    if campo_area is None:
        messages.addMessage("  -> Campo 'area' ausente. A área será calculada pela geometria.")
    if campo_lrio is None:
        messages.addMessage("  -> Campo 'Lrio' ausente. Lrio_orig ficará em 0.")

    campos_busca = [campo_gridcode, campo_id, campo_fid_reserv, "SHAPE@AREA"]
    campos_busca += [campo for campo in (campo_area, campo_lrio) if campo]

    atributos = {}
    with arcpy.da.SearchCursor(shapefile, campos_busca) as cursor:
        for linha in cursor:
            valores = dict(zip(campos_busca, linha))
            area_m2 = valores.get(campo_area) if campo_area else None
            if area_m2 is None:
                area_m2 = valores["SHAPE@AREA"]
            lrio = valores.get(campo_lrio) if campo_lrio else None
            atributos[int(valores[campo_gridcode])] = {
                "Id": int(valores[campo_id]),
                "FID_reserv": int(valores[campo_fid_reserv]),
                "area_km2": float(area_m2) / M2_POR_KM2,
                "Lrio_orig": float(lrio) if lrio is not None else 0.0,
            }
    return atributos


def rasterizar_subbacias(shapefile, campo_gridcode, raster_referencia, grade: GradeValida):
    """Converte os polígonos em uma matriz alinhada ao MDE (cada célula recebe o gridcode)."""
    caminho_temporario = arcpy.CreateScratchName(
        "subbacias", ".tif", "RasterDataset", arcpy.env.scratchFolder)
    canto_inferior_esquerdo = arcpy.Point(
        raster_referencia.extent.XMin, raster_referencia.extent.YMin)
    try:
        with arcpy.EnvManager(snapRaster=raster_referencia, extent=raster_referencia.extent):
            arcpy.conversion.PolygonToRaster(
                shapefile, campo_gridcode, caminho_temporario,
                "CELL_CENTER", "NONE", grade.tamanho_celula)
            raster_temporario = arcpy.Raster(caminho_temporario)
            rotulo_2d = arcpy.RasterToNumPyArray(
                raster_temporario,
                lower_left_corner=canto_inferior_esquerdo,
                ncols=grade.n_colunas,
                nrows=grade.n_linhas,
                nodata_to_value=SEM_ROTULO,
            ).astype(int)
            del raster_temporario
    finally:
        try:
            arcpy.management.Delete(caminho_temporario)
        except Exception as erro:
            arcpy.AddWarning(f"Não foi possível apagar o raster temporário {caminho_temporario}: {erro}")
    return rotulo_2d


# ============================================================================
# Exportação (ArcPy / Excel)
# ============================================================================
def criar_shapefile(pasta, nome, tipo_geometria, referencia_espacial, campos) -> str:
    caminho = os.path.join(pasta, nome)
    if arcpy.Exists(caminho):
        arcpy.management.Delete(caminho)
    arcpy.management.CreateFeatureclass(
        pasta, nome, tipo_geometria, spatial_reference=referencia_espacial)
    for nome_campo, tipo_campo, tamanho in campos:
        arcpy.management.AddField(caminho, nome_campo, tipo_campo, field_length=tamanho)
    return caminho


def criar_polilinha(xs, ys, referencia_espacial):
    vertices = [arcpy.Point(float(x), float(y)) for x, y in zip(xs, ys)]
    if len(vertices) == 1:  # uma polilinha precisa de pelo menos 2 vértices
        vertices = vertices * 2
    return arcpy.Polyline(arcpy.Array(vertices), referencia_espacial)


def gravar_shapefiles_subbacias(pasta_saida, resultados, caminhos, grade, referencia_espacial):
    caminho_rios = criar_shapefile(
        pasta_saida, "rios_principais_subbacias.shp", "POLYLINE", referencia_espacial, CAMPOS_RIOS)
    caminho_pontos = criar_shapefile(
        pasta_saida, "pontos_rios_subbacias.shp", "POINT", referencia_espacial, CAMPOS_PONTOS)

    nomes_campos = [campo[0] for campo in CAMPOS_RIOS]
    with arcpy.da.InsertCursor(caminho_rios, ["SHAPE@"] + nomes_campos) as cursor_rios, \
         arcpy.da.InsertCursor(caminho_pontos, ["SHAPE@", "gridcode", "ponto", "cota_m"]) as cursor_pontos:
        for resultado in sorted(resultados, key=lambda r: r.Id):
            xs, ys = grade.coordenadas_do_centro(caminhos[resultado.gridcode])
            valores = resultado.arredondado(CASAS_SHAPEFILE)

            cursor_rios.insertRow(
                [criar_polilinha(xs, ys, referencia_espacial)] + [valores[nome] for nome in nomes_campos])

            ponto_inicial = "nascente" if resultado.tipo == "1-nascente" else "entrada"
            for indice, nome_ponto, cota in ((0, ponto_inicial, valores["z_ini"]),
                                              (-1, "exutorio", valores["z_fim"])):
                geometria = arcpy.PointGeometry(
                    arcpy.Point(float(xs[indice]), float(ys[indice])), referencia_espacial)
                cursor_pontos.insertRow([geometria, resultado.gridcode, nome_ponto, cota])
    return caminho_rios, caminho_pontos


def gravar_rio_da_bacia(pasta_saida, caminho_celulas, comprimento_km, grade, referencia_espacial):
    caminho = criar_shapefile(
        pasta_saida, "rio_principal_bacia.shp", "POLYLINE", referencia_espacial,
        [("comp_km", "DOUBLE", None)])
    xs, ys = grade.coordenadas_do_centro(caminho_celulas)
    with arcpy.da.InsertCursor(caminho, ["SHAPE@", "comp_km"]) as cursor:
        cursor.insertRow([criar_polilinha(xs, ys, referencia_espacial), round(comprimento_km, 3)])
    return caminho


def gravar_planilha(resultados, caminho_excel, caminho_fill, caminho_acc, shapefile_subbacias,
                    grade, referencia_espacial):
    tabela = pd.DataFrame([r.arredondado(CASAS_EXCEL) for r in resultados])
    tabela = tabela.sort_values("gridcode").rename(columns=COLUNAS_EXCEL)

    passo_diagonal = grade.tamanho_celula * math.sqrt(2)
    texto_leia_me = [
        f"Base: {os.path.basename(caminho_fill)} + {os.path.basename(caminho_acc)} "
        f"(célula de {grade.tamanho_celula:.2f} m, {referencia_espacial.name}), "
        f"direção de fluxo D8 reconstruída; sub-bacias: {os.path.basename(shapefile_subbacias)}",
        None,
        "tipo 1-nascente: o rio principal nasce dentro da sub-bacia e termina no exutório dela. "
        "L_km = caminho de fluxo mais longo dentro da sub-bacia (nascente -> exutório).",
        "tipo 2-atravessa: o rio principal (o de maior área de drenagem) entra vindo de uma "
        "sub-bacia a montante e atravessa esta até o exutório. L_km = comprimento do trecho "
        "dentro da sub-bacia (ponto de entrada -> exutório).",
        None,
        "Llfp_km: maior percurso a partir de uma nascente interna (só células da própria "
        "sub-bacia). Nas tipo 1 é igual a L_km.",
        "Lmont_km: maior percurso desde a nascente mais distante de toda a área a montante "
        "(inclui sub-bacias a montante) até o exutório.",
        "sub_jus: gridcode da sub-bacia para onde esta drena (-1 = exutório da bacia). "
        "n_mont: nº de sub-bacias que drenam diretamente para esta.",
        "qc_pct: % das células da sub-bacia que drenam (pela D8) até o exutório dela. "
        "Indica o encaixe entre o polígono e o MDE.",
        "Lrio_original: coluna Lrio do shapefile original, para comparação.",
        f"Comprimentos D8: passo ortogonal = {grade.tamanho_celula:.2f} m, "
        f"diagonal = {passo_diagonal:.2f} m.",
    ]
    leia_me = pd.DataFrame({f"Rio principal de cada sub-bacia ({len(tabela)})": texto_leia_me})

    try:
        with pd.ExcelWriter(caminho_excel, engine="openpyxl") as escritor:
            tabela.to_excel(escritor, sheet_name="rios_subbacias", index=False)
            leia_me.to_excel(escritor, sheet_name="leia-me", index=False)
    except PermissionError:
        raise PermissionError(
            f"Não foi possível gravar {caminho_excel}. Feche a planilha se ela estiver aberta no Excel.")


def adicionar_ao_mapa(caminhos_camadas, messages):
    """Adiciona as camadas geradas ao mapa ativo, se houver um projeto aberto."""
    try:
        projeto = arcpy.mp.ArcGISProject("CURRENT")
        mapa = projeto.activeMap or (projeto.listMaps()[0] if projeto.listMaps() else None)
        if mapa:
            for caminho in caminhos_camadas:
                mapa.addDataFromPath(caminho)
    except Exception as erro:
        messages.addWarningMessage(f"Aviso ao adicionar camadas ao mapa ativo: {erro}")


# ============================================================================
# Orquestração
# ============================================================================
class Progresso:
    """Barra de progresso e mensagens com a numeração de etapas em um só lugar."""

    def __init__(self, messages, total=TOTAL_ETAPAS):
        self.messages = messages
        self.total = total
        self.etapa = 0

    def avancar(self, descricao):
        self.etapa += 1
        texto = f"Etapa {self.etapa}/{self.total}: {descricao}"
        if self.etapa == 1:
            arcpy.SetProgressor("step", texto, 0, self.total, 1)
        else:
            arcpy.SetProgressorLabel(texto)
            arcpy.SetProgressorPosition(self.etapa - 1)
        self.messages.addMessage(texto)

    def concluir(self):
        arcpy.SetProgressorPosition(self.total)


def executar(caminho_fill, caminho_acc, shapefile_subbacias, pasta_saida, gerar_rio_bacia, messages):
    progresso = Progresso(messages)

    # --- Etapa 1 ---------------------------------------------------------
    progresso.avancar("Lendo MDE (Fill) e Acumulação de Fluxo...")
    raster_mde = arcpy.Raster(caminho_fill)
    raster_acumulacao = arcpy.Raster(caminho_acc)
    validar_rasters(raster_mde, raster_acumulacao, messages)

    referencia_espacial = raster_mde.spatialReference
    grade = montar_grade_valida(
        ler_como_array(raster_mde), ler_como_array(raster_acumulacao),
        float(raster_mde.meanCellWidth),
        float(raster_mde.extent.XMin), float(raster_mde.extent.YMax))
    messages.addMessage(
        f"  -> Grade: {grade.n_linhas} x {grade.n_colunas} | "
        f"Células válidas: {grade.n_celulas:,} | Célula: {grade.tamanho_celula:.4f} m")

    # --- Etapa 2 ---------------------------------------------------------
    progresso.avancar("Reconstruindo direção D8 fiel à acumulação original...")
    celula_jusante, passo_ate_jusante = reconstruir_arvore_d8(grade)

    # --- Etapa 3 ---------------------------------------------------------
    progresso.avancar("Calculando ordem topológica e comprimento máximo a montante (Lmont)...")
    ordem_montante_para_jusante = np.argsort(grade.acumulacao, kind="mergesort").tolist()
    modelo = ModeloDrenagem(
        grade=grade,
        celula_jusante=celula_jusante,
        passo_ate_jusante=passo_ate_jusante,
        ordem_montante_para_jusante=ordem_montante_para_jusante,
        afluentes=indexar_afluentes(celula_jusante),
        maior_comprimento_a_montante=propagar_maior_comprimento(
            ordem_montante_para_jusante, celula_jusante, passo_ate_jusante),
    )

    exutorio_bacia = int(np.argmax(grade.acumulacao))
    caminho_bacia = subir_rio_mais_longo(
        exutorio_bacia, modelo.afluentes, modelo.maior_comprimento_a_montante, passo_ate_jusante)
    comprimento_rio_bacia_km = float(passo_ate_jusante[caminho_bacia[:-1]].sum() / M_POR_KM)
    messages.addMessage(f"  -> Rio principal da bacia inteira: {comprimento_rio_bacia_km:.2f} km")

    # --- Etapa 4 ---------------------------------------------------------
    progresso.avancar("Lendo atributos e rasterizando polígonos das sub-bacias...")
    sr_subbacias = arcpy.Describe(shapefile_subbacias).spatialReference
    if sr_subbacias.name != referencia_espacial.name:
        messages.addWarningMessage(
            f"As sub-bacias estão em '{sr_subbacias.name}' e o MDE em '{referencia_espacial.name}'. "
            f"Reprojete para o mesmo sistema para evitar deslocamentos.")

    atributos = ler_atributos_subbacias(shapefile_subbacias, messages)
    campo_gridcode = next(c.name for c in arcpy.ListFields(shapefile_subbacias)
                          if c.name.lower() == "gridcode")
    rotulo_2d = rasterizar_subbacias(shapefile_subbacias, campo_gridcode, raster_mde, grade)
    rotulo, n_preenchidas = preencher_rotulos_vazios(rotulo_2d, grade)
    if n_preenchidas:
        messages.addMessage(
            f"  -> {n_preenchidas:,} células sem polígono receberam o rótulo da vizinhança (janela 5 x 5).")

    # --- Etapa 5 ---------------------------------------------------------
    progresso.avancar("Calculando exutórios, topologia, comprimentos locais e traçados das sub-bacias...")
    subbacias = analisar_subbacias(modelo, rotulo)
    resultados, caminhos, sem_atributos = tracar_rios_subbacias(modelo, subbacias, atributos)
    if sem_atributos:
        messages.addWarningMessage(
            f"{len(sem_atributos)} sub-bacia(s) sem atributos no shapefile (gridcode {sem_atributos[:10]}...). "
            f"Id, FID_reserv, área e Lrio_orig foram preenchidos com valores padrão.")

    # --- Etapa 6 ---------------------------------------------------------
    progresso.avancar("Gravando planilha Excel (.xlsx) e Shapefiles de saída...")
    caminho_excel = os.path.join(pasta_saida, "rios_principais_subbacias.xlsx")
    gravar_planilha(resultados, caminho_excel, caminho_fill, caminho_acc, shapefile_subbacias,
                    grade, referencia_espacial)
    caminho_shp_rios, caminho_shp_pontos = gravar_shapefiles_subbacias(
        pasta_saida, resultados, caminhos, grade, referencia_espacial)

    camadas = [caminho_shp_rios, caminho_shp_pontos]
    if gerar_rio_bacia:
        caminho_shp_bacia = gravar_rio_da_bacia(
            pasta_saida, caminho_bacia, comprimento_rio_bacia_km, grade, referencia_espacial)
        camadas.insert(0, caminho_shp_bacia)
    adicionar_ao_mapa(camadas, messages)

    progresso.concluir()
    messages.addMessage("============================================================")
    messages.addMessage("PROCESSAMENTO CONCLUÍDO COM SUCESSO!")
    messages.addMessage(f"  -> Planilha Excel: {caminho_excel}")
    messages.addMessage(f"  -> Shapefile Rios: {caminho_shp_rios}")
    messages.addMessage(f"  -> Shapefile Pontos: {caminho_shp_pontos}")
    messages.addMessage("============================================================")


# ============================================================================
# Python Toolbox
# ============================================================================
def criar_parametro(rotulo, nome, tipo_dado, obrigatorio=True):
    return arcpy.Parameter(
        displayName=rotulo,
        name=nome,
        datatype=tipo_dado,
        parameterType="Required" if obrigatorio else "Optional",
        direction="Input",
    )


class Toolbox(object):
    def __init__(self):
        self.label = "Hidrologia - Rio Principal"
        self.alias = "hidrologia_rio_principal"
        self.tools = [RioPrincipalSubbaciasTool]


class RioPrincipalSubbaciasTool(object):
    def __init__(self):
        self.label = "Calcular Rio Principal das Sub-bacias"
        self.description = (
            "Extrai o caminho e o comprimento do rio principal da bacia inteira e de "
            "cada sub-bacia (Tipo 1 - Nascente e Tipo 2 - Atravessa), gerando os "
            "Shapefiles (rios e pontos) e a planilha Excel (.xlsx) no padrão do projeto."
        )
        self.canRunInBackground = False

    def getParameterInfo(self):
        mde = criar_parametro("1. Raster MDE Corrigido (Fill)", "in_fill", "GPRasterLayer")
        acumulacao = criar_parametro(
            "2. Raster de Acumulação de Fluxo (Flow Accumulation)", "in_flowacc", "GPRasterLayer")
        subbacias = criar_parametro(
            "3. Shapefile das Sub-bacias (Polygon)", "in_subbacias", "GPFeatureLayer")
        subbacias.filter.list = ["Polygon"]
        pasta = criar_parametro("4. Pasta de Saída", "out_folder", "DEFolder")
        gerar_bacia = criar_parametro(
            "5. Gerar também Rio Principal da Bacia Inteira (Polyline)", "gerar_rio_bacia",
            "GPBoolean", obrigatorio=False)
        gerar_bacia.value = True
        return [mde, acumulacao, subbacias, pasta, gerar_bacia]

    def execute(self, parameters, messages):
        caminho_fill, caminho_acc, shapefile_subbacias, pasta_saida = (
            p.valueAsText for p in parameters[:4])
        gerar_rio_bacia = bool(parameters[4].value)

        with arcpy.EnvManager(overwriteOutput=True):
            executar(caminho_fill, caminho_acc, shapefile_subbacias, pasta_saida,
                     gerar_rio_bacia, messages)
