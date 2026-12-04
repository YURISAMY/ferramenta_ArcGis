# -*- coding: utf-8 -*-
import os
import arcpy
import numpy as np
import pandas as pd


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
        p0 = arcpy.Parameter(
            displayName="1. Raster MDE Corrigido (Fill - fill_pentecoste.tif)",
            name="in_fill",
            datatype="GPRasterLayer",
            parameterType="Required",
            direction="Input"
        )

        p1 = arcpy.Parameter(
            displayName="2. Raster de Acumulação de Fluxo (Flow Accumulation - flowacc_pentecoste.tif)",
            name="in_flowacc",
            datatype="GPRasterLayer",
            parameterType="Required",
            direction="Input"
        )

        p2 = arcpy.Parameter(
            displayName="3. Shapefile das Sub-bacias (Polygon - subbacias_pg_cop_revised_734.shp)",
            name="in_subbacias",
            datatype="GPFeatureLayer",
            parameterType="Required",
            direction="Input"
        )
        p2.filter.list = ["Polygon"]

        p3 = arcpy.Parameter(
            displayName="4. Pasta de Saída (Folder - rios_principais_subbacias.xlsx e .shp)",
            name="out_folder",
            datatype="DEFolder",
            parameterType="Required",
            direction="Input"
        )

        p4 = arcpy.Parameter(
            displayName="5. Gerar também Rio Principal da Bacia Inteira (Polyline - rio_principal_bacia.shp)",
            name="gerar_rio_bacia",
            datatype="GPBoolean",
            parameterType="Optional",
            direction="Input"
        )
        p4.value = True

        return [p0, p1, p2, p3, p4]

    def execute(self, parameters, messages):
        caminho_fill = parameters[0].valueAsText
        caminho_acc = parameters[1].valueAsText
        shapefile_subbacias = parameters[2].valueAsText
        pasta_saida = parameters[3].valueAsText
        gerar_rio_bacia = parameters[4].value

        arcpy.env.overwriteOutput = True

        # =====================================================================
        # ETAPA 1: Leitura do MDE e Acumulação de Fluxo
        # =====================================================================
        arcpy.SetProgressor("step", "Etapa 1/6: Lendo rasters MDE e Acumulação...", 0, 6, 1)
        messages.addMessage("Etapa 1/6: Lendo MDE (Fill) e Acumulação de Fluxo...")

        raster_mde = arcpy.Raster(caminho_fill)
        raster_acumulacao = arcpy.Raster(caminho_acc)

        sr = raster_mde.spatialReference
        tamanho_celula = float(raster_mde.meanCellWidth)
        xmin = float(raster_mde.extent.XMin)
        ymax = float(raster_mde.extent.YMax)
        ll_point = arcpy.Point(raster_mde.extent.XMin, raster_mde.extent.YMin)

        mde = arcpy.RasterToNumPyArray(raster_mde, nodata_to_value=np.nan).astype(np.float64)
        acumulacao = arcpy.RasterToNumPyArray(raster_acumulacao, nodata_to_value=np.nan).astype(np.float64)

        mde[mde < -1e10] = np.nan
        acumulacao[acumulacao < 0] = np.nan

        n_linhas, n_colunas = mde.shape
        celula_valida = ~np.isnan(acumulacao) & ~np.isnan(mde)
        indices_validos = np.flatnonzero(celula_valida.ravel())
        numero_celulas = len(indices_validos)

        posicao_no_grafo = np.full(n_linhas * n_colunas, -1, dtype=np.int32)
        posicao_no_grafo[indices_validos] = np.arange(numero_celulas, dtype=np.int32)

        linha_da_celula, coluna_da_celula = np.divmod(indices_validos, n_colunas)
        mde_valido = mde.ravel()[indices_validos]
        acumulacao_valida = acumulacao.ravel()[indices_validos]

        messages.addMessage(
            f"  -> Grade: {n_linhas} x {n_colunas} | Células válidas: {numero_celulas:,} | "
            f"Célula: {tamanho_celula:.4f} m"
        )

        # =====================================================================
        # ETAPA 2 e 3: Reconstrução da Direção de Fluxo D8 e Grafo de Drenagem
        # =====================================================================
        arcpy.SetProgressorLabel("Etapa 2/6: Reconstruindo Direção de Fluxo D8 e Grafo...")
        arcpy.SetProgressorPosition(1)
        messages.addMessage("Etapa 2/6: Reconstruindo direção D8 fiel à acumulação original...")

        D8_DR = [0, 1, 1, 1, 0, -1, -1, -1]
        D8_DC = [1, 1, 0, -1, -1, -1, 0, 1]
        D8_PASSO = [
            tamanho_celula if (dr == 0 or dc == 0) else tamanho_celula * np.sqrt(2)
            for dr, dc in zip(D8_DR, D8_DC)
        ]

        viz_idx = np.full((8, numero_celulas), -1, dtype=np.int32)
        viz_decl = np.full((8, numero_celulas), -1e18, dtype=np.float64)

        for d in range(8):
            nl = linha_da_celula + D8_DR[d]
            nc = coluna_da_celula + D8_DC[d]
            dentro = (nl >= 0) & (nl < n_linhas) & (nc >= 0) & (nc < n_colunas)
            flat_n = np.where(dentro, nl * n_colunas + nc, 0)
            g_n = np.where(dentro, posicao_no_grafo[flat_n], -1)
            ok = g_n >= 0
            an = np.where(ok, acumulacao_valida[np.maximum(g_n, 0)], -1.0)
            cand = ok & (an > acumulacao_valida)
            viz_idx[d, cand] = g_n[cand]
            viz_decl[d, cand] = (mde_valido[cand] - mde_valido[g_n[cand]]) / D8_PASSO[d]

        ordem_8 = np.argsort(-viz_decl, axis=0, kind="mergesort")
        cols_idx = np.arange(numero_celulas)
        n_ord = viz_idx[ordem_8, cols_idx]
        s_ord = viz_decl[ordem_8, cols_idx]
        d_ord = np.array(D8_PASSO, dtype=np.float64)[ordem_8]

        n0, n1, n2, n3 = n_ord[0].tolist(), n_ord[1].tolist(), n_ord[2].tolist(), n_ord[3].tolist()
        s0, s1, s2, s3 = s_ord[0].tolist(), s_ord[1].tolist(), s_ord[2].tolist(), s_ord[3].tolist()
        d0, d1, d2, d3 = d_ord[0].tolist(), d_ord[1].tolist(), d_ord[2].tolist(), d_ord[3].tolist()

        R_lista = acumulacao_valida.tolist()
        need_lista = (acumulacao_valida + 1.0).tolist()
        jus_lista = [-1] * numero_celulas
        passo_lista_tmp = [0.0] * numero_celulas

        ordem_decrescente = np.argsort(-acumulacao_valida, kind="mergesort").tolist()

        for c in ordem_decrescente:
            nd0 = n0[c]
            if nd0 < 0:
                continue
            need = need_lista[c]
            if R_lista[nd0] >= need and s0[c] >= 0.0:
                jus_lista[c] = nd0
                passo_lista_tmp[c] = d0[c]
                R_lista[nd0] -= need
                continue
            nd1 = n1[c]
            if nd1 >= 0 and R_lista[nd1] >= need and s1[c] >= 0.0:
                jus_lista[c] = nd1
                passo_lista_tmp[c] = d1[c]
                R_lista[nd1] -= need
                continue
            nd2 = n2[c]
            if nd2 >= 0 and R_lista[nd2] >= need and s2[c] >= 0.0:
                jus_lista[c] = nd2
                passo_lista_tmp[c] = d2[c]
                R_lista[nd2] -= need
                continue
            nd3 = n3[c]
            if nd3 >= 0 and R_lista[nd3] >= need and s3[c] >= 0.0:
                jus_lista[c] = nd3
                passo_lista_tmp[c] = d3[c]
                R_lista[nd3] -= need
                continue
            jus_lista[c] = nd0
            passo_lista_tmp[c] = d0[c]
            R_lista[nd0] -= need

        celula_jusante = np.array(jus_lista, dtype=np.int32)
        comprimento_passo = np.array(passo_lista_tmp, dtype=np.float64)
        acumulacao_ativa = acumulacao_valida

        # =====================================================================
        # ETAPA 4 e 6: Ordem Topológica, Lup Global e Rio Principal da Bacia
        # =====================================================================
        arcpy.SetProgressorLabel("Etapa 3/6: Calculando comprimentos a montante (Lup)...")
        arcpy.SetProgressorPosition(2)
        messages.addMessage("Etapa 3/6: Calculando ordem topológica e comprimento global a montante (Lup)...")

        ordem_montante_para_jusante = np.argsort(acumulacao_ativa, kind="mergesort").tolist()
        jusante_lista = celula_jusante.tolist()
        passo_lista = comprimento_passo.tolist()

        maior_comprimento_a_montante = [0.0] * numero_celulas
        for i in ordem_montante_para_jusante:
            j = jusante_lista[i]
            if j >= 0:
                candidato = maior_comprimento_a_montante[i] + passo_lista[i]
                if candidato > maior_comprimento_a_montante[j]:
                    maior_comprimento_a_montante[j] = candidato
        maior_comprimento_a_montante = np.array(maior_comprimento_a_montante, dtype=np.float64)

        tem_jusante = celula_jusante >= 0
        origens = np.flatnonzero(tem_jusante)
        destinos = celula_jusante[tem_jusante]
        ordem_destinos = np.argsort(destinos, kind="mergesort")
        origens, destinos = origens[ordem_destinos], destinos[ordem_destinos]
        todas_as_celulas = np.arange(numero_celulas)
        inicio_montante = np.searchsorted(destinos, todas_as_celulas)
        fim_montante = np.searchsorted(destinos, todas_as_celulas, side="right")

        celula_atual = int(np.argmax(acumulacao_ativa))
        caminho_bacia = [celula_atual]
        while inicio_montante[celula_atual] < fim_montante[celula_atual]:
            vizinhas = origens[inicio_montante[celula_atual]:fim_montante[celula_atual]]
            valores = maior_comprimento_a_montante[vizinhas] + comprimento_passo[vizinhas]
            celula_atual = int(vizinhas[np.argmax(valores)])
            caminho_bacia.append(celula_atual)
        caminho_bacia = np.array(caminho_bacia[::-1])
        comprimento_rio_bacia_km = float(comprimento_passo[caminho_bacia[:-1]].sum() / 1000.0)
        messages.addMessage(f"  -> Rio principal da bacia inteira: {comprimento_rio_bacia_km:.2f} km")

        # =====================================================================
        # ETAPA 5: Leitura e Rasterização das Sub-bacias
        # =====================================================================
        arcpy.SetProgressorLabel("Etapa 4/6: Rasterizando sub-bacias...")
        arcpy.SetProgressorPosition(3)
        messages.addMessage("Etapa 4/6: Lendo atributos e rasterizando polígonos das sub-bacias...")

        arcpy.env.snapRaster = raster_mde
        arcpy.env.extent = raster_mde.extent

        campos_existentes = {f.name.lower(): f.name for f in arcpy.ListFields(shapefile_subbacias)}
        f_grid = campos_existentes.get("gridcode", "gridcode")
        f_id = campos_existentes.get("id", f_grid)
        f_fid_res = campos_existentes.get("fid_reserv", f_grid)
        f_area = campos_existentes.get("area", None)
        f_lrio = campos_existentes.get("lrio", None)

        atributos_sub = {}
        campos_busca = [f_grid, f_id, f_fid_res, "SHAPE@AREA"]
        if f_area:
            campos_busca.append(f_area)
        if f_lrio:
            campos_busca.append(f_lrio)

        with arcpy.da.SearchCursor(shapefile_subbacias, campos_busca) as cur:
            for row in cur:
                gc = int(row[0])
                idx_extra = 4
                area_m2 = float(row[idx_extra]) if (f_area and row[idx_extra] is not None) else float(row[3])
                if f_area:
                    idx_extra += 1
                lrio_val = float(row[idx_extra]) if (f_lrio and row[idx_extra] is not None) else 0.0
                atributos_sub[gc] = {
                    "Id": int(row[1]),
                    "FID_reserv": int(row[2]),
                    "area_km2": area_m2 / 1e6,
                    "Lrio_orig": lrio_val
                }

        caminho_raster_subbacias = os.path.join(arcpy.env.scratchFolder, "subbacias_raster_temp.tif")
        if arcpy.Exists(caminho_raster_subbacias):
            arcpy.management.Delete(caminho_raster_subbacias)

        arcpy.conversion.PolygonToRaster(
            shapefile_subbacias, f_grid, caminho_raster_subbacias,
            "CELL_CENTER", "NONE", tamanho_celula
        )

        rotulo_subbacia = arcpy.RasterToNumPyArray(
            arcpy.Raster(caminho_raster_subbacias),
            lower_left_corner=ll_point,
            ncols=n_colunas,
            nrows=n_linhas,
            nodata_to_value=-1
        ).astype(int)

        try:
            arcpy.management.Delete(caminho_raster_subbacias)
        except Exception:
            pass

        rotulo_validas = rotulo_subbacia.ravel()[indices_validos]
        rotulo = rotulo_validas.copy()
        for i in np.flatnonzero(rotulo < 0):
            l, c = linha_da_celula[i], coluna_da_celula[i]
            janela = rotulo_subbacia[max(l - 2, 0):l + 3, max(c - 2, 0):c + 3].ravel()
            janela = janela[janela >= 0]
            if len(janela) > 0:
                valores, contagens = np.unique(janela, return_counts=True)
                rotulo[i] = valores[contagens.argmax()]

        # =====================================================================
        # ETAPA 7, 8 e 9: Exutórios, Topologia, Lloc e Traçado por Sub-bacia
        # =====================================================================
        arcpy.SetProgressorLabel("Etapa 5/6: Traçando rio principal de cada sub-bacia...")
        arcpy.SetProgressorPosition(4)
        messages.addMessage("Etapa 5/6: Calculando exutórios, topologia, Lloc e traçados das sub-bacias...")

        ordem_por_rotulo_e_acumulacao = np.lexsort((acumulacao_ativa, rotulo))
        rotulo_ordenado = rotulo[ordem_por_rotulo_e_acumulacao]
        eh_ultima_do_grupo = np.r_[rotulo_ordenado[1:] != rotulo_ordenado[:-1], True]
        exutorio_da_subbacia = dict(zip(
            rotulo_ordenado[eh_ultima_do_grupo],
            ordem_por_rotulo_e_acumulacao[eh_ultima_do_grupo]
        ))

        rotulo_lista = rotulo.tolist()
        alcanca_o_exutorio = [False] * numero_celulas
        for exutorio in exutorio_da_subbacia.values():
            alcanca_o_exutorio[exutorio] = True
        for i in reversed(ordem_montante_para_jusante):
            j = jusante_lista[i]
            if j >= 0 and rotulo_lista[j] == rotulo_lista[i] and alcanca_o_exutorio[j]:
                alcanca_o_exutorio[i] = True
        fracao_que_alcanca = (pd.Series(alcanca_o_exutorio).groupby(rotulo).mean() * 100.0).to_dict()

        subbacia_a_jusante = {}
        for k, exutorio in exutorio_da_subbacia.items():
            destino = celula_jusante[exutorio]
            subbacia_a_jusante[k] = rotulo_lista[destino] if destino >= 0 else -1
        numero_subbacias_a_montante = {k: 0 for k in exutorio_da_subbacia}
        for k, destino in subbacia_a_jusante.items():
            if destino >= 0 and destino in numero_subbacias_a_montante:
                numero_subbacias_a_montante[destino] += 1

        maior_comprimento_local = [0.0] * numero_celulas
        for i in ordem_montante_para_jusante:
            j = jusante_lista[i]
            if j >= 0 and rotulo_lista[j] == rotulo_lista[i]:
                candidato = maior_comprimento_local[i] + passo_lista[i]
                if candidato > maior_comprimento_local[j]:
                    maior_comprimento_local[j] = candidato
        maior_comprimento_local = np.array(maior_comprimento_local, dtype=np.float64)

        def tracar_rio_de_nascente(k):
            celula = exutorio_da_subbacia[k]
            caminho = [celula]
            while True:
                vizinhas = origens[inicio_montante[celula]:fim_montante[celula]]
                vizinhas = vizinhas[rotulo[vizinhas] == k]
                if len(vizinhas) == 0:
                    break
                valores = maior_comprimento_local[vizinhas] + comprimento_passo[vizinhas]
                celula = int(vizinhas[np.argmax(valores)])
                caminho.append(celula)
            return caminho[::-1], float(maior_comprimento_local[exutorio_da_subbacia[k]])

        def tracar_rio_que_atravessa(k):
            celula = exutorio_da_subbacia[k]
            caminho = [celula]
            comprimento = 0.0
            while True:
                vizinhas = origens[inicio_montante[celula]:fim_montante[celula]]
                if len(vizinhas) == 0:
                    return caminho[::-1], comprimento, False
                celula = int(vizinhas[np.argmax(acumulacao_ativa[vizinhas])])
                comprimento += float(comprimento_passo[celula])
                caminho.append(celula)
                if rotulo[celula] != k:
                    return caminho[::-1], comprimento, True

        resultados = []
        caminhos = {}
        for k in sorted(exutorio_da_subbacia):
            if k < 0:
                continue
            exutorio = exutorio_da_subbacia[k]
            if numero_subbacias_a_montante[k] == 0:
                tipo = "1-nascente"
                caminho_k, comprimento_k = tracar_rio_de_nascente(k)
            else:
                caminho_k, comprimento_k, achou_entrada = tracar_rio_que_atravessa(k)
                if achou_entrada:
                    tipo = "2-atravessa"
                else:
                    tipo = "1-nascente"
                    caminho_k, comprimento_k = tracar_rio_de_nascente(k)

            cota_inicio = float(mde_valido[caminho_k[0]])
            cota_fim = float(mde_valido[caminho_k[-1]])
            L_km = comprimento_k / 1000.0
            Llfp_km = float(maior_comprimento_local[exutorio]) / 1000.0
            Lmont_km = float(maior_comprimento_a_montante[exutorio]) / 1000.0
            decl_m_km = (cota_inicio - cota_fim) / L_km if L_km > 0 else 0.0

            info_orig = atributos_sub.get(int(k), {"Id": int(k), "FID_reserv": int(k), "area_km2": 0.0, "Lrio_orig": 0.0})

            resultados.append({
                "gridcode": int(k),
                "Id": info_orig["Id"],
                "FID_reserv": info_orig["FID_reserv"],
                "tipo": tipo,
                "L_km": round(L_km, 3),
                "Llfp_km": round(Llfp_km, 3),
                "Lmont_km": round(Lmont_km, 3),
                "z_ini": round(cota_inicio, 3),
                "z_fim": round(cota_fim, 3),
                "decl_m_km": round(decl_m_km, 3),
                "area_km2": round(info_orig["area_km2"], 4),
                "sub_jus": int(subbacia_a_jusante[k]),
                "n_mont": int(numero_subbacias_a_montante[k]),
                "Lrio_orig": round(info_orig["Lrio_orig"], 2),
                "qc_pct": round(float(fracao_que_alcanca.get(k, 100.0)), 1)
            })
            caminhos[int(k)] = np.array(caminho_k)

        # =====================================================================
        # ETAPA 10: Exportação da Planilha Excel e Shapefiles
        # =====================================================================
        arcpy.SetProgressorLabel("Etapa 6/6: Exportando Planilha Excel e Shapefiles...")
        arcpy.SetProgressorPosition(5)
        messages.addMessage("Etapa 6/6: Gravando planilha Excel (.xlsx) e Shapefiles de saída...")

        linhas_excel = []
        for r in resultados:
            linhas_excel.append({
                "gridcode": r["gridcode"],
                "Id": r["Id"],
                "FID_reserv": r["FID_reserv"],
                "tipo": r["tipo"],
                "L_km (rio principal)": r["L_km"],
                "Llfp_km (maior rio desde nascente interna)": r["Llfp_km"],
                "Lmont_km (maior percurso total até o exutório)": r["Lmont_km"],
                "z_inicio_m": r["z_ini"],
                "z_exutorio_m": r["z_fim"],
                "declividade_m_km": r["decl_m_km"],
                "area_km2": round(r["area_km2"], 3),
                "sub_bacia_jusante (gridcode)": r["sub_jus"],
                "n_sub_bacias_montante": r["n_mont"],
                "Lrio_original": r["Lrio_orig"],
                "qc_pct_area_drenando_ao_exutorio": r["qc_pct"]
            })

        df_excel = pd.DataFrame(linhas_excel).sort_values("gridcode")
        caminho_excel = os.path.join(pasta_saida, "rios_principais_subbacias.xlsx")

        texto_leia_me = [
            f"Base: {os.path.basename(caminho_fill)} + {os.path.basename(caminho_acc)} (Copernicus 30 m, UTM 24S), direção de fluxo D8 reconstruída; sub-bacias: {os.path.basename(shapefile_subbacias)}",
            None,
            "tipo 1-nascente: o rio principal nasce dentro da sub-bacia e termina no exutório dela. L_km = caminho de fluxo mais longo dentro da sub-bacia (nascente -> exutório).",
            "tipo 2-atravessa: o rio principal (o de maior área de drenagem) entra vindo de uma sub-bacia a montante e atravessa esta até o exutório. L_km = comprimento do trecho dentro da sub-bacia (ponto de entrada -> exutório).",
            None,
            "Llfp_km: maior percurso a partir de uma nascente interna (só células da própria sub-bacia). Nas tipo 1 é igual a L_km.",
            "Lmont_km: maior percurso desde a nascente mais distante de toda a área a montante (inclui sub-bacias a montante) até o exutório.",
            "sub_jus: gridcode da sub-bacia para onde esta drena (-1 = exutório da bacia). n_mont: nº de sub-bacias que drenam diretamente para esta.",
            "qc_pct: % das células da sub-bacia que drenam (pela D8) até o exutório dela – indica o encaixe entre o polígono e o MDE.",
            "Lrio_original: coluna Lrio do shapefile original, para comparação.",
            f"Comprimentos D8: passo ortogonal = {tamanho_celula:.2f} m, diagonal = {tamanho_celula * np.sqrt(2):.2f} m."
        ]
        df_leia_me = pd.DataFrame({
            f"Rio principal de cada sub-bacia ({len(df_excel)}) – bacia do açude Pentecoste": texto_leia_me
        })

        with pd.ExcelWriter(caminho_excel, engine="openpyxl") as writer:
            df_excel.to_excel(writer, sheet_name="rios_subbacias", index=False)
            df_leia_me.to_excel(writer, sheet_name="leia-me", index=False)

        nome_shp_rios = "rios_principais_subbacias.shp"
        caminho_shp_rios = os.path.join(pasta_saida, nome_shp_rios)
        if arcpy.Exists(caminho_shp_rios):
            arcpy.management.Delete(caminho_shp_rios)

        arcpy.management.CreateFeatureclass(pasta_saida, nome_shp_rios, "POLYLINE", spatial_reference=sr)
        defs_campos = [
            ("gridcode", "LONG", None), ("Id", "LONG", None), ("FID_reserv", "LONG", None),
            ("tipo", "TEXT", 12), ("L_km", "DOUBLE", None), ("Llfp_km", "DOUBLE", None),
            ("Lmont_km", "DOUBLE", None), ("z_ini", "DOUBLE", None), ("z_fim", "DOUBLE", None),
            ("decl_m_km", "DOUBLE", None), ("area_km2", "DOUBLE", None),
            ("sub_jus", "LONG", None), ("n_mont", "LONG", None),
            ("Lrio_orig", "DOUBLE", None), ("qc_pct", "DOUBLE", None)
        ]
        for nome_c, tipo_c, tam_c in defs_campos:
            arcpy.management.AddField(caminho_shp_rios, nome_c, tipo_c, field_length=tam_c)

        nome_shp_pts = "pontos_rios_subbacias.shp"
        caminho_shp_pts = os.path.join(pasta_saida, nome_shp_pts)
        if arcpy.Exists(caminho_shp_pts):
            arcpy.management.Delete(caminho_shp_pts)

        arcpy.management.CreateFeatureclass(pasta_saida, nome_shp_pts, "POINT", spatial_reference=sr)
        arcpy.management.AddField(caminho_shp_pts, "gridcode", "LONG")
        arcpy.management.AddField(caminho_shp_pts, "ponto", "TEXT", field_length=10)
        arcpy.management.AddField(caminho_shp_pts, "cota_m", "DOUBLE")

        resultados_por_id = sorted(resultados, key=lambda x: x["Id"])
        nomes_cols_rios = ["SHAPE@"] + [c[0] for c in defs_campos]

        with arcpy.da.InsertCursor(caminho_shp_rios, nomes_cols_rios) as cur_rios, \
             arcpy.da.InsertCursor(caminho_shp_pts, ["SHAPE@", "gridcode", "ponto", "cota_m"]) as cur_pts:

            for reg in resultados_por_id:
                gc = reg["gridcode"]
                caminho_k = caminhos[gc]
                xs = xmin + (coluna_da_celula[caminho_k] + 0.5) * tamanho_celula
                ys = ymax - (linha_da_celula[caminho_k] + 0.5) * tamanho_celula

                if len(xs) == 1:
                    pts_arr = arcpy.Array([arcpy.Point(float(xs[0]), float(ys[0])),
                                           arcpy.Point(float(xs[0]), float(ys[0]))])
                else:
                    pts_arr = arcpy.Array([arcpy.Point(float(x), float(y)) for x, y in zip(xs, ys)])

                geom_linha = arcpy.Polyline(pts_arr, sr)
                cur_rios.insertRow([
                    geom_linha, reg["gridcode"], reg["Id"], reg["FID_reserv"], reg["tipo"],
                    reg["L_km"], reg["Llfp_km"], reg["Lmont_km"],
                    round(reg["z_ini"], 1), round(reg["z_fim"], 1),
                    reg["decl_m_km"], reg["area_km2"], reg["sub_jus"], reg["n_mont"],
                    reg["Lrio_orig"], reg["qc_pct"]
                ])

                tipo_ponto_ini = "nascente" if reg["tipo"] == "1-nascente" else "entrada"
                pt_ini = arcpy.PointGeometry(arcpy.Point(float(xs[0]), float(ys[0])), sr)
                pt_fim = arcpy.PointGeometry(arcpy.Point(float(xs[-1]), float(ys[-1])), sr)
                cur_pts.insertRow([pt_ini, gc, tipo_ponto_ini, round(reg["z_ini"], 1)])
                cur_pts.insertRow([pt_fim, gc, "exutorio", round(reg["z_fim"], 1)])

        caminho_shp_bacia = None
        if gerar_rio_bacia:
            nome_shp_bacia = "rio_principal_bacia.shp"
            caminho_shp_bacia = os.path.join(pasta_saida, nome_shp_bacia)
            if arcpy.Exists(caminho_shp_bacia):
                arcpy.management.Delete(caminho_shp_bacia)
            arcpy.management.CreateFeatureclass(pasta_saida, nome_shp_bacia, "POLYLINE", spatial_reference=sr)
            arcpy.management.AddField(caminho_shp_bacia, "comp_km", "DOUBLE")

            xb = xmin + (coluna_da_celula[caminho_bacia] + 0.5) * tamanho_celula
            yb = ymax - (linha_da_celula[caminho_bacia] + 0.5) * tamanho_celula
            arr_b = arcpy.Array([arcpy.Point(float(x), float(y)) for x, y in zip(xb, yb)])
            linha_b = arcpy.Polyline(arr_b, sr)
            with arcpy.da.InsertCursor(caminho_shp_bacia, ["SHAPE@", "comp_km"]) as cur_b:
                cur_b.insertRow([linha_b, round(comprimento_rio_bacia_km, 3)])

        try:
            projeto = arcpy.mp.ArcGISProject("CURRENT")
            mapa = projeto.activeMap or (projeto.listMaps()[0] if projeto.listMaps() else None)
            if mapa:
                if caminho_shp_bacia:
                    mapa.addDataFromPath(caminho_shp_bacia)
                mapa.addDataFromPath(caminho_shp_rios)
                mapa.addDataFromPath(caminho_shp_pts)
        except Exception as e:
            messages.addWarningMessage(f"Aviso ao adicionar camadas ao mapa ativo: {e}")

        arcpy.SetProgressorPosition(6)
        messages.addMessage("============================================================")
        messages.addMessage("PROCESSAMENTO CONCLUÍDO COM SUCESSO!")
        messages.addMessage(f"  -> Planilha Excel: {caminho_excel}")
        messages.addMessage(f"  -> Shapefile Rios: {caminho_shp_rios}")
        messages.addMessage(f"  -> Shapefile Pontos: {caminho_shp_pts}")
        messages.addMessage("============================================================")
