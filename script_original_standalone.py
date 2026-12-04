"""
Rio principal (caminho de fluxo mais longo) da bacia de Pentecoste
=================================================================

Entradas (já existentes na pasta de shapefiles):
  - fill_pentecoste.tif     MDE corrigido (Fill) — Copernicus 30 m, UTM 24S
  - flowacc_pentecoste.tif  Acumulação de fluxo (nº de células a montante)
  - (opcional) fdr_pentecoste.tif  Direção de fluxo D8 do ArcGIS (códigos 1,2,4,...,128)

Se o raster de direção de fluxo não existir, ele é reconstruído a partir do
Fill + FlowAcc (descida mais íngreme, escolhendo apenas vizinhos com acumulação
maior e "capacidade" de receber o fluxo). Para resultado 100% idêntico ao
ArcGIS, gere o Flow Direction no ArcGIS (Spatial Analyst > Hydrology >
Flow Direction sobre o fill_pentecoste.tif) e passe-o em --fdr.

Algoritmo:
  1. Grafo de drenagem: cada célula aponta para 1 vizinha a jusante (D8).
  2. Ordenando as células por acumulação crescente (ordem topológica),
     propaga-se para jusante o maior comprimento a montante:
         Lup[jusante] = max(Lup[jusante], Lup[célula] + passo)
     passo = tamanho da célula (ortogonal) ou tamanho*sqrt(2) (diagonal).
  3. Lup no exutório = comprimento do rio principal.
  4. Do exutório para montante, segue-se sempre a vizinha que realiza esse
     máximo, até chegar à nascente (célula sem contribuição).

Uso:
  python rio_principal.py --dir "C:/caminho/Shapefiles"
  python rio_principal.py --dir . --fdr fdr_pentecoste.tif
  python rio_principal.py --dir . --exutorio 470804 9579791   # outro exutório

Dependências: rasterio, numpy (geopandas + shapely opcionais para salvar .shp)
"""
import argparse
import os
import time

import numpy as np
import rasterio

# Códigos D8 do ArcGIS: (dlin, dcol)
D8 = {1: (0, 1), 2: (1, 1), 4: (1, 0), 8: (1, -1),
      16: (0, -1), 32: (-1, -1), 64: (-1, 0), 128: (-1, 1)}


def ler(path):
    with rasterio.open(path) as src:
        a = src.read(1, masked=True)
        return np.ma.filled(a.astype("float64"), np.nan), src.transform, src.crs


def reconstruir_d8(z, A):
    """D8 coerente com a acumulação: para cada célula (da maior para a menor
    acumulação) escolhe a vizinha mais íngreme que ainda tem 'espaço' para
    receber o fluxo (soma das contribuições não pode exceder sua acumulação)."""
    H, W = z.shape
    valid = ~np.isnan(A)
    zf = np.where(valid, z, np.nan).ravel().tolist()
    Af = np.where(valid, A, -1.0).ravel().tolist()
    R = list(Af)                       # capacidade restante de receber fluxo
    fdr = [0] * (H * W)
    idx = np.flatnonzero(valid)
    ordem = idx[np.argsort(-A.ravel()[idx], kind="stable")].tolist()
    viz = [(dr * W + dc, code, (2 ** 0.5 if dr and dc else 1.0), dr, dc)
           for code, (dr, dc) in D8.items()]
    for p in ordem:
        a = Af[p]; r, c = divmod(p, W); zc = zf[p]
        melhor, s_melhor, cabe, s_cabe = None, -1e18, None, -1e18
        for o, code, dist, dr, dc in viz:
            rr, cc = r + dr, c + dc
            if rr < 0 or rr >= H or cc < 0 or cc >= W:
                continue
            q = p + o
            if Af[q] <= a:             # jusante sempre tem acumulação maior
                continue
            s = (zc - zf[q]) / dist
            if s > s_melhor:
                s_melhor, melhor = s, (q, code)
            if R[q] >= a + 1 and s >= -1e-6 and s > s_cabe:
                s_cabe, cabe = s, (q, code)
        escolha = cabe or melhor
        if escolha is None:            # exutório
            continue
        q, code = escolha
        fdr[p] = code
        R[q] -= a + 1
    return np.array(fdr, dtype=np.uint8).reshape(H, W)


def rio_principal(fdr, A, cs, exutorio_rc=None):
    H, W = fdr.shape
    valid = ~np.isnan(A)
    idx = np.flatnonzero(valid)
    pos = np.full(H * W, -1); pos[idx] = np.arange(len(idx))
    r, c = np.divmod(idx, W)
    f = fdr.ravel()[idx]
    dr = np.zeros(len(idx), int); dc = np.zeros(len(idx), int)
    for k, (a, b) in D8.items():
        m = f == k; dr[m] = a; dc[m] = b
    rr, cc = r + dr, c + dc
    dentro = (f > 0) & (rr >= 0) & (rr < H) & (cc >= 0) & (cc < W)
    jus = np.full(len(idx), -1)
    jus[dentro] = pos[rr[dentro] * W + cc[dentro]]
    passo = np.where((dr != 0) & (dc != 0), cs * np.sqrt(2), cs)
    passo[jus < 0] = 0.0

    # Propagação em ordem topológica (acumulação crescente)
    ordem = np.argsort(A.ravel()[idx], kind="stable").tolist()
    jl, pl = jus.tolist(), passo.tolist()
    L = [0.0] * len(idx)
    for i in ordem:
        j = jl[i]
        if j >= 0:
            v = L[i] + pl[i]
            if v > L[j]:
                L[j] = v
    Lup = np.array(L)

    # Lista de vizinhos a montante
    m = jus >= 0
    src = np.flatnonzero(m); dst = jus[m]
    o = np.argsort(dst, kind="stable"); src, dst = src[o], dst[o]
    ini = np.searchsorted(dst, np.arange(len(idx)))
    fim = np.searchsorted(dst, np.arange(len(idx)), side="right")

    if exutorio_rc is None:
        p = int(np.argmax(A.ravel()[idx]))
    else:
        p = int(pos[exutorio_rc[0] * W + exutorio_rc[1]])
        if p < 0:
            raise ValueError("Exutório fora da bacia")
    caminho = [p]
    while ini[p] < fim[p]:
        ups = src[ini[p]:fim[p]]
        p = int(ups[np.argmax(Lup[ups] + passo[ups])])
        caminho.append(p)
    caminho = np.array(caminho[::-1])          # nascente -> exutório
    comp = passo[caminho[:-1]].sum()
    return idx[caminho], comp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=".")
    ap.add_argument("--fill", default="fill_pentecoste.tif")
    ap.add_argument("--acc", default="flowacc_pentecoste.tif")
    ap.add_argument("--fdr", default=None)
    ap.add_argument("--exutorio", nargs=2, type=float, default=None,
                    metavar=("X", "Y"), help="coordenadas UTM do exutório")
    ap.add_argument("--saida", default="rio_principal")
    a = ap.parse_args()

    z, T, crs = ler(os.path.join(a.dir, a.fill))
    A, _, _ = ler(os.path.join(a.dir, a.acc))
    cs = abs(T.a)
    H, W = z.shape

    t = time.time()
    if a.fdr:
        fdr, _, _ = ler(os.path.join(a.dir, a.fdr))
        fdr = np.nan_to_num(fdr).astype(np.uint8)
        print("Direção de fluxo lida de", a.fdr)
    else:
        print("Reconstruindo direção de fluxo D8 a partir de Fill + FlowAcc ...")
        fdr = reconstruir_d8(z, A)
    print(f"  ({time.time() - t:.0f} s)")

    rc = None
    if a.exutorio:
        col, lin = ~T * (a.exutorio[0], a.exutorio[1])
        rc = (int(lin), int(col))

    cel, comp = rio_principal(fdr, A, cs, rc)
    lin, col = np.divmod(cel, W)
    xs, ys = rasterio.transform.xy(T, lin, col)
    xs, ys = np.asarray(xs), np.asarray(ys)
    zz = z.ravel()[cel]
    passos = np.hypot(np.diff(xs), np.diff(ys))
    dist = np.concatenate([[0], np.cumsum(passos)])
    reta = np.hypot(xs[0] - xs[-1], ys[0] - ys[-1])

    print(f"\nComprimento do rio principal: {comp / 1000:.2f} km")
    print(f"Nascente : X={xs[0]:.0f}  Y={ys[0]:.0f}  cota={zz[0]:.1f} m")
    print(f"Exutório : X={xs[-1]:.0f}  Y={ys[-1]:.0f}  cota={zz[-1]:.1f} m")
    print(f"Desnível : {zz[0] - zz[-1]:.1f} m   Declividade média: {(zz[0] - zz[-1]) / comp * 1000:.2f} m/km")
    print(f"Sinuosidade (L / distância reta): {comp / reta:.2f}")

    # Perfil longitudinal em CSV
    out_csv = os.path.join(a.dir, a.saida + "_perfil.csv")
    np.savetxt(out_csv, np.column_stack([dist, xs, ys, zz]), delimiter=",",
               header="dist_nascente_m,x,y,cota_m", comments="", fmt="%.2f")
    print("Perfil salvo em", out_csv)

    # Linha em shapefile (se geopandas estiver instalado)
    try:
        import geopandas as gpd
        from shapely.geometry import LineString
        g = gpd.GeoDataFrame({"comp_km": [comp / 1000], "z_nasc": [zz[0]], "z_exut": [zz[-1]]},
                             geometry=[LineString(zip(xs, ys))], crs=crs)
        out_shp = os.path.join(a.dir, a.saida + ".shp")
        g.to_file(out_shp)
        print("Linha salva em", out_shp)
    except ImportError:
        print("geopandas não instalado: só o CSV foi salvo.")


if __name__ == "__main__":
    main()