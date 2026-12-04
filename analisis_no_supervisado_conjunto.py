#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Analisis no supervisado de las curvas - VERSION 4
Cambio respecto a la v3: la segmentacion replica la configuracion por paciente del
MATLAB (Tabla de configuracion): VL en P3, P4 y P8; rodilla en el resto, con las
separaciones minimas de cada paciente. Al empezar imprime una comparacion de las
repeticiones obtenidas con las de la Tabla 1 para comprobar que coinciden.

USO
    python analisis_no_supervisado_conjunto_v4.py --datos . --salida resultados_conjunto
"""
import os
os.environ.setdefault("LOKY_MAX_CPU_COUNT", "4")
import argparse, itertools, glob
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import find_peaks
from scipy.ndimage import uniform_filter1d
from scipy.cluster.hierarchy import linkage, dendrogram, fcluster
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans, AgglomerativeClustering
from sklearn.metrics import silhouette_score, adjusted_rand_score
import networkx as nx

FS = 2000
NPTS = 101
K_FIJO = 2
N_INTERVALOS = 4

# ----------------------------------------------------------------- CONFIGURACION
LADO_OPERADO = {"P1": "I", "P2": "I", "P3": "I", "P4": "D",
                "P5": "I", "P6": "I", "P7": "D", "P8": "D"}

# Senal de segmentacion y separacion minima (s) por paciente y tarea.
#   "mean": media de ambas rodillas | "D"/"I": rodilla | "VL_D"/"VL_I": envolvente del VL
# Ajustado tras comprobar la v4 frente a la Tabla 1: con la rodilla, la separacion de 0,8 s
# de la Tabla de configuracion parte cada ciclo de escalon en dos (el MATLAB usaba ademas el
# "intervalo activo", que aqui no se replica), asi que en escalon se usa 2,2 s. Con VL
# (P4 y P8) la segmentacion reproduce la Tabla 1. P3 no se pudo validar y queda fuera del
# analisis; aqui se deja con los ajustes de la v3 solo para que aparezca en la comprobacion.
CONFIG_SEG = {
    "P1": {"S": ("mean", 0.8), "ED": ("D", 2.2),    "EI": ("I", 2.2)},
    "P2": {"S": ("mean", 0.8), "ED": ("D", 2.2),    "EI": ("I", 2.2)},
    "P3": {"S": ("mean", 0.8), "ED": ("D", 2.2),    "EI": ("I", 2.2)},
    "P4": {"S": ("mean", 0.8), "ED": ("VL_D", 2.0), "EI": ("VL_I", 2.0)},
    "P5": {"S": ("D", 0.8),    "ED": ("D", 2.2),    "EI": ("D", 2.2)},
    "P6": {"S": ("mean", 0.8), "ED": ("D", 2.2),    "EI": ("I", 2.2)},
    "P7": {"S": ("D", 0.8),    "ED": ("D", 2.2),    "EI": ("D", 1.8)},
    "P8": {"S": ("mean", 0.8), "ED": ("VL_D", 2.0), "EI": ("VL_I", 2.0)},
}
# Excepciones por serie (P1: S2B se segmento con la rodilla derecha)
SEGMENTAR_CON = {("P1", "S2B"): "D"}

# Repeticiones de la Tabla 1 (S, ED, EI) para la comprobacion
TABLA1 = {"P1": (12, 13, 8), "P2": (11, 15, 15), "P3": (10, 13, 10), "P4": (11, 14, 12),
          "P5": (11, 13, 12), "P6": (8, 7, 4), "P7": (9, 7, 7), "P8": (8, 10, 11)}

SENALES = {"rodilla": "Rodilla_Flex", "VM": "VM_{L}_pctMVC", "VL": "VL_{L}_pctMVC",
           "BF": "BF_{L}_pctMVC", "GMed": "GM_{L}_pctMVC"}

VARIANTES = {
    "rodilla_EMG": dict(senales=["rodilla", "VM", "VL", "GMed"], pacientes=["P1", "P2", "P4", "P8"]),
    "solo_EMG":    dict(senales=["VM", "VL", "GMed"],            pacientes=["P1", "P2", "P4", "P8"]),
    "solo_rodilla": dict(senales=["rodilla"],                    pacientes=["P1", "P2", "P4", "P8"]),
}
VARIANTE_ANEXO = "rodilla_EMG"
COL = {"intervenida": "#d62728", "sana": "#1f77b4"}


def col(nombre, lado):
    return nombre.replace("{L}", lado) if "{L}" in nombre else f"{nombre}_{lado}"


# ----------------------------------------------------------------- 1. SEGMENTACION
def senal_base(d, spec):
    if spec.startswith("VL_"):
        c = col(SENALES["VL"], spec[-1])
        return d[c].values.astype(float) if c in d.columns else None
    D, I = d["Rodilla_Flex_D"].values.astype(float), d["Rodilla_Flex_I"].values.astype(float)
    if spec == "D":
        return D
    if spec == "I":
        return I
    if np.isnan(D).all() and np.isnan(I).all():
        return None
    with np.errstate(all="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return np.nanmean(np.vstack([D, I]), axis=0)


def segmentar(d, spec, sep, ventana=0.6):
    s0 = senal_base(d, spec)
    if s0 is None or np.isnan(s0).all():
        return []
    es_vl = spec.startswith("VL_")
    s = uniform_filter1d(pd.Series(s0).interpolate(limit_direction="both").values, int(0.05 * FS))
    prom = 15 if es_vl else 8
    pk, _ = find_peaks(s, prominence=prom, distance=int(sep * FS), height=0.35 * np.nanmax(s))
    if len(pk) == 0:
        return []
    P = np.median(np.diff(pk)) if len(pk) > 1 else 3 * FS
    lims = []
    for i, p in enumerate(pk):
        if es_vl:      # limites en el punto medio entre picos
            a = int((pk[i - 1] + p) // 2) if i > 0 else max(0, int(p - P / 2))
            if i < len(pk) - 1:
                b = int((p + pk[i + 1]) // 2)
            else:
                b = int(p + P / 2)
                if b >= len(s) - 0.05 * FS:
                    continue
        else:          # limites en los valles
            a0 = max(0, int(p - ventana * P)) if i == 0 else pk[i - 1]
            a = a0 + int(np.argmin(s[a0:p]))
            if i == len(pk) - 1:
                hi = min(len(s) - 1, int(p + ventana * P))
                b = p + int(np.argmin(s[p:hi + 1]))
                if b >= len(s) - 0.05 * FS:
                    continue
            else:
                b = p + int(np.argmin(s[p:pk[i + 1]]))
        lims.append((a, b))
    dur = np.array([(b - a) / FS for a, b in lims])
    if len(dur):
        lims = [l for l, du in zip(lims, dur) if du >= 0.5 * np.median(dur)]
    return lims


def normalizar(x, a, b):
    nulo = np.full(NPTS, np.nan)
    seg = np.asarray(x[a:b], dtype=float)
    if len(seg) < 10 or np.isnan(seg).mean() > 0.10:
        return nulo
    seg = pd.Series(seg).interpolate(limit_direction="both").values
    return np.interp(np.linspace(0, 1, NPTS), np.linspace(0, 1, len(seg)), seg)


def buscar_archivos(datos, pid):
    pat1 = os.path.join(datos, pid, "**", f"*_{pid}_senales_procesadas.csv")
    pat2 = os.path.join(datos, f"*_{pid}_senales_procesadas.csv")
    return sorted(set(glob.glob(pat1, recursive=True) + glob.glob(pat2)))


def construir_tabla(datos, pacientes):
    filas = []
    nombres = list(SENALES)
    for pid in pacientes:
        ficheros = buscar_archivos(datos, pid)
        if not ficheros:
            print(f"AVISO: no se encontraron CSV de {pid}")
            continue
        for fp in ficheros:
            arch = os.path.basename(fp).split(f"_{pid}_")[0]
            if arch.startswith("EI"):
                tarea = "EI"
            elif arch.startswith("ED"):
                tarea = "ED"
            elif arch.startswith("S"):
                tarea = "S"
            else:
                continue
            spec, sep = CONFIG_SEG[pid][tarea]
            spec = SEGMENTAR_CON.get((pid, arch), spec)
            d = pd.read_csv(fp)
            try:
                lims = segmentar(d, spec, sep)
            except Exception as e:
                print(f"AVISO: segmentacion fallida en {pid}/{arch}: {e}")
                continue
            if not lims:
                print(f"AVISO: 0 repeticiones en {pid}/{arch} (senal {spec})")
            for r, (a, b) in enumerate(lims, 1):
                for lado in ("D", "I"):
                    bloques = []
                    for nm in nombres:
                        c = col(SENALES[nm], lado)
                        bloques.append(normalizar(d[c].values, a, b) if c in d.columns
                                       else np.full(NPTS, np.nan))
                    filas.append(dict(paciente=pid, archivo=f"{pid}_{arch}", tarea=tarea, rep=r,
                                      lado=lado,
                                      pierna="intervenida" if lado == LADO_OPERADO[pid] else "sana",
                                      dur_s=(b - a) / FS, X=np.concatenate(bloques)))
    meta = pd.DataFrame([{k: v for k, v in f.items() if k != "X"} for f in filas])
    X = np.vstack([f["X"] for f in filas])
    return meta, X


def columnas(senales):
    nombres = list(SENALES)
    return np.concatenate([np.arange(nombres.index(s) * NPTS, (nombres.index(s) + 1) * NPTS)
                           for s in senales])


def estandarizar_por_paciente(Z, pacientes, nbloques):
    Z = Z.copy()
    for p in np.unique(pacientes):
        r = pacientes == p
        Z[r] -= Z[r].mean(axis=0)
        for k in range(nbloques):
            sl = slice(k * NPTS, (k + 1) * NPTS)
            Z[r, sl] /= Z[r, sl].std() + 1e-12
    return Z


def escalar_por_senal(Z, nbloques):
    Z = Z - Z.mean(axis=0)
    for k in range(nbloques):
        sl = slice(k * NPTS, (k + 1) * NPTS)
        Z[:, sl] /= Z[:, sl].std() + 1e-12
    return Z


# ----------------------------------------------------------------- 2. MAPPER
def mapper(lente, Z, n_int=N_INTERVALOS, solape=0.4, eps_perc=60):
    from scipy.spatial.distance import pdist, squareform
    dist = squareform(pdist(Z))
    umbral = np.percentile(dist[np.triu_indices_from(dist, 1)], eps_perc)
    mins, maxs = lente.min(0), lente.max(0)
    ancho = (maxs - mins) / (n_int - (n_int - 1) * solape)
    paso = ancho * (1 - solape)
    G, nodos = nx.Graph(), []
    for i, j in itertools.product(range(n_int), range(n_int)):
        lo = mins + np.array([i, j]) * paso
        hi = lo + ancho
        idx = np.where(np.all((lente >= lo) & (lente <= hi), axis=1))[0]
        if len(idx) == 0:
            continue
        if len(idx) == 1:
            labs = np.array([0])
        else:
            labs = AgglomerativeClustering(n_clusters=None, distance_threshold=umbral,
                                           linkage="single", metric="precomputed"
                                           ).fit_predict(dist[np.ix_(idx, idx)])
        for l in np.unique(labs):
            nodos.append(set(idx[labs == l]))
    for n, m in enumerate(nodos):
        G.add_node(n, miembros=sorted(m))
    for a, b in itertools.combinations(range(len(nodos)), 2):
        if nodos[a] & nodos[b]:
            G.add_edge(a, b)
    return G


# ----------------------------------------------------------------- 3. ANALISIS
def analizar(meta, X, idx, senales, nombre, salida, por_paciente=True):
    m = meta.iloc[idx].reset_index(drop=True)
    cols = columnas(senales)
    Xs = X[idx][:, cols]
    nb = len(senales)
    ok = ~np.isnan(Xs).any(axis=1)
    m, Xs = m[ok].reset_index(drop=True), Xs[ok]
    if len(m) < 8 or m.pierna.nunique() < 2:
        print(f"[{nombre}] omitido: pocas curvas ({len(m)}) o una sola pierna")
        return None
    pac = m.paciente.values
    npac = len(np.unique(pac))
    Z = estandarizar_por_paciente(Xs, pac, nb) if por_paciente else Xs
    Z = escalar_por_senal(Z, nb)

    res = {"analisis": nombre, "n_pacientes": npac, "n_curvas": len(m),
           "n_intervenida": int((m.pierna == "intervenida").sum()),
           "n_sana": int((m.pierna == "sana").sum())}

    pca = PCA(n_components=min(10, len(m) - 1)).fit(Z)
    sc = pca.transform(Z)
    var = pca.explained_variance_ratio_
    res["var_PC1"], res["var_PC2"] = round(var[0] * 100, 1), round(var[1] * 100, 1)
    nPC = int(np.searchsorted(np.cumsum(var), 0.80) + 1)
    res["PC_para_80pct"] = nPC

    S = sc[:, :max(nPC, 2)]
    etiq = (m.pierna == "intervenida").astype(int).values
    sil = {k: silhouette_score(S, KMeans(k, n_init=20, random_state=0).fit_predict(S))
           for k in (2, 3, 4) if len(m) > k}
    km = KMeans(K_FIJO, n_init=20, random_state=0).fit_predict(S)
    Zl = linkage(S, "ward")
    hj = fcluster(Zl, K_FIJO, "maxclust")
    res.update(silueta_k2=round(sil[2], 2), k_mejor_silueta=max(sil, key=sil.get),
               ARI_kmeans_vs_pierna=round(adjusted_rand_score(etiq, km), 2),
               ARI_jerarq_vs_pierna=round(adjusted_rand_score(etiq, hj), 2),
               ARI_kmeans_vs_paciente=round(adjusted_rand_score(pac, km), 2) if npac > 1 else np.nan,
               ARI_kmeans_vs_serie=round(adjusted_rand_score(m.archivo, km), 2),
               ARI_kmeans_vs_lado=round(adjusted_rand_score(m.lado, km), 2))

    cont = pd.crosstab(m.pierna, km, rownames=["pierna"], colnames=["grupo_kmeans"])
    cont.to_csv(os.path.join(salida, f"contingencia_{nombre}.csv"))
    print(f"\n[{nombre}] pierna x grupo k-medias (k={K_FIJO}):\n{cont.to_string()}")
    if npac > 1:
        cp = pd.crosstab(m.paciente, km, rownames=["paciente"], colnames=["grupo_kmeans"])
        cp.to_csv(os.path.join(salida, f"contingencia_paciente_{nombre}.csv"))
        print(f"[{nombre}] paciente x grupo k-medias:\n{cp.to_string()}")

    G = mapper(sc[:, :2], Z)
    comp = nx.number_connected_components(G)
    pur = [max(np.mean(etiq[G.nodes[n]["miembros"]]), 1 - np.mean(etiq[G.nodes[n]["miembros"]]))
           for n in G.nodes]
    res.update(mapper_nodos=G.number_of_nodes(), mapper_componentes=comp,
               mapper_curvas_por_nodo=round(float(np.mean([len(G.nodes[n]["miembros"])
                                                           for n in G.nodes])), 1),
               mapper_pureza_pierna=round(float(np.mean(pur)), 2))

    fig, ax = plt.subplots(2, 2, figsize=(12, 10))
    a = ax[0, 0]
    for p, c in COL.items():
        k = (m.pierna == p).values
        a.scatter(sc[k, 0], sc[k, 1], c=c, label=p, s=40, edgecolor="k", lw=.4)
    a.set(xlabel=f"PC1 ({var[0]*100:.0f} %)", ylabel=f"PC2 ({var[1]*100:.0f} %)",
          title=f"PCA - {nombre} (color = pierna)")
    a.legend()
    a = ax[0, 1]
    a.scatter(sc[:, 0], sc[:, 1], c=km, cmap="Set2", s=40, edgecolor="k", lw=.4)
    a.set(xlabel="PC1", ylabel="PC2", title=f"k-medias (k={K_FIJO}, silueta {sil[2]:.2f})")
    a = ax[1, 0]
    thr = (Zl[-(K_FIJO - 1), 2] + Zl[-K_FIJO, 2]) / 2
    dn = dendrogram(Zl, ax=a, no_labels=True, color_threshold=thr)
    h = 0.02 * Zl[:, 2].max()
    for i, p in enumerate(m.pierna.values[dn["leaves"]]):
        a.add_patch(plt.Rectangle((i * 10, -h), 10, h, color=COL[p], clip_on=False))
    a.set_title("Jerarquico (Ward); barra inferior: pierna")
    a = ax[1, 1]
    pos = nx.spring_layout(G, seed=1, k=0.6)
    frac = [np.mean(etiq[G.nodes[n]["miembros"]]) for n in G.nodes]
    tam = [40 + 25 * len(G.nodes[n]["miembros"]) for n in G.nodes]
    nx.draw_networkx_edges(G, pos, ax=a, alpha=.4)
    sc_ = nx.draw_networkx_nodes(G, pos, ax=a, node_color=frac, cmap="coolwarm", vmin=0, vmax=1,
                                 node_size=tam, edgecolors="k")
    plt.colorbar(sc_, ax=a, label="fraccion de curvas de la pierna intervenida (rojo)")
    a.set_title(f"Mapper/TDA: {G.number_of_nodes()} nodos, {comp} componentes")
    a.axis("off")
    fig.tight_layout()
    fig.savefig(os.path.join(salida, f"fig_{nombre}.png"), dpi=160)
    plt.close(fig)

    if npac > 1:
        fig, a = plt.subplots(figsize=(6.5, 5.5))
        for i, p in enumerate(sorted(np.unique(pac))):
            k = pac == p
            a.scatter(sc[k, 0], sc[k, 1], s=40, edgecolor="k", lw=.4, label=p,
                      marker="o" if i < 5 else "s")
        a.set(xlabel=f"PC1 ({var[0]*100:.0f} %)", ylabel=f"PC2 ({var[1]*100:.0f} %)",
              title=f"PCA - {nombre} (color = paciente)")
        a.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(os.path.join(salida, f"fig_{nombre}_pacientes.png"), dpi=150)
        plt.close(fig)

    fig, ax = plt.subplots(1, nb, figsize=(3.4 * nb, 3.2), squeeze=False)
    t = np.linspace(0, 100, NPTS)
    Xo = X[idx][:, cols][ok]
    for k, nm in enumerate(senales):
        for p, c in COL.items():
            Y = Xo[(m.pierna == p).values][:, k * NPTS:(k + 1) * NPTS]
            ax[0, k].plot(t, Y.mean(0), c=c, label=f"{p} (n={len(Y)})")
            ax[0, k].fill_between(t, Y.mean(0) - Y.std(0), Y.mean(0) + Y.std(0), color=c, alpha=.2)
        ax[0, k].set_title(nm)
        ax[0, k].set_xlabel("% ciclo")
    ax[0, 0].legend(fontsize=8)
    fig.suptitle(f"Curvas medias +- DE - {nombre}")
    fig.tight_layout()
    fig.savefig(os.path.join(salida, f"curvas_{nombre}.png"), dpi=140)
    plt.close(fig)

    out = m.copy()
    out["PC1"], out["PC2"] = sc[:, 0], sc[:, 1]
    out["cluster_kmeans"], out["cluster_jerarquico"] = km, hj
    out.to_csv(os.path.join(salida, f"puntuaciones_{nombre}.csv"), index=False)
    return res


def seleccion(meta, tarea, pacientes):
    en = meta.paciente.isin(pacientes)
    if tarea == "S":
        return np.where(en & (meta.tarea == "S"))[0]
    return np.where(en & (((meta.tarea == "ED") & (meta.lado == "D")) |
                          ((meta.tarea == "EI") & (meta.lado == "I"))))[0]


def filtrar_duraciones(meta, X, factor=2.0):
    """Descarta repeticiones de duracion superior a `factor` veces la mediana de su paciente y tarea
    (ciclos que incluyen una pausa o dos ciclos fundidos). La inferior (<0,5 x mediana) ya se
    aplica al segmentar."""
    med = meta.groupby(["paciente", "tarea"]).dur_s.transform("median")
    malo = (meta.dur_s > factor * med).values
    if malo.any():
        r = meta[malo].drop_duplicates(["archivo", "rep"])
        print(f"\nFiltro de duracion (> {factor} x mediana): se descartan {len(r)} repeticiones")
        print(r[["paciente", "archivo", "rep", "dur_s"]].round(2).to_string(index=False))
    return meta[~malo].reset_index(drop=True), X[~malo]


def comprobar_repeticiones(meta):
    """Compara las repeticiones obtenidas con las de la Tabla 1 y marca duraciones atipicas."""
    r = meta.drop_duplicates(["archivo", "rep"])
    obt = r.groupby(["paciente", "tarea"]).size().unstack(fill_value=0)
    print("\n=== COMPROBACION frente a la Tabla 1 (S, ED, EI): obtenido / Tabla 1 ===")
    for pid in sorted(TABLA1):
        if pid not in obt.index:
            continue
        o = tuple(int(obt.loc[pid].get(t, 0)) for t in ("S", "ED", "EI"))
        e = TABLA1[pid]
        marca = "" if o == e else "   <-- NO COINCIDE"
        print(f"{pid}: obtenido {o}  Tabla 1 {e}{marca}")
    r = r.copy()
    r["grupo"] = r.tarea.where(r.tarea == "S", "E")
    med = r.groupby(["paciente", "grupo"]).dur_s.transform("median")
    sosp = r[(r.dur_s / med > 1.5) | (r.dur_s / med < 0.6)]
    print(f"\nRepeticiones con duracion >1,5x o <0,6x la mediana: {len(sosp)} de {len(r)}")
    if len(sosp):
        print(sosp[["paciente", "archivo", "rep", "dur_s"]].round(2).to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datos", required=True)
    ap.add_argument("--salida", default="resultados_conjunto")
    ap.add_argument("--pacientes", default="P1,P2,P3,P4,P5,P6,P7,P8")
    a = ap.parse_args()
    os.makedirs(a.salida, exist_ok=True)

    meta, X = construir_tabla(a.datos, a.pacientes.split(","))
    meta, X = filtrar_duraciones(meta, X)
    meta.to_csv(os.path.join(a.salida, "repeticiones_usadas.csv"), index=False)

    comprobar_repeticiones(meta)
    print("\nDuracion media del ciclo (s) en escalon, pierna que trabaja, por paciente y pierna:")
    esc = meta.iloc[seleccion(meta, "E", meta.paciente.unique())]
    print(esc.groupby(["paciente", "pierna"]).dur_s.agg(["mean", "std", "count"]).round(2).to_string())
    print("\nDuracion media (s) en escalon por pierna, todos:")
    print(esc.groupby("pierna").dur_s.agg(["mean", "std", "count"]).round(2).to_string())

    filas = []
    for var, cfg in VARIANTES.items():
        carpeta = os.path.join(a.salida, f"conjunto_{var}")
        os.makedirs(carpeta, exist_ok=True)
        for tarea, etq in (("S", "S"), ("E", "TRABAJA")):
            idx = seleccion(meta, tarea, cfg["pacientes"])
            r = analizar(meta, X, idx, cfg["senales"], f"{var}_{etq}", carpeta)
            if r:
                r["variante"] = var
                filas.append(r)
        if var == VARIANTE_ANEXO:
            for pid in cfg["pacientes"]:
                c2 = os.path.join(a.salida, "anexo_por_paciente", pid)
                os.makedirs(c2, exist_ok=True)
                for tarea, etq in (("S", "S"), ("E", "TRABAJA")):
                    idx = seleccion(meta, tarea, [pid])
                    r = analizar(meta, X, idx, cfg["senales"], f"{pid}_{etq}", c2,
                                 por_paciente=False)
                    if r:
                        r["variante"] = f"{var}_individual"
                        filas.append(r)

    tab = pd.DataFrame(filas)
    tab.to_csv(os.path.join(a.salida, "resumen_analisis.csv"), index=False)
    print("\n", tab.to_string())


if __name__ == "__main__":
    main()