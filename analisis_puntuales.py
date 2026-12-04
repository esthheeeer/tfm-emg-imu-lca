#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Analisis multiparametrico con VARIABLES PUNTUALES - VERSION 5
Complementa a la v4 (que trabaja con las curvas completas). Aqui cada repeticion y pierna se
resume en un vector de variables puntuales de CINEMATICA (rodilla) y de EMG (VM, VL, GMed), y
sobre ese vector se aplican PCA, k-medias, jerarquico (Ward) y Mapper.

Variables de rodilla (se calculan de la curva normalizada a 101 puntos y de la duracion real
del ciclo, asi que la pendiente y la velocidad conservan unidades de grados por segundo):
  ROM          rango de flexo-extension (grados)
  pct_fase_A   % del ciclo hasta la flexion maxima
  pend_A       pendiente media de la fase A (inicio -> flexion maxima), grados/s
  pend_B       pendiente media de la fase B (flexion maxima -> fin del ciclo), grados/s
  vpico_A/B    velocidad angular pico en cada fase, grados/s
  En sentarse-levantarse: A = descenso (sentarse), B = ascenso (levantarse).
  En subida de escalon: A = flexion hasta el maximo, B = extension hasta quedar de pie sobre el
  escalon (la correspondencia con "subir" y "bajar" es menos directa que en sentarse-levantarse).
Variables de EMG (VM, VL, GMed): pico (%MVC), media (%MVC) y t_pico (% del ciclo del pico).
Tambien se calcula la duracion del ciclo (solo descriptiva, no entra en los agrupamientos
porque en sentarse-levantarse es identica en las dos piernas de una misma repeticion).

Ademas del analisis no supervisado se guardan, por tarea:
  - efectos_y_lsi_<tarea>.csv: LSI (media, DE, rango entre pacientes) y diferencia estandarizada
    intra-paciente (intervenida - sana) de cada variable.
  - variables_por_repeticion.csv: todas las variables de cada repeticion y pierna.

REQUISITO: analisis_no_supervisado_conjunto_v4.py en la misma carpeta (se reutilizan su
segmentacion, el filtro de duraciones, la seleccion de curvas y Mapper).

USO
    python analisis_puntuales_v5.py --datos . --salida resultados_puntuales
"""
import os
os.environ.setdefault("LOKY_MAX_CPU_COUNT", "4")
import argparse
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import uniform_filter1d
from scipy.cluster.hierarchy import linkage, dendrogram, fcluster
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score, adjusted_rand_score
import networkx as nx

from analisis_no_supervisado_conjunto import (
    NPTS, SENALES, COL, K_FIJO, construir_tabla, filtrar_duraciones, seleccion, mapper)

PACIENTES = ["P1", "P2", "P4", "P8"]
NOMBRES = list(SENALES)
MUSC = ["VM", "VL", "GMed"]
VARS_CINEM = ["ROM", "pct_fase_A", "pend_A", "pend_B", "vpico_A", "vpico_B"]
VARS_EMG = [f"{m}_{k}" for m in MUSC for k in ("pico", "media", "t_pico")]
EXTRA = ["duracion_s"]
VARIANTES = {
    "puntuales_cinematica": VARS_CINEM,
    "puntuales_EMG": VARS_EMG,
    "puntuales_conjunto": VARS_CINEM + VARS_EMG,
}
VARIANTE_INDIVIDUAL = "puntuales_conjunto"


# ----------------------------------------------------------------- 1. VARIABLES PUNTUALES
def bloque(X, nombre):
    i = NOMBRES.index(nombre)
    return X[:, i * NPTS:(i + 1) * NPTS]


def vars_rodilla(c, dur):
    out = dict.fromkeys(VARS_CINEM, np.nan)
    if np.isnan(c).any():
        return out
    cs = uniform_filter1d(c, 5, mode="nearest")
    iA = int(np.argmax(cs))
    dt = dur / (NPTS - 1)
    out["ROM"] = float(c.max() - c.min())
    out["pct_fase_A"] = 100.0 * iA / (NPTS - 1)
    if 5 <= iA <= NPTS - 6:                       # pico no pegado a los extremos
        tA, tB = iA * dt, (NPTS - 1 - iA) * dt
        out["pend_A"] = float((cs[iA] - cs[0]) / tA)
        out["pend_B"] = float((cs[iA] - cs[-1]) / tB)
        v = np.gradient(cs, dt)
        out["vpico_A"] = float(v[:iA + 1].max())
        out["vpico_B"] = float((-v[iA:]).max())
    return out


def vars_emg(c, prefijo):
    if np.isnan(c).any():
        return {f"{prefijo}_pico": np.nan, f"{prefijo}_media": np.nan, f"{prefijo}_t_pico": np.nan}
    return {f"{prefijo}_pico": float(c.max()), f"{prefijo}_media": float(c.mean()),
            f"{prefijo}_t_pico": 100.0 * int(np.argmax(c)) / (NPTS - 1)}


def calcular_variables(meta, X):
    rod = bloque(X, "rodilla")
    emg = {m: bloque(X, m) for m in MUSC}
    filas = []
    for i in range(len(meta)):
        d = meta.dur_s.iloc[i]
        f = vars_rodilla(rod[i], d)
        for m in MUSC:
            f.update(vars_emg(emg[m][i], m))
        f["duracion_s"] = float(d)
        filas.append(f)
    return pd.DataFrame(filas)


# ----------------------------------------------------------------- 2. DESCRIPTIVO: LSI y EFECTOS
def efectos_y_lsi(m, F, cols):
    """Por paciente: LSI (media intervenida / media sana x 100) y diferencia estandarizada
    (intervenida - sana) / DE combinada. Despues, resumen entre pacientes."""
    filas = []
    for v in cols:
        lsi, dd = [], []
        for p in sorted(m.paciente.unique()):
            a = F.loc[(m.paciente == p) & (m.pierna == "intervenida"), v].dropna().values
            b = F.loc[(m.paciente == p) & (m.pierna == "sana"), v].dropna().values
            if len(a) < 3 or len(b) < 3:
                continue
            if b.mean() > 0:
                lsi.append(100 * a.mean() / b.mean())
            sd = np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)
            if sd > 1e-12:
                dd.append((a.mean() - b.mean()) / sd)
        filas.append(dict(variable=v, n_pacientes=len(lsi),
                          LSI_media=np.mean(lsi) if lsi else np.nan,
                          LSI_DE=np.std(lsi, ddof=1) if len(lsi) > 1 else np.nan,
                          LSI_min=np.min(lsi) if lsi else np.nan,
                          LSI_max=np.max(lsi) if lsi else np.nan,
                          d_media=np.mean(dd) if dd else np.nan,
                          d_DE=np.std(dd, ddof=1) if len(dd) > 1 else np.nan,
                          pacientes_con_d_positiva=int(np.sum(np.array(dd) > 0)) if dd else 0,
                          pacientes_con_d=len(dd)))
    return pd.DataFrame(filas).round(2)


# ----------------------------------------------------------------- 3. ANALISIS NO SUPERVISADO
def estandarizar_por_paciente(Z, pac):
    """Centra y escala cada variable dentro de cada paciente: quita las diferencias entre
    pacientes y conserva las diferencias entre sus dos piernas."""
    Z = Z.copy()
    for p in np.unique(pac):
        r = pac == p
        Z[r] = Z[r] - Z[r].mean(axis=0)
        s = Z[r].std(axis=0)
        s[s < 1e-12] = 1.0
        Z[r] = Z[r] / s
    return Z


def analizar_puntuales(meta_sel, F_sel, cols, nombre, salida, variante, con_mapper=True):
    m = meta_sel.reset_index(drop=True)
    Xs = F_sel[cols].values.astype(float)
    ok = ~np.isnan(Xs).any(axis=1)
    m, Xs = m[ok].reset_index(drop=True), Xs[ok]
    if len(m) < 8 or m.pierna.nunique() < 2:
        print(f"[{nombre}] omitido: pocas curvas ({len(m)}) o una sola pierna")
        return None
    pac = m.paciente.values
    npac = len(np.unique(pac))
    Z = estandarizar_por_paciente(Xs, pac)

    res = {"analisis": nombre, "variante": variante, "n_variables": len(cols),
           "n_pacientes": npac, "n_curvas": len(m),
           "n_intervenida": int((m.pierna == "intervenida").sum()),
           "n_sana": int((m.pierna == "sana").sum())}

    pca = PCA(n_components=min(10, len(m) - 1, len(cols))).fit(Z)
    sc = pca.transform(Z)
    var = pca.explained_variance_ratio_
    res["var_PC1"], res["var_PC2"] = round(var[0] * 100, 1), round(var[1] * 100, 1)
    nPC = int(np.searchsorted(np.cumsum(var), 0.80) + 1)
    res["PC_para_80pct"] = nPC
    pd.DataFrame({"variable": cols, "PC1": pca.components_[0], "PC2": pca.components_[1]}
                 ).round(3).to_csv(os.path.join(salida, f"cargas_{nombre}.csv"), index=False)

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
    print(f"\n[{nombre}] {len(cols)} variables, {len(m)} curvas | pierna x grupo k-medias (k={K_FIJO}):\n"
          f"{cont.to_string()}")
    if npac > 1:
        cp = pd.crosstab(m.paciente, km, rownames=["paciente"], colnames=["grupo_kmeans"])
        cp.to_csv(os.path.join(salida, f"contingencia_paciente_{nombre}.csv"))
        print(f"[{nombre}] paciente x grupo k-medias:\n{cp.to_string()}")

    G = None
    if con_mapper:
        G = mapper(sc[:, :2], Z)
        comp = nx.number_connected_components(G)
        pur = [max(np.mean(etiq[G.nodes[n]["miembros"]]), 1 - np.mean(etiq[G.nodes[n]["miembros"]]))
               for n in G.nodes]
        res.update(mapper_nodos=G.number_of_nodes(), mapper_componentes=comp,
                   mapper_curvas_por_nodo=round(float(np.mean(
                       [len(G.nodes[n]["miembros"]) for n in G.nodes])), 1),
                   mapper_pureza_pierna=round(float(np.mean(pur)), 2))

    # --- figura 2x2 (como la v4)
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
    if G is not None:
        pos = nx.spring_layout(G, seed=1, k=0.6)
        frac = [np.mean(etiq[G.nodes[n]["miembros"]]) for n in G.nodes]
        tam = [40 + 25 * len(G.nodes[n]["miembros"]) for n in G.nodes]
        nx.draw_networkx_edges(G, pos, ax=a, alpha=.4)
        sc_ = nx.draw_networkx_nodes(G, pos, ax=a, node_color=frac, cmap="coolwarm", vmin=0, vmax=1,
                                     node_size=tam, edgecolors="k")
        plt.colorbar(sc_, ax=a, label="fraccion de curvas de la pierna intervenida (rojo)")
        a.set_title(f"Mapper/TDA: {G.number_of_nodes()} nodos, {res['mapper_componentes']} componentes")
    a.axis("off")
    fig.tight_layout()
    fig.savefig(os.path.join(salida, f"fig_{nombre}.png"), dpi=160)
    plt.close(fig)

    # --- cargas de PC1 y PC2 (que variables mueven cada componente)
    fig, ax = plt.subplots(1, 2, figsize=(11, 0.32 * len(cols) + 1.5), sharey=True)
    y = np.arange(len(cols))
    for j in range(2):
        ax[j].barh(y, pca.components_[j], color="#4c72b0")
        ax[j].axvline(0, c="k", lw=.6)
        ax[j].set_title(f"PC{j+1} ({var[j]*100:.0f} %)")
    ax[0].set_yticks(y)
    ax[0].set_yticklabels(cols, fontsize=8)
    ax[0].invert_yaxis()
    fig.suptitle(f"Cargas de los componentes - {nombre}")
    fig.tight_layout()
    fig.savefig(os.path.join(salida, f"cargas_{nombre}.png"), dpi=140)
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

    out = m.copy()
    out["PC1"], out["PC2"] = sc[:, 0], sc[:, 1]
    out["cluster_kmeans"], out["cluster_jerarquico"] = km, hj
    out.to_csv(os.path.join(salida, f"puntuaciones_{nombre}.csv"), index=False)
    return res


# ----------------------------------------------------------------- 4. PRINCIPAL
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datos", required=True)
    ap.add_argument("--salida", default="resultados_puntuales")
    ap.add_argument("--pacientes", default="P1,P2,P4,P8",
                    help="pacientes del analisis (por defecto los cuatro con rodilla y EMG validos)")
    a = ap.parse_args()
    os.makedirs(a.salida, exist_ok=True)
    pacientes = a.pacientes.split(",")

    meta, X = construir_tabla(a.datos, pacientes)
    meta, X = filtrar_duraciones(meta, X)
    F = calcular_variables(meta, X)
    pd.concat([meta, F], axis=1).round(3).to_csv(
        os.path.join(a.salida, "variables_por_repeticion.csv"), index=False)

    todas = VARS_CINEM + VARS_EMG + EXTRA
    filas = []
    for tarea, etq in (("S", "S"), ("E", "TRABAJA")):
        idx = seleccion(meta, tarea, pacientes)
        tab = efectos_y_lsi(meta.iloc[idx].reset_index(drop=True),
                            F.iloc[idx].reset_index(drop=True), todas)
        tab.to_csv(os.path.join(a.salida, f"efectos_y_lsi_{etq}.csv"), index=False)
        print(f"\n=== LSI y diferencia estandarizada intra-paciente: {etq} ===")
        print(tab.to_string(index=False))

    for var, cols in VARIANTES.items():
        carpeta = os.path.join(a.salida, f"conjunto_{var}")
        os.makedirs(carpeta, exist_ok=True)
        for tarea, etq in (("S", "S"), ("E", "TRABAJA")):
            idx = seleccion(meta, tarea, pacientes)
            r = analizar_puntuales(meta.iloc[idx], F.iloc[idx], cols, f"{var}_{etq}", carpeta, var)
            if r:
                filas.append(r)
        if var == VARIANTE_INDIVIDUAL:
            for pid in pacientes:
                c2 = os.path.join(a.salida, "anexo_por_paciente", pid)
                os.makedirs(c2, exist_ok=True)
                for tarea, etq in (("S", "S"), ("E", "TRABAJA")):
                    idx = seleccion(meta, tarea, [pid])
                    r = analizar_puntuales(meta.iloc[idx], F.iloc[idx], cols, f"{pid}_{etq}", c2,
                                           f"{var}_individual", con_mapper=False)
                    if r:
                        filas.append(r)

    tab = pd.DataFrame(filas)
    tab.to_csv(os.path.join(a.salida, "resumen_puntuales.csv"), index=False)
    print("\n", tab.to_string())


if __name__ == "__main__":
    main()