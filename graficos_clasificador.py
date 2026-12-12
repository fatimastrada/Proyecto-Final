# -*- coding: utf-8 -*-
"""
graficos_clasificador.py - Figuras del clasificador de riesgo de FA para la tesis
(Seccion 7.8). Lee los mismos CSV que evaluar_final.py, asi que los numeros de
las figuras coinciden con los de las tablas.

Uso (en la carpeta codig_tesis):
    python graficos_clasificador.py
Las figuras se guardan en Score_onda_P\\figuras (PNG a 300 dpi, 16 cm de ancho).

Necesita, en Score_onda_P:
  svm_cv_oof_latido_inf_demog.csv, red_cv_oof_ambas.csv, gb_cv_oof.csv
  svm_prueba_nueva_predicciones_latido_inf_demog.csv, red_prueba_nueva_ambas.csv, gb_prueba_nueva.csv
  score_FA_prueba_nueva.csv
No necesita torch.
"""
import csv
import sys
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from sklearn.metrics import roc_auc_score, roc_curve

DIR = Path(r"C:\Users\Fatim\Desktop\Facultad\Tesis\Score_onda_P")
if len(sys.argv) > 1:
    DIR = Path(sys.argv[1])
SAL = DIR / "figuras"
SAL.mkdir(exist_ok=True)

VARIANTE_SVM = "latido_inf_demog"
SENS_INFORMADA = 0.76                       # umbral que se informa
PCT = round(100 * SENS_INFORMADA)
SENS_TABLA = (0.70, 0.75, 0.76, 0.77, 0.78, 0.80)  # umbrales de la tabla
CORTE_SCORE = 7

# AUC por validacion cruzada de cada variante (Tabla de la Seccion 7.8.1).
# Completar los None con la salida de cada corrida; los None no se dibujan.
VARIANTES = [
    ("Score P + ECG, hasta 3 años", 0.666, "ref"),
    ("SVM inicial", 0.686, "svm"),          # verificar
    ("SVM con forma de la P", None, "svm"),
    ("SVM latido", 0.742, "svm"),
    ("SVM con informe y ángulo QRS-T", 0.746, "svm"),
    ("SVM con informe, edad y sexo", 0.749, "svm"),
    ("Red neuronal", 0.749, "otro"),
    ("Gradient boosting", 0.750, "otro"),
    ("Ensamble", 0.762, "final"),
]
# Score de FA en la validacion cruzada (variante P + ECG hasta 3 anios, corte de Youden por ronda)
SCORE_CV = dict(sens=56.5, prec=75.5)

# ---------------------------------------------------------------- estilo
AZUL = "#2F6DB5"          # acento: el clasificador final
GRIS = "#7F7F7F"
GRIS_C = "#BFBFBF"
GRIS_O = "#4D4D4D"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": GRIS_O,
    "axes.titleweight": "bold", "axes.titlelocation": "left", "legend.frameon": False,
    "savefig.dpi": 300, "savefig.bbox": "tight",
})
ANCHO = 16 / 2.54


def coma(x, dec=0):     # porcentajes redondeados a enteros en todas las figuras (0,5 hacia arriba)
    q = Decimal(1).scaleb(-dec)
    return str(Decimal(repr(float(x))).quantize(q, rounding=ROUND_HALF_UP)).replace(".", ",")


def fmt_pct(dec=0):
    return FuncFormatter(lambda v, _: coma(v, dec))


def fmt_dec(dec=1):
    return FuncFormatter(lambda v, _: coma(v, dec))


def guardar(fig, nombre):
    fig.savefig(SAL / nombre)
    plt.close(fig)
    print("  ", nombre)


# ---------------------------------------------------------------- datos
def leer(path, col):
    out = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            out[int(float(r["study_id"]))] = (float(r[col]), int(float(r["subject_id"])), int(float(r["FA"])))
    return out


def pesos_paciente(sid):
    _, inv, cnt = np.unique(sid, return_inverse=True, return_counts=True)
    return 1.0 / cnt[inv]


def umbral_sens(s, y, objetivo):
    sp = np.sort(s[y == 1])[::-1]
    return sp[max(int(np.ceil(objetivo * len(sp))) - 1, 0)]


def metricas(s, y, t):
    VP = int(np.sum((s >= t) & (y == 1))); FP = int(np.sum((s >= t) & (y == 0)))
    FN = int(np.sum((s < t) & (y == 1))); VN = int(np.sum((s < t) & (y == 0)))
    return dict(VP=VP, FP=FP, FN=FN, VN=VN, sens=100 * VP / max(VP + FN, 1),
                espec=100 * VN / max(VN + FP, 1), prec=100 * VP / max(VP + FP, 1))


def conjunto(archivos):
    d = {k: leer(DIR / f, c) for k, (f, c) in archivos.items()}
    ids = sorted(set.intersection(*[set(v) for v in d.values()]))
    y = np.array([d["svm"][i][2] for i in ids]); sid = np.array([d["svm"][i][1] for i in ids])
    S = {k: np.array([v[i][0] for i in ids]) for k, v in d.items()}
    return ids, y, sid, S


ids_cv, ycv, sidcv, Scv = conjunto({
    "svm": (f"svm_cv_oof_{VARIANTE_SVM}.csv", "salida_svm"),
    "red": ("red_cv_oof_ambas.csv", "salida_red"),
    "gb": ("gb_cv_oof.csv", "salida_gb")})
stats = {k: (s.mean(), s.std()) for k, s in Scv.items()}
z = lambda S: np.mean([(S[k] - stats[k][0]) / stats[k][1] for k in S], axis=0)
ens_cv = z(Scv)

ids_t, yt, sidt, St = conjunto({
    "svm": (f"svm_prueba_nueva_predicciones_{VARIANTE_SVM}.csv", "salida_svm"),
    "red": ("red_prueba_nueva_ambas.csv", "salida_red"),
    "gb": ("gb_prueba_nueva.csv", "salida_gb")})
ens_t = z(St)

sco = {}
with open(DIR / "score_FA_prueba_nueva.csv", newline="", encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        sco[int(float(r["study_id"]))] = float(r["score_FA"])
score_t = np.array([sco.get(i, np.nan) for i in ids_t])

wcv, wt = pesos_paciente(sidcv), pesos_paciente(sidt)
umb = {o: umbral_sens(ens_cv, ycv, o) for o in SENS_TABLA}
t_inf = umb[SENS_INFORMADA]
m_cv = metricas(ens_cv, ycv, t_inf)
m_t = metricas(ens_t, yt, t_inf)
okS = ~np.isnan(score_t)
m_sc = metricas(score_t[okS], yt[okS], CORTE_SCORE)
auc_cv = roc_auc_score(ycv, ens_cv, sample_weight=wcv)
auc_t = roc_auc_score(yt, ens_t, sample_weight=wt)
print(f"Validacion cruzada: {len(ycv)} ECG | AUC {auc_cv:.3f} | umbral {PCT} %: sens {m_cv['sens']:.1f} prec {m_cv['prec']:.1f}")
print(f"Prueba nueva: {len(yt)} ECG | AUC {auc_t:.3f} | umbral {PCT} %: sens {m_t['sens']:.1f} prec {m_t['prec']:.1f}")
print("Figuras en", SAL)

NOMBRE = {"svm": "SVM", "red": "Red neuronal", "gb": "Gradient boosting"}


def punto_roc(ax, m, texto, dx=0.06, dy=-0.13):
    x, yv = 1 - m["espec"] / 100, m["sens"] / 100
    ax.plot(x, yv, "o", color=AZUL, ms=6, zorder=5)
    ax.annotate(texto, (x, yv), (x + dx, yv + dy), fontsize=8, color=GRIS_O,
                arrowprops=dict(arrowstyle="-", color=GRIS, lw=0.6))


def ejes_roc(ax):
    ax.plot([0, 1], [0, 1], ls=":", color=GRIS_C, lw=0.8)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1.01); ax.set_aspect("equal")
    ax.set_xlabel("Tasa de falsos positivos"); ax.set_ylabel("Sensibilidad")
    ax.xaxis.set_major_formatter(fmt_dec(1)); ax.yaxis.set_major_formatter(fmt_dec(1))


# ---------------------------------------------------------------- 01 variantes
fig, ax = plt.subplots(figsize=(ANCHO, 3.4))
V = [v for v in VARIANTES if v[1] is not None]
yy = np.arange(len(V))[::-1]
col = {"ref": GRIS_C, "svm": GRIS, "otro": GRIS, "final": AZUL}
for yi, (nom, a, tipo) in zip(yy, V):
    ax.barh(yi, a - 0.5, left=0.5, color=col[tipo], height=0.62)
    ax.text(a + 0.003, yi, coma(a, 3), va="center", fontsize=8,
            color=AZUL if tipo == "final" else GRIS_O, fontweight="bold" if tipo == "final" else None)
ax.axvline(V[0][1], color=GRIS_C, ls="--", lw=0.8)
ax.set_yticks(yy); ax.set_yticklabels([v[0] for v in V])
ax.set_xlim(0.5, 0.80); ax.set_xticks([0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8])
ax.set_xlabel("AUC en la validación cruzada (0,5 = azar)")
ax.xaxis.set_major_formatter(fmt_dec(2))
ax.set_title(f"El ensamble llevó el AUC de {coma(V[0][1], 3)} (score) a {coma(V[-1][1], 3)}")
guardar(fig, "fig_cl_01_variantes.png")

# ---------------------------------------------------------------- 02 ROC validacion
fig, ax = plt.subplots(figsize=(ANCHO * 0.62, ANCHO * 0.62))
for k, sh in zip(("svm", "red", "gb"), (GRIS, GRIS_C, "#A6A6A6")):
    fpr, tpr, _ = roc_curve(ycv, Scv[k], sample_weight=wcv)
    ax.plot(fpr, tpr, color=sh, lw=1, label=f"{NOMBRE[k]} (AUC {coma(roc_auc_score(ycv, Scv[k], sample_weight=wcv), 3)})")
fpr, tpr, _ = roc_curve(ycv, ens_cv, sample_weight=wcv)
ax.plot(fpr, tpr, color=AZUL, lw=2, label=f"Ensamble (AUC {coma(auc_cv, 3)})")
punto_roc(ax, m_cv, f"Umbral de {PCT} %\nsens. {coma(m_cv['sens'])} %\nprec. {coma(m_cv['prec'])} %")
ejes_roc(ax); ax.legend(loc="lower right", fontsize=7.5)
ax.set_title(f"Validación cruzada ({len(ycv):,} ECG)".replace(",", " "))
guardar(fig, "fig_cl_02_roc_validacion.png")

# ---------------------------------------------------------------- 03 umbral en validacion
obj = np.arange(0.60, 0.905, 0.01)
M = [metricas(ens_cv, ycv, umbral_sens(ens_cv, ycv, o)) for o in obj]
fig, ax = plt.subplots(figsize=(ANCHO, 3.0))
ax.plot(100 * obj, [m["prec"] for m in M], color=AZUL, lw=2, label="Precisión")
ax.axhline(100 * ycv.mean(), color=GRIS_C, ls="--", lw=0.8)
ax.text(60.3, 100 * ycv.mean() + 1, f"Proporción de casos ({coma(100 * ycv.mean())} %)", fontsize=7.5, color=GRIS)
ax.axvline(PCT, color=GRIS_C, lw=0.8)
ax.plot(PCT, m_cv["prec"], "o", color=AZUL, ms=5)
ax.annotate(f"{coma(m_cv['prec'])} %", (PCT, m_cv["prec"]), (PCT + 1, m_cv["prec"] + 3), fontsize=8, color=AZUL)
ax.set_xlabel("Sensibilidad elegida para fijar el umbral (%)")
ax.set_ylim(55, 90); ax.set_ylabel("Precisión (%)")
ax.set_title("Validación cruzada: cada punto de sensibilidad cuesta unos 0,4 puntos de precisión")
guardar(fig, "fig_cl_03_umbral_validacion.png")

# ---------------------------------------------------------------- 04 ROC prueba
fig, ax = plt.subplots(figsize=(ANCHO * 0.62, ANCHO * 0.62))
for k, sh in zip(("svm", "red", "gb"), (GRIS, GRIS_C, "#A6A6A6")):
    fpr, tpr, _ = roc_curve(yt, St[k], sample_weight=wt)
    ax.plot(fpr, tpr, color=sh, lw=1, label=f"{NOMBRE[k]} (AUC {coma(roc_auc_score(yt, St[k], sample_weight=wt), 3)})")
fpr, tpr, _ = roc_curve(yt[okS], score_t[okS], sample_weight=wt[okS])
ax.plot(fpr, tpr, color=GRIS_O, lw=1, ls="--",
        label=f"Score de FA (AUC {coma(roc_auc_score(yt[okS], score_t[okS], sample_weight=wt[okS]), 3)})")
fpr, tpr, _ = roc_curve(yt, ens_t, sample_weight=wt)
ax.plot(fpr, tpr, color=AZUL, lw=2, label=f"Ensamble (AUC {coma(auc_t, 3)})")
punto_roc(ax, m_t, f"Umbral de {PCT} %\nsens. {coma(m_t['sens'])} %\nprec. {coma(m_t['prec'])} %")
xs, ys = 1 - m_sc["espec"] / 100, m_sc["sens"] / 100
ax.plot(xs, ys, "s", color=GRIS_O, ms=5, zorder=5)
ax.annotate(f"Score ≥ {CORTE_SCORE}\nsens. {coma(m_sc['sens'])} %\nprec. {coma(m_sc['prec'])} %", (xs, ys), (0.02, min(ys + 0.25, 0.85)), fontsize=8,
            color=GRIS_O, arrowprops=dict(arrowstyle="-", color=GRIS, lw=0.6))
ejes_roc(ax); ax.legend(loc="lower right", fontsize=7)
ax.set_title(f"Prueba nueva ({len(yt):,} ECG)".replace(",", " "))
guardar(fig, "fig_cl_04_roc_prueba.png")

# ---------------------------------------------------------------- 05 matriz de confusion
fig, ax = plt.subplots(figsize=(ANCHO * 0.55, ANCHO * 0.45))
C = np.array([[m_t["VP"], m_t["FN"]], [m_t["FP"], m_t["VN"]]])
fil = C.sum(1, keepdims=True)
tono = np.array([[1.0, 0.25], [0.25, 1.0]])
for i in range(2):
    for j in range(2):
        bien = i == j
        ax.add_patch(plt.Rectangle((j, 1 - i), 1, 1, color=AZUL if bien else GRIS_C,
                                   alpha=0.85 if bien else 0.6, ec="white", lw=2))
        nom = [["VP", "FN"], ["FP", "VN"]][i][j]
        ax.text(j + 0.5, 1.62 - i, f"{nom}  {C[i, j]}", ha="center", va="center", fontsize=11,
                color="white" if bien else GRIS_O, fontweight="bold")
        if i == 0:
            ax.text(j + 0.5, 1.35 - i, f"{coma(100 * C[i, j] / fil[i, 0])} %", ha="center",
                    va="center", fontsize=8, color="white" if bien else GRIS_O)
ax.set_xlim(0, 2); ax.set_ylim(0, 2); ax.set_aspect("equal")
ax.set_xticks([0.5, 1.5]); ax.set_xticklabels(["Riesgo alto", "Riesgo bajo"])
ax.set_yticks([1.5, 0.5]); ax.set_yticklabels([f"Tuvo FA\n({fil[0, 0]} ECG)", f"Sin evento\n({fil[1, 0]} ECG)"])
ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
ax.xaxis.tick_top()
ax.set_title(f"Prueba nueva, umbral de {PCT} %\nSensibilidad: {m_t['VP']} de {fil[0, 0]} ECG con FA ({coma(m_t['sens'])} %)\n"
             f"Precisión: {m_t['VP']} de {m_t['VP'] + m_t['FP']} marcados ({coma(m_t['prec'])} %)", pad=24)
guardar(fig, "fig_cl_05_confusion_prueba.png")

# ---------------------------------------------------------------- 06 validacion vs prueba
obj = np.arange(0.55, 0.905, 0.01)
fig, ax = plt.subplots(figsize=(ANCHO, 3.4))
for s, y, color, lw, nom in ((ens_cv, ycv, GRIS, 1.2, "Validación cruzada"), (ens_t, yt, AZUL, 2, "Prueba nueva")):
    MM = [metricas(s, y, umbral_sens(ens_cv, ycv, o)) for o in obj]      # umbrales siempre de la validacion
    ax.plot([m["sens"] for m in MM], [m["prec"] for m in MM], color=color, lw=lw, label=nom)
    ax.text(MM[-1]["sens"] + 0.6, MM[-1]["prec"], nom, fontsize=8, color=color, va="center", fontweight="bold")
    ax.axhline(100 * y.mean(), color=color, ls=":", lw=0.8, alpha=0.8)
    for o in SENS_TABLA:
        m = metricas(s, y, umb[o])
        ax.plot(m["sens"], m["prec"], "o", color=color, ms=6 if o == SENS_INFORMADA else 3.5,
                mfc=color if o == SENS_INFORMADA else "white")
ax.annotate("", (m_t["sens"], m_t["prec"]), (m_cv["sens"], m_cv["prec"]),
            arrowprops=dict(arrowstyle="->", color=GRIS_O, lw=0.8))
ax.text(m_cv["sens"] + 0.5, m_cv["prec"] + 1.2, f"{PCT} %: {coma(m_cv['sens'])} / {coma(m_cv['prec'])} %", fontsize=8, color=GRIS_O)
ax.text(m_t["sens"] + 0.5, m_t["prec"] + 1.2, f"{PCT} %: {coma(m_t['sens'])} / {coma(m_t['prec'])} %", fontsize=8, color=AZUL)
ax.text(97.5, 100 * ycv.mean() + 0.7, "proporción de casos", fontsize=7, color=GRIS, ha="right")
ax.text(97.5, 100 * yt.mean() + 0.7, "proporción de casos", fontsize=7, color=AZUL, ha="right")
ax.set_xlim(50, 98); ax.set_ylim(45, 85)
ax.set_xlabel("Sensibilidad (%)"); ax.set_ylabel("Precisión (%)")
ax.set_title("De la validación a la prueba, con los mismos umbrales (puntos: "
             + ", ".join(str(round(100 * o)) for o in SENS_TABLA[:-1]) + f" y {round(100 * SENS_TABLA[-1])} %)")
guardar(fig, "fig_cl_06_validacion_vs_prueba.png")

# ---------------------------------------------------------------- 07 clasificador vs score
fig, axs = plt.subplots(1, 2, figsize=(ANCHO, 2.9), sharey=True)
datos = [("Validación cruzada", (SCORE_CV["sens"], SCORE_CV["prec"]), (m_cv["sens"], m_cv["prec"])),
         ("Prueba nueva", (m_sc["sens"], m_sc["prec"]), (m_t["sens"], m_t["prec"]))]
x = np.array([0, 1]); b = 0.36
for ax, (tit, sc_, cl_) in zip(axs, datos):
    r1 = ax.bar(x - b / 2, sc_, b, color=GRIS_C, label="Score de FA")
    r2 = ax.bar(x + b / 2, cl_, b, color=AZUL, label=f"Clasificador (umbral {PCT} %)")
    for rr, v in zip(list(r1) + list(r2), list(sc_) + list(cl_)):
        ax.text(rr.get_x() + rr.get_width() / 2, v + 1.5, coma(v), ha="center", fontsize=8, color=GRIS_O)
    ax.set_xticks(x); ax.set_xticklabels(["Sensibilidad", "Precisión"]); ax.set_title(tit)
    ax.set_ylim(0, 95)
axs[0].set_ylabel("%"); axs[1].legend(loc="upper left", fontsize=7.5)
fig.suptitle("El clasificador detecta muchos más casos que el score, con algo menos de precisión",
             x=0.01, ha="left", fontsize=10, fontweight="bold")
fig.tight_layout()
guardar(fig, "fig_cl_07_clasificador_vs_score.png")

# ---------------------------------------------------------------- 08 distribucion de la salida
fig, ax = plt.subplots(figsize=(ANCHO, 2.9))
bins = np.linspace(np.percentile(ens_t, 0.5), np.percentile(ens_t, 99.5), 45)
ax.hist(ens_t[yt == 0], bins, color=GRIS_C, alpha=0.9, label=f"Sin evento ({(yt == 0).sum()} ECG)")
ax.hist(ens_t[yt == 1], bins, color=AZUL, alpha=0.55, label=f"Tuvo FA ({(yt == 1).sum()} ECG)")
ax.axvline(t_inf, color=GRIS_O, lw=1)
ax.text(t_inf, ax.get_ylim()[1] * 0.95, f"  umbral de {PCT} %", fontsize=8, color=GRIS_O, va="top")
ax.set_xlabel("Salida del ensamble (promedio de las salidas estandarizadas)"); ax.set_ylabel("ECG")
ax.xaxis.set_major_formatter(fmt_dec(1)); ax.legend(loc="upper left", fontsize=8)
ax.set_title("Prueba nueva: las salidas de los dos grupos se superponen en gran parte")
guardar(fig, "fig_cl_08_distribucion_prueba.png")

print("Listo.")