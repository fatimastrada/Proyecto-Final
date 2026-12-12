# -*- coding: utf-8 -*-
"""
evaluar_final.py - EVALUACION FINAL (una sola vez) del clasificador de riesgo de FA
en la PRUEBA NUEVA.

Modelo final (fijado en la validacion cruzada): promedio de las salidas
estandarizadas de tres modelos
  - SVM 'latido_inf_demog'   (clasificador_svm_FA.m)
  - red neuronal             (red_FA.py)
  - gradient boosting        (boosting_FA.py)
La estandarizacion (media y DE de cada modelo) y el UMBRAL (80 % de sensibilidad,
contando ECG) se toman de las predicciones fuera de grupo de la validacion cruzada.
Nada se ajusta con la prueba.

Antes de correrlo tienen que existir, en Score_onda_P:
  validacion cruzada: svm_cv_oof_latido_inf_demog.csv, red_cv_oof_ambas.csv, gb_cv_oof.csv
  prueba nueva:       svm_prueba_nueva_predicciones_latido_inf_demog.csv  (evaluar_svm_prueba_nueva.m)
                      red_prueba_nueva_ambas.csv                          (red_FA.py --modo final --sens 0.80)
                      gb_prueba_nueva.csv                                 (boosting_FA.py final)
  opcional:           score_FA_prueba_nueva.csv (comparacion con el score)
Uso: python evaluar_final.py
"""
import csv
import numpy as np
import red_FA as R

VARIANTE_SVM = "latido_inf_demog"
SENS_UMBRAL = 0.80          # umbral principal (fijado de antemano)
OTROS = (0.70, 0.75, 0.76, 0.77, 0.78)  # se informan como secundarios (0.78 agregado despues de ver la prueba)
CORTE_SCORE = 7


def leer(path, col):
    with open(path, newline="", encoding="utf-8") as fh:
        out = {}
        for r in csv.DictReader(fh):
            out[int(float(r["study_id"]))] = (float(r[col]), int(float(r["subject_id"])), int(float(r["FA"])))
        return out


def wilson(k, n):
    if n == 0:
        return (np.nan, np.nan)
    z, p = 1.96, k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    m = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (100 * max(0, c - m), 100 * min(1, c + m))


def informe(s, y, t, titulo):
    m = R.metricas(s, y, t)
    ise = wilson(m["VP"], m["VP"] + m["FN"]); ies = wilson(m["VN"], m["VN"] + m["FP"]); ipr = wilson(m["VP"], m["VP"] + m["FP"])
    print(f"\n{titulo} (umbral {t:.3f})")
    print(f"  VP {m['VP']} | FP {m['FP']} | FN {m['FN']} | VN {m['VN']}")
    print(f"  sensibilidad {m['sens']:.1f} % ({ise[0]:.1f}-{ise[1]:.1f}) | especificidad {m['espec']:.1f} % ({ies[0]:.1f}-{ies[1]:.1f}) | "
          f"precision {m['prec']:.1f} % ({ipr[0]:.1f}-{ipr[1]:.1f}) | LR+ {m['LR']:.2f}")
    print(f"  -> de cada 100 ECG marcados ALTO, {m['prec']:.0f} tienen FA; de cada 100 ECG con FA, se detectan {m['sens']:.0f}")
    return m


# ---------------- validacion cruzada: estandarizacion y umbral ----------------
cv = {"svm": leer(R.DIR / f"svm_cv_oof_{VARIANTE_SVM}.csv", "salida_svm"),
      "red": leer(R.DIR / "red_cv_oof_ambas.csv", "salida_red"),
      "gb":  leer(R.DIR / "gb_cv_oof.csv", "salida_gb")}
ids = sorted(set.intersection(*[set(v) for v in cv.values()]))
ycv = np.array([cv["svm"][i][2] for i in ids]); sidcv = np.array([cv["svm"][i][1] for i in ids])
S = {k: np.array([v[i][0] for i in ids]) for k, v in cv.items()}
stats = {k: (s.mean(), s.std()) for k, s in S.items()}
comb_cv = np.mean([(S[k] - stats[k][0]) / stats[k][1] for k in S], axis=0)
umbrales = {o: R.umbral_sens(comb_cv, ycv, o) for o in (SENS_UMBRAL,) + OTROS}
auc_cv = R.auc_w(comb_cv, ycv, R.pesos_paciente(sidcv))
m80 = R.metricas(comb_cv, ycv, umbrales[SENS_UMBRAL])
print(f"VALIDACION CRUZADA ({len(ids)} ECG): AUC {auc_cv:.3f} | con {100*SENS_UMBRAL:.0f} % de sensibilidad: "
      f"especificidad {m80['espec']:.1f} %, precision {m80['prec']:.1f} %")
print("Umbrales fijados: " + " | ".join(f"{100*o:.0f} % sens -> {t:.3f}" for o, t in umbrales.items()))
for o, t in umbrales.items():
    mv = R.metricas(comb_cv, ycv, t)
    print(f"  Validacion, umbral {100*o:.0f} %: sensibilidad {mv['sens']:.1f} %, especificidad {mv['espec']:.1f} %, precision {mv['prec']:.1f} %")

# ---------------- prueba nueva ----------------
pt = {"svm": leer(R.DIR / f"svm_prueba_nueva_predicciones_{VARIANTE_SVM}.csv", "salida_svm"),
      "red": leer(R.DIR / "red_prueba_nueva_ambas.csv", "salida_red"),
      "gb":  leer(R.DIR / "gb_prueba_nueva.csv", "salida_gb")}
idt = sorted(set.intersection(*[set(v) for v in pt.values()]))
print(f"\nPRUEBA NUEVA: ECG con salida de los tres modelos: {len(idt)} "
      f"(SVM {len(pt['svm'])}, red {len(pt['red'])}, boosting {len(pt['gb'])})")
y = np.array([pt["svm"][i][2] for i in idt]); sid = np.array([pt["svm"][i][1] for i in idt])
St = {k: np.array([v[i][0] for i in idt]) for k, v in pt.items()}
s = np.mean([(St[k] - stats[k][0]) / stats[k][1] for k in St], axis=0)
w = R.pesos_paciente(sid)
print(f"{len(idt)} ECG de {len(np.unique(sid))} pacientes | {y.mean()*100:.1f} % de los ECG con FA")
for k in St:
    print(f"  AUC {k:<4s} {R.auc_w(St[k], y, w):.3f}")
auc = R.auc_w(s, y, w); ic = R.boot_auc(s, y, sid)
print(f"  AUC COMBINADO {auc:.3f} (IC 95 % {ic[0]:.3f}-{ic[1]:.3f}) | en validacion cruzada {auc_cv:.3f}")

mp = informe(s, y, umbrales[SENS_UMBRAL], f"RESULTADO PRINCIPAL: umbral de {100*SENS_UMBRAL:.0f} % de sensibilidad")
for o in OTROS:
    informe(s, y, umbrales[o], f"Secundario: umbral de {100*o:.0f} % de sensibilidad")

# FA sola vs FA,ACV
try:
    P = R.cargar(R.DIR / "datos_red_prueba_nueva.mat")
    faacv = dict(zip(P["study"].tolist(), P["faacv"].tolist()))
    g = np.array([faacv.get(i, -1) for i in idt])
    t = umbrales[SENS_UMBRAL]
    for val, nom in ((0, "FA sola"), (1, "FA,ACV")):
        e = (y == 1) & (g == val)
        if e.any():
            print(f"  sensibilidad en {nom}: {100*np.mean(s[e] >= t):.1f} % ({e.sum()} ECG)")
except Exception as ex:
    print(f"  (no se pudo separar FA / FA,ACV: {ex})")

# comparacion con el score (mismos ECG)
sc = R.DIR / "score_FA_prueba_nueva.csv"
if sc.exists():
    sco = {}
    with open(sc, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            sco[int(float(r["study_id"]))] = float(r["score_FA"])
    x = np.array([sco.get(i, np.nan) for i in idt]); ok = ~np.isnan(x)
    ic1, ic2, icd = R.boot_auc(s[ok], y[ok], sid[ok], s2=x[ok])
    wo = R.pesos_paciente(sid[ok])
    a1, a2 = R.auc_w(s[ok], y[ok], wo), R.auc_w(x[ok], y[ok], wo)
    print(f"\nCOMPARACION CON EL SCORE (mismos {ok.sum()} ECG)")
    print(f"  clasificador AUC {a1:.3f} ({ic1[0]:.3f}-{ic1[1]:.3f}) | score AUC {a2:.3f} ({ic2[0]:.3f}-{ic2[1]:.3f})")
    sig = "significativa" if (icd[0] > 0 or icd[1] < 0) else "el IC incluye el 0"
    print(f"  diferencia {a1-a2:+.3f} (IC 95 % {icd[0]:+.3f} a {icd[1]:+.3f}) -> {sig}")
    informe(x[ok], y[ok], CORTE_SCORE, f"Score >= {CORTE_SCORE} puntos")

np.savetxt(R.DIR / "evaluacion_final_prueba_nueva.csv",
           np.column_stack([idt, sid, y, s, (s >= umbrales[SENS_UMBRAL]).astype(int)]), delimiter=",",
           header="study_id,subject_id,FA,salida_combinada,alto", comments="", fmt=["%d", "%d", "%d", "%.6f", "%d"])
print("\nGuardado: evaluacion_final_prueba_nueva.csv")