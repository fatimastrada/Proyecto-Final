# -*- coding: utf-8 -*-
"""
umbrales_uso.py - Puntos de operacion del clasificador de riesgo de FA para sus dos usos.

  Cribado (screening):  umbral de ALTA SENSIBILIDAD (80 %)
  Punto intermedio:     umbral de 76 % de sensibilidad (el informado en la tesis)
  Diagnostico:          umbral de ALTA PRECISION (60 % de sensibilidad)

Todos los umbrales se calculan SOLO con las predicciones fuera de grupo de la
validacion cruzada (igual que en evaluar_final.py) y se aplican sin cambios a la
prueba nueva. No reentrena nada: usa los CSV que ya existen en Score_onda_P.

Necesita, en la carpeta Score_onda_P (la misma que usa evaluar_final.py):
  svm_cv_oof_latido_inf_demog.csv, red_cv_oof_ambas.csv, gb_cv_oof.csv
  svm_prueba_nueva_predicciones_latido_inf_demog.csv, red_prueba_nueva_ambas.csv, gb_prueba_nueva.csv
Uso (en la carpeta codig_tesis):  python umbrales_uso.py
"""
import csv
import numpy as np
import red_FA as R

VARIANTE_SVM = "latido_inf_demog"
SENS = [0.60, 0.65, 0.70, 0.76, 0.80]   # 0.60 = diagnostico, 0.76 = intermedio, 0.80 = cribado
PREV = [0.05, 0.10, 0.20]               # prevalencias para la precision esperada en poblacion


def leer(path, col):
    out = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            out[int(float(r["study_id"]))] = (float(r[col]), int(float(r["subject_id"])), int(float(r["FA"])))
    return out


def wilson(k, n):
    z, p = 1.96, k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    m = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * max(0, c - m), 100 * min(1, c + m)


def fila(nombre, s, y, t):
    m = R.metricas(s, y, t)
    vp, fp, fn, vn = m["VP"], m["FP"], m["FN"], m["VN"]
    se, es, pr = m["sens"], m["espec"], m["prec"]
    ipr = wilson(vp, vp + fp)
    lr = (se / 100) / (1 - es / 100) if es < 100 else float("inf")
    marcados = 100 * (vp + fp) / len(y)
    pp = []
    for p in PREV:
        pp.append(100 * (se / 100 * p) / (se / 100 * p + (1 - es / 100) * (1 - p)))
    print(f"  {nombre:<6s} umbral {t:+.3f} | VP {vp:5d} FP {fp:5d} FN {fn:5d} VN {vn:5d} | "
          f"sens {se:5.1f} | espec {es:5.1f} | prec {pr:5.1f} ({ipr[0]:.1f}-{ipr[1]:.1f}) | LR+ {lr:4.2f} | "
          f"marcados {marcados:4.1f} % | prec. esperada con prevalencia "
          + " / ".join(f"{100*p:.0f} %: {v:4.1f}" for p, v in zip(PREV, pp)))


# ---------- validacion cruzada: estandarizacion del ensamble y umbrales ----------
cv = {"svm": leer(R.DIR / f"svm_cv_oof_{VARIANTE_SVM}.csv", "salida_svm"),
      "red": leer(R.DIR / "red_cv_oof_ambas.csv", "salida_red"),
      "gb":  leer(R.DIR / "gb_cv_oof.csv", "salida_gb")}
ids = sorted(set.intersection(*[set(v) for v in cv.values()]))
ycv = np.array([cv["svm"][i][2] for i in ids])
S = {k: np.array([v[i][0] for i in ids]) for k, v in cv.items()}
stats = {k: (s.mean(), s.std()) for k, s in S.items()}
scv = np.mean([(S[k] - stats[k][0]) / stats[k][1] for k in S], axis=0)
umb = {o: R.umbral_sens(scv, ycv, o) for o in SENS}

# ---------- prueba nueva ----------
pt = {"svm": leer(R.DIR / f"svm_prueba_nueva_predicciones_{VARIANTE_SVM}.csv", "salida_svm"),
      "red": leer(R.DIR / "red_prueba_nueva_ambas.csv", "salida_red"),
      "gb":  leer(R.DIR / "gb_prueba_nueva.csv", "salida_gb")}
idt = sorted(set.intersection(*[set(v) for v in pt.values()]))
y = np.array([pt["svm"][i][2] for i in idt])
St = {k: np.array([v[i][0] for i in idt]) for k, v in pt.items()}
s = np.mean([(St[k] - stats[k][0]) / stats[k][1] for k in St], axis=0)

for titulo, ss, yy in (("VALIDACION CRUZADA", scv, ycv), ("PRUEBA NUEVA", s, y)):
    print(f"\n{titulo}: {len(yy)} ECG, {100*yy.mean():.1f} % con FA")
    for o in SENS:
        fila(f"{100*o:.0f} %", ss, yy, umb[o])

print("\nUso:  80 % = cribado | 76 % = punto intermedio (tesis) | 60 % = diagnostico (alta precision)")
print("Todos los umbrales se fijaron con la validacion cruzada; la prueba no modifico ningun valor.")