# -*- coding: utf-8 -*-
"""
combinar_svm_red.py - Combina las predicciones fuera de grupo de la validacion
cruzada de varios modelos (promedio de sus salidas estandarizadas). La regla de
combinacion es fija (promedio simple), no se ajusta con los datos.

Uso (en la carpeta de red_FA.py):
  python combinar_svm_red.py                      -> SVM latido + red
  python combinar_svm_red.py latido_inf           -> SVM latido_inf + red
  python combinar_svm_red.py latido_inf gb        -> SVM latido_inf + red + boosting (gb_cv_oof.csv)
"""
import csv, sys
import numpy as np
import red_FA as R


def leer(path, col):
    with open(path, newline="", encoding="utf-8") as fh:
        return {int(float(r["study_id"])): (float(r[col]), int(float(r["subject_id"])), int(float(r["FA"])))
                for r in csv.DictReader(fh)}


variante = sys.argv[1] if len(sys.argv) > 1 else "latido"
modelos = {f"SVM {variante}": leer(R.DIR / f"svm_cv_oof_{variante}.csv", "salida_svm"),
           "red": leer(R.DIR / "red_cv_oof_ambas.csv", "salida_red")}
if "gb" in sys.argv[2:]:
    modelos["boosting"] = leer(R.DIR / "gb_cv_oof.csv", "salida_gb")

ids = sorted(set.intersection(*[set(m) for m in modelos.values()]))
ref = next(iter(modelos.values()))
sid = np.array([ref[i][1] for i in ids]); y = np.array([ref[i][2] for i in ids])
w = R.pesos_paciente(sid)
S = {n: np.array([m[i][0] for i in ids]) for n, m in modelos.items()}
z = lambda s: (s - s.mean()) / s.std()
comb = np.mean([z(s) for s in S.values()], axis=0)

print(f"ECG en todos: {len(ids)}")
for n, s in S.items():
    print(f"  AUC {n:<22s} {R.auc_w(s, y, w):.3f}")
print(f"  AUC COMBINADO            {R.auc_w(comb, y, w):.3f}")
nombres = list(S)
for a in range(len(nombres)):
    for b in range(a + 1, len(nombres)):
        print(f"  correlacion {nombres[a]} - {nombres[b]}: {np.corrcoef(S[nombres[a]], S[nombres[b]])[0,1]:.2f}")
print("\nCOMBINADO - METRICAS SEGUN EL UMBRAL (contando ECG):")
R.tabla_umbral(comb, y)
for o in (0.70, 0.75, 0.80):
    m = R.metricas(comb, y, R.umbral_sens(comb, y, o))
    print(f"\nCon {100*o:.0f} % de sensibilidad: espec {m['espec']:.1f} % | prec {m['prec']:.1f} % | LR+ {m['LR']:.2f}")