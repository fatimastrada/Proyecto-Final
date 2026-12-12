# -*- coding: utf-8 -*-
"""
boosting_FA.py - Gradient boosting (arboles) para el riesgo de FA, con las MISMAS
variables, ECG y 5 rondas por paciente que la SVM y la red (datos exportados por
exportar_datos_red.m). Capta combinaciones entre variables que la SVM lineal no ve
y se equivoca distinto que la red, asi que suma al combinarlos.

Uso (en la carpeta de red_FA.py):
    python boosting_FA.py              validacion cruzada -> gb_cv_oof.csv
    python boosting_FA.py final        entrena con todo el desarrollo y predice la
                                       prueba nueva -> gb_prueba_nueva.csv
"""
import sys, time
import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
import red_FA as R


def pca_fit(W, k=20):
    """PCA de la forma del latido, ajustada solo con los datos de entrenamiento."""
    X = W.reshape(len(W), -1).astype(float)
    med = np.nanmedian(X, axis=0); med[np.isnan(med)] = 0
    X = np.where(np.isnan(X), med, X)
    mu, sd = X.mean(0), X.std(0); sd[sd == 0] = 1
    Z = (X - mu) / sd
    _, _, Vt = np.linalg.svd(Z, full_matrices=False)
    return dict(med=med, mu=mu, sd=sd, V=Vt[:k].T)


def pca_apply(W, P):
    X = W.reshape(len(W), -1).astype(float)
    X = np.where(np.isnan(X), P["med"], X)
    return ((X - P["mu"]) / P["sd"]) @ P["V"]


def modelo(semilla):
    return HistGradientBoostingClassifier(
        learning_rate=0.05, max_iter=600, max_leaf_nodes=15, min_samples_leaf=60,
        l2_regularization=1.0, early_stopping=True, validation_fraction=0.15,
        n_iter_no_change=30, random_state=semilla)


def main():
    D = R.cargar(R.DIR / "datos_red_desarrollo.mat")
    X, W, y, sid, fold = D["X"], D["W"], D["y"], D["sid"], D["fold"]
    w = R.pesos_paciente(sid)
    print(f"Desarrollo: {len(y)} ECG, {len(np.unique(sid))} pacientes | {X.shape[1]} variables + 20 componentes de la forma")
    oof = np.full(len(y), np.nan)
    t0 = time.time()
    for f in range(1, 6):
        tr, te = fold != f, fold == f
        P = pca_fit(W[tr])
        Xtr = np.column_stack([X[tr], pca_apply(W[tr], P)])   # los arboles aceptan NaN
        Xte = np.column_stack([X[te], pca_apply(W[te], P)])
        c = R.pesos_clase(y[tr], w[tr])
        preds = []
        for k in range(3):                                      # 3 semillas promediadas
            m = modelo(100 * f + k).fit(Xtr, y[tr], sample_weight=c)
            preds.append(m.decision_function(Xte))
        oof[te] = np.mean(preds, axis=0)
        print(f"  ronda {f}: AUC {R.auc_w(oof[te], y[te], w[te]):.3f} | iteraciones {m.n_iter_} | {time.time()-t0:.0f} s")
    print(f"\nAUC fuera de grupo (por ECG, ponderado por paciente): {R.auc_w(oof, y, w):.3f}   [SVM latido: 0.742 | red: 0.749]")
    print("\nMETRICAS SEGUN EL UMBRAL (contando ECG):")
    R.tabla_umbral(oof, y)
    np.savetxt(R.DIR / "gb_cv_oof.csv", np.column_stack([D["study"], sid, y, oof]), delimiter=",",
               header="study_id,subject_id,FA,salida_gb", comments="", fmt=["%d", "%d", "%d", "%.6f"])
    print("\nGuardado: gb_cv_oof.csv")


def final():
    D = R.cargar(R.DIR / "datos_red_desarrollo.mat")
    T = R.cargar(R.DIR / "datos_red_prueba_nueva.mat")
    w = R.pesos_paciente(D["sid"])
    P = pca_fit(D["W"])
    Xd = np.column_stack([D["X"], pca_apply(D["W"], P)])
    Xt = np.column_stack([T["X"], pca_apply(T["W"], P)])
    c = R.pesos_clase(D["y"], w)
    s = np.mean([modelo(7000 + k).fit(Xd, D["y"], sample_weight=c).decision_function(Xt) for k in range(3)], axis=0)
    print(f"Boosting final: entrenado con {len(D['y'])} ECG; prueba nueva {len(T['y'])} ECG | "
          f"AUC en la prueba {R.auc_w(s, T['y'], R.pesos_paciente(T['sid'])):.3f}")
    np.savetxt(R.DIR / "gb_prueba_nueva.csv", np.column_stack([T["study"], T["sid"], T["y"], s]), delimiter=",",
               header="study_id,subject_id,FA,salida_gb", comments="", fmt=["%d", "%d", "%d", "%.6f"])
    print("Guardado: gb_prueba_nueva.csv")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "final":
        final()
    else:
        main()