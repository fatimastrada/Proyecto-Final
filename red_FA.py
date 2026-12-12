# -*- coding: utf-8 -*-
"""
red_FA.py - Red neuronal para el riesgo de FA (Proyecto Final).

Entradas (exportadas por exportar_datos_red.m):
  - latido mediano de 12 derivaciones (12 x 90, R-400 a R+500 ms)  -> rama convolucional (CNN 1D)
  - variables numericas (onda P, ECG, cocientes, resumen de la forma) -> rama densa
Las dos ramas se unen y dan la probabilidad de FA.

MODOS
  python red_FA.py --modo cv
      Validacion cruzada con las MISMAS 5 rondas por paciente que la SVM.
      Informa el AUC (ponderado por paciente, igual que la SVM) y la tabla de
      sensibilidad / precision por umbral (contando ECG). Guarda los umbrales de
      70 % y 80 % de sensibilidad para usarlos despues sin tocarlos.
  python red_FA.py --modo final --sens 0.80
      Entrena con todo el desarrollo y evalua UNA vez en la prueba nueva, con el
      umbral fijado en la validacion cruzada. Si existe score_FA_prueba_nueva.csv,
      compara con el score en los mismos ECG (bootstrap por paciente).

Opciones utiles: --entradas ambas|forma|tabular   --semillas 3   --sufijo _h365
"""
import argparse, copy, json, time
from pathlib import Path

import numpy as np
import scipy.io as sio
import torch
import torch.nn as nn
from sklearn.metrics import roc_auc_score

DIR = Path(r"C:\Users\Fatim\Desktop\Facultad\Tesis\Score_onda_P")


# ----------------------------------------------------------------------------
# datos
# ----------------------------------------------------------------------------
def cargar(path):
    m = sio.loadmat(str(path), squeeze_me=True)
    d = {
        "X": np.asarray(m["X"], dtype=float),
        "W": np.asarray(m["W"], dtype=np.float32),
        "y": np.asarray(m["y"]).astype(int).ravel(),
        "sid": np.asarray(m["subject_id"]).astype(np.int64).ravel(),
        "study": np.asarray(m["study_id"]).astype(np.int64).ravel(),
        "fold": np.asarray(m["fold"]).astype(int).ravel(),
        "faacv": np.asarray(m["es_FA_ACV"]).astype(int).ravel(),
        "nombres": [str(n) for n in np.atleast_1d(m["nombres"])],
    }
    if d["W"].ndim != 3:
        raise ValueError("W deberia ser n x 12 x 90")
    return d


def pesos_paciente(sid):
    _, inv, cnt = np.unique(sid, return_inverse=True, return_counts=True)
    return 1.0 / cnt[inv]


def pesos_clase(y, w):
    c = w.astype(float).copy()
    c[y == 1] /= w[y == 1].sum()
    c[y == 0] /= w[y == 0].sum()
    return c / c.mean()


def auc_w(s, y, w):
    return roc_auc_score(y, s, sample_weight=w)


class Prep:
    """Preparacion ajustada SOLO con los datos de entrenamiento."""

    def fit(self, X, W):
        falt = np.isnan(X).mean(0)
        self.cols = np.where(falt <= 0.30)[0]
        Xc = X[:, self.cols]
        self.lo = np.nanpercentile(Xc, 1, axis=0)
        self.hi = np.nanpercentile(Xc, 99, axis=0)
        Xc = np.clip(Xc, self.lo, self.hi)
        self.med = np.nanmedian(Xc, axis=0)
        self.ind = np.where(np.isnan(Xc).mean(0) > 0.05)[0]
        Z = np.where(np.isnan(Xc), self.med, Xc)
        self.mu = Z.mean(0)
        self.sd = Z.std(0)
        self.sd[self.sd == 0] = 1
        self.wmu = np.nanmean(W, axis=(0, 2))[None, :, None]
        self.wsd = np.nanstd(W, axis=(0, 2))[None, :, None]
        self.wsd[self.wsd == 0] = 1
        return self

    def transform(self, X, W):
        Xc = np.clip(X[:, self.cols], self.lo, self.hi)
        falta = np.isnan(Xc)
        Z = (np.where(falta, self.med, Xc) - self.mu) / self.sd
        sinW = np.isnan(W).all(axis=(1, 2)).astype(float)[:, None]
        Z = np.concatenate([Z, falta[:, self.ind].astype(float), sinW], axis=1)
        Wn = np.nan_to_num((W - self.wmu) / self.wsd, nan=0.0)
        return Z.astype(np.float32), Wn.astype(np.float32)


# ----------------------------------------------------------------------------
# red
# ----------------------------------------------------------------------------
class Red(nn.Module):
    def __init__(self, p, entradas):
        super().__init__()
        self.cnn = None
        self.mlp = None
        d = 0
        if entradas in ("ambas", "forma"):
            self.cnn = nn.Sequential(
                nn.Conv1d(12, 32, 7, padding=3), nn.BatchNorm1d(32), nn.ReLU(), nn.MaxPool1d(2),
                nn.Conv1d(32, 64, 5, padding=2), nn.BatchNorm1d(64), nn.ReLU(), nn.MaxPool1d(2),
                nn.Conv1d(64, 64, 3, padding=1), nn.BatchNorm1d(64), nn.ReLU(),
                nn.AdaptiveAvgPool1d(1), nn.Flatten(), nn.Dropout(0.3))
            d += 64
        if entradas in ("ambas", "tabular"):
            self.mlp = nn.Sequential(nn.Linear(p, 64), nn.ReLU(), nn.Dropout(0.3))
            d += 64
        self.cab = nn.Sequential(nn.Linear(d, 32), nn.ReLU(), nn.Dropout(0.3), nn.Linear(32, 1))

    def forward(self, z, w):
        h = []
        if self.cnn is not None:
            h.append(self.cnn(w))
        if self.mlp is not None:
            h.append(self.mlp(z))
        return self.cab(torch.cat(h, 1)).squeeze(1)


def predecir(model, Z, W, lote=1024):
    model.eval()
    out = []
    with torch.no_grad():
        for i in range(0, len(Z), lote):
            out.append(model(torch.from_numpy(Z[i:i + lote]), torch.from_numpy(W[i:i + lote])).numpy())
    return np.concatenate(out)


def entrenar(Ztr, Wtr, ytr, ctr, args, semilla, val=None, epocas_fijas=None):
    """val = (Zva, Wva, yva, wva) para parada temprana; o epocas_fijas sin validacion."""
    torch.manual_seed(semilla)
    np.random.seed(semilla)
    model = Red(Ztr.shape[1], args.entradas)
    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=args.wd)
    Zt, Wt = torch.from_numpy(Ztr), torch.from_numpy(Wtr)
    yt, ct = torch.from_numpy(ytr.astype(np.float32)), torch.from_numpy(ctr.astype(np.float32))
    n = len(ytr)
    mejor, mejor_ep, estado, paciencia = -1.0, 0, None, 0
    n_ep = epocas_fijas if epocas_fijas is not None else args.epocas
    for ep in range(n_ep):
        model.train()
        perm = torch.randperm(n)
        for i in range(0, n, args.lote):
            b = perm[i:i + args.lote]
            if len(b) < 2:
                continue
            wb = Wt[b]
            if args.aumentar:  # leve variacion de amplitud y ruido: menos sobreajuste
                wb = wb * (1 + 0.1 * torch.randn(len(b), 1, 1)) + 0.05 * torch.randn_like(wb)
            loss = (nn.functional.binary_cross_entropy_with_logits(model(Zt[b], wb), yt[b], reduction="none") * ct[b]).mean()
            opt.zero_grad()
            loss.backward()
            opt.step()
        if val is not None:
            a = auc_w(predecir(model, val[0], val[1]), val[2], val[3])
            if a > mejor + 1e-4:
                mejor, mejor_ep, estado, paciencia = a, ep + 1, copy.deepcopy(model.state_dict()), 0
            else:
                paciencia += 1
                if paciencia >= args.paciencia:
                    break
    if val is not None:
        model.load_state_dict(estado)
    else:
        mejor_ep = n_ep
    return model, mejor_ep, mejor


def separar_validacion(sid, y, frac, semilla):
    """Separa una fraccion de PACIENTES (estratificada por clase) para la parada temprana."""
    rng = np.random.default_rng(semilla)
    pacs, inv = np.unique(sid, return_inverse=True)
    ypac = np.zeros(len(pacs), int)
    np.maximum.at(ypac, inv, y)
    val = np.zeros(len(pacs), bool)
    for c in (0, 1):
        idx = np.where(ypac == c)[0]
        rng.shuffle(idx)
        val[idx[:int(round(frac * len(idx)))]] = True
    return val[inv]


# ----------------------------------------------------------------------------
# metricas
# ----------------------------------------------------------------------------
def umbral_sens(s, y, objetivo):
    """Mayor umbral con sensibilidad >= objetivo, contando ECG (como se informa)."""
    sp = np.sort(s[y == 1])[::-1]
    k = int(np.ceil(objetivo * len(sp))) - 1
    return sp[max(k, 0)]


def metricas(s, y, t):
    VP = int(np.sum((s >= t) & (y == 1))); FP = int(np.sum((s >= t) & (y == 0)))
    FN = int(np.sum((s < t) & (y == 1))); VN = int(np.sum((s < t) & (y == 0)))
    se = VP / max(VP + FN, 1); es = VN / max(VN + FP, 1); pr = VP / max(VP + FP, 1)
    lr = se / max(1 - es, 1e-9)
    return dict(VP=VP, FP=FP, FN=FN, VN=VN, sens=100 * se, espec=100 * es, prec=100 * pr, LR=lr)


def tabla_umbral(s, y):
    print("   sens_obj   umbral   sensib   especif   precision    LR+")
    for o in np.arange(0.95, 0.24, -0.05):
        t = umbral_sens(s, y, o)
        m = metricas(s, y, t)
        print(f"   {100*o:6.0f} %  {t:8.3f}   {m['sens']:6.1f}   {m['espec']:7.1f}   {m['prec']:9.1f}   {m['LR']:5.2f}")


def boot_auc(s, y, sid, B=1000, s2=None, semilla=11):
    rng = np.random.default_rng(semilla)
    pacs, inv = np.unique(sid, return_inverse=True)
    grupos = [np.where(inv == k)[0] for k in range(len(pacs))]
    w = pesos_paciente(sid)
    a1, a2 = [], []
    for _ in range(B):
        ii = np.concatenate([grupos[k] for k in rng.integers(0, len(pacs), len(pacs))])
        if len(np.unique(y[ii])) < 2:
            continue
        a1.append(auc_w(s[ii], y[ii], w[ii]))
        if s2 is not None:
            a2.append(auc_w(s2[ii], y[ii], w[ii]))
    a1 = np.array(a1)
    if s2 is None:
        return np.percentile(a1, [2.5, 97.5])
    a2 = np.array(a2)
    return np.percentile(a1, [2.5, 97.5]), np.percentile(a2, [2.5, 97.5]), np.percentile(a1 - a2, [2.5, 97.5])


# ----------------------------------------------------------------------------
# modos
# ----------------------------------------------------------------------------
def modo_cv(args):
    D = cargar(DIR / f"datos_red_desarrollo{args.sufijo}.mat")
    X, W, y, sid, fold = D["X"], D["W"], D["y"], D["sid"], D["fold"]
    w = pesos_paciente(sid)
    print(f"Desarrollo: {len(y)} ECG, {len(np.unique(sid))} pacientes, {y.mean()*100:.1f} % con FA | "
          f"{X.shape[1]} variables | forma {W.shape[1]}x{W.shape[2]} | entradas: {args.entradas} | "
          f"semillas {args.semillas} | lr {args.lr} | paciencia {args.paciencia}")
    oof = np.full(len(y), np.nan)
    epocas = []
    t0 = time.time()
    for f in range(1, 6):
        tr, te = fold != f, fold == f
        esval = separar_validacion(sid[tr], y[tr], 0.15, 100 + f)
        itr = np.where(tr)[0][~esval]
        iva = np.where(tr)[0][esval]
        prep = Prep().fit(X[itr], W[itr])
        Ztr, Wtr = prep.transform(X[itr], W[itr])
        Zva, Wva = prep.transform(X[iva], W[iva])
        Zte, Wte = prep.transform(X[te], W[te])
        ctr = pesos_clase(y[itr], w[itr])
        preds = []
        for k in range(args.semillas):
            model, ep, a = entrenar(Ztr, Wtr, y[itr], ctr, args, 1000 * f + k,
                                    val=(Zva, Wva, y[iva], w[iva]))
            epocas.append(ep)
            preds.append(predecir(model, Zte, Wte))
        oof[te] = np.mean(preds, axis=0)
        print(f"  ronda {f}: AUC {auc_w(oof[te], y[te], w[te]):.3f} | epocas {epocas[-args.semillas:]} "
              f"| {time.time()-t0:.0f} s")

    auc = auc_w(oof, y, w)
    print(f"\nAUC fuera de grupo (por ECG, ponderado por paciente): {auc:.3f}   [SVM latido: 0.742]")
    print("\nMETRICAS SEGUN EL UMBRAL (contando ECG):")
    tabla_umbral(oof, y)
    umbrales = {}
    for o in (0.70, 0.80):
        t = umbral_sens(oof, y, o)
        m = metricas(oof, y, t)
        umbrales[f"{o:.2f}"] = float(t)
        print(f"\nCon {100*o:.0f} % de sensibilidad: umbral {t:.3f} | sens {m['sens']:.1f} % | "
              f"espec {m['espec']:.1f} % | prec {m['prec']:.1f} % | LR+ {m['LR']:.2f}")
    cfg = dict(vars(args), auc_cv=float(auc), umbrales=umbrales, epocas_mediana=int(np.median(epocas)))
    (DIR / f"red_cv_{args.entradas}{args.sufijo}{args.nombre}.json").write_text(json.dumps(cfg, indent=2))
    np.savetxt(DIR / f"red_cv_oof_{args.entradas}{args.sufijo}{args.nombre}.csv",
               np.column_stack([D["study"], sid, y, oof]), delimiter=",",
               header="study_id,subject_id,FA,salida_red", comments="", fmt=["%d", "%d", "%d", "%.6f"])
    print(f"\nGuardado: red_cv_{args.entradas}{args.sufijo}{args.nombre}.json (umbrales y configuracion)")


def modo_final(args):
    cfgp = DIR / f"red_cv_{args.entradas}{args.sufijo}{args.nombre}.json"
    if not cfgp.exists():
        raise SystemExit("Primero correr --modo cv con las mismas opciones.")
    cfg = json.loads(cfgp.read_text())
    t = cfg["umbrales"][f"{args.sens:.2f}"]
    D = cargar(DIR / f"datos_red_desarrollo{args.sufijo}.mat")
    P = cargar(DIR / f"datos_red_prueba_nueva{args.sufijo}.mat")
    w = pesos_paciente(D["sid"])
    prep = Prep().fit(D["X"], D["W"])
    Z, Wn = prep.transform(D["X"], D["W"])
    Zp, Wp = prep.transform(P["X"], P["W"])
    c = pesos_clase(D["y"], w)
    ep = cfg["epocas_mediana"]
    print(f"Modelo final: todo el desarrollo ({len(D['y'])} ECG), {ep} epocas, {args.semillas} semillas | "
          f"umbral fijado en la validacion cruzada ({100*args.sens:.0f} % de sensibilidad): {t:.3f}")
    s = np.mean([predecir(entrenar(Z, Wn, D["y"], c, args, 7000 + k, epocas_fijas=ep)[0], Zp, Wp)
                 for k in range(args.semillas)], axis=0)

    y, sid = P["y"], P["sid"]
    wp = pesos_paciente(sid)
    auc = auc_w(s, y, wp)
    ic = boot_auc(s, y, sid)
    m = metricas(s, y, t)
    print(f"\nPRUEBA NUEVA: {len(y)} ECG de {len(np.unique(sid))} pacientes ({y.mean()*100:.1f} % con FA)")
    print(f"AUC {auc:.3f} (IC 95 % {ic[0]:.3f} - {ic[1]:.3f}) | validacion cruzada {cfg['auc_cv']:.3f}")
    print(f"Umbral {t:.3f}: VP {m['VP']} FP {m['FP']} FN {m['FN']} VN {m['VN']} | sens {m['sens']:.1f} % | "
          f"espec {m['espec']:.1f} % | prec {m['prec']:.1f} % | LR+ {m['LR']:.2f}")
    for g, nom in ((0, "FA"), (1, "FA,ACV")):
        e = (y == 1) & (P["faacv"] == g)
        if e.any():
            print(f"  sensibilidad en {nom}: {100*np.mean(s[e] >= t):.1f} % ({e.sum()} ECG)")

    sc = DIR / "score_FA_prueba_nueva.csv"
    if sc.exists():
        import csv
        with open(sc, newline="", encoding="utf-8") as fh:
            filas = {int(float(r["study_id"])): float(r["score_FA"]) for r in csv.DictReader(fh)}
        score = np.array([filas.get(int(x), np.nan) for x in P["study"]])
        ok = ~np.isnan(score)
        ic1, ic2, icd = boot_auc(s[ok], y[ok], sid[ok], s2=score[ok])
        a1, a2 = auc_w(s[ok], y[ok], pesos_paciente(sid[ok])), auc_w(score[ok], y[ok], pesos_paciente(sid[ok]))
        print(f"\nCOMPARACION CON EL SCORE (mismos {ok.sum()} ECG):")
        print(f"  red   AUC {a1:.3f} ({ic1[0]:.3f} - {ic1[1]:.3f})")
        print(f"  score AUC {a2:.3f} ({ic2[0]:.3f} - {ic2[1]:.3f})")
        sig = "significativa" if (icd[0] > 0 or icd[1] < 0) else "el IC incluye el 0"
        print(f"  diferencia {a1-a2:+.3f} (IC 95 % {icd[0]:+.3f} a {icd[1]:+.3f}) -> {sig}")
    np.savetxt(DIR / f"red_prueba_nueva_{args.entradas}{args.sufijo}{args.nombre}.csv",
               np.column_stack([P["study"], sid, y, s, (s >= t).astype(int)]), delimiter=",",
               header="study_id,subject_id,FA,salida_red,alto", comments="", fmt=["%d", "%d", "%d", "%.6f", "%d"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--modo", choices=["cv", "final"], default="cv")
    ap.add_argument("--entradas", choices=["ambas", "forma", "tabular"], default="ambas")
    ap.add_argument("--sufijo", default="", help="sufijo de los datos exportados, ej. _h365 o _hr")
    ap.add_argument("--nombre", default="", help="sufijo extra para los archivos de salida (no pisar corridas anteriores)")
    ap.add_argument("--semillas", type=int, default=3, help="redes por ronda (se promedian)")
    ap.add_argument("--epocas", type=int, default=60)
    ap.add_argument("--paciencia", type=int, default=8)
    ap.add_argument("--lote", type=int, default=256)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--wd", type=float, default=1e-3)
    ap.add_argument("--aumentar", type=int, default=1)
    ap.add_argument("--sens", type=float, default=0.80, help="umbral a usar en --modo final (0.70 o 0.80)")
    a = ap.parse_args()
    torch.set_num_threads(max(1, torch.get_num_threads()))
    if a.modo == "cv":
        modo_cv(a)
    else:
        modo_final(a)