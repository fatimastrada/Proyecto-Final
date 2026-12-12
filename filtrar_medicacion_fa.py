#!/usr/bin/env python3
"""
Deja en af_results/files solo los study_id de study_ids_conservar_FA.txt
(exportado por filtrar_medicacion_acv.m a partir de ecg_solo_sinus_rhythm_limpios).
Los demás se MUEVEN (no se borran) a af_results/descartadas_medicacion,
manteniendo la misma estructura de carpetas.

Uso en el cluster (por SSH/PuTTY, no a través de servidor_ecg_5.py):
    python3 filtrar_medicacion_fa.py                # simulación: no toca nada
    python3 filtrar_medicacion_fa.py --ejecutar     # mueve los archivos
"""
import argparse, os, re, shutil, sys

BASE = "/home/fstrada/physionet.org/codig/af_results"
ORIGEN = os.path.join(BASE, "files")
DESTINO = os.path.join(BASE, "descartadas_medicacion")
LISTA = os.path.join(BASE, "study_ids_conservar_FA.txt")

RE_NOMBRE = re.compile(r"(?<!\d)(\d{8})(?!\d)")
RE_CARPETA = re.compile(r"(?:^|/)s(\d{8})(?=/|$)")

def extraer_study_id(ruta):
    # MIMIC-IV-ECG: files/pXXXX/pXXXXXXXX/sYYYYYYYY/YYYYYYYY.hea
    carpeta, archivo = os.path.split(ruta)
    m = RE_NOMBRE.search(os.path.splitext(archivo)[0])
    if m:
        return m.group(1)
    m = RE_CARPETA.findall(carpeta)
    return m[-1] if m else None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ejecutar", action="store_true", help="mueve los archivos (sin esto, solo simula)")
    ap.add_argument("--lista", default=LISTA)
    a = ap.parse_args()

    if not os.path.isfile(a.lista):
        sys.exit(f"No encuentro la lista {a.lista}. Subila con WinSCP a {BASE}.")
    with open(a.lista, encoding="utf-8-sig") as f:
        conservar = {l.strip().lstrip("s") for l in f if l.strip()}
    print(f"study_id a conservar (FA): {len(conservar)}")

    n_cons = n_mov = 0
    vistos, sin_id = set(), []
    for raiz, _, archivos in os.walk(ORIGEN):
        for nom in archivos:
            ruta = os.path.join(raiz, nom)
            sid = extraer_study_id(os.path.relpath(ruta, ORIGEN))
            if sid is None:
                sin_id.append(ruta); continue
            vistos.add(sid)
            if sid in conservar:
                n_cons += 1; continue
            n_mov += 1
            destino = os.path.join(DESTINO, os.path.relpath(ruta, ORIGEN))
            if a.ejecutar:
                os.makedirs(os.path.dirname(destino), exist_ok=True)
                shutil.move(ruta, destino)
            elif n_mov <= 10:
                print("  [simulación] movería:", os.path.relpath(ruta, ORIGEN))

    if a.ejecutar:  # borra carpetas que quedaron vacías
        for raiz, dirs, archivos in os.walk(ORIGEN, topdown=False):
            if raiz != ORIGEN and not os.listdir(raiz):
                os.rmdir(raiz)

    faltan = sorted(conservar - vistos)
    modo = "EJECUTADO" if a.ejecutar else "SIMULACIÓN"
    print(f"\n===== RESUMEN FA ({modo}) =====")
    print(f"Archivos que se conservan:  {n_cons}")
    print(f"Archivos {'movidos' if a.ejecutar else 'que se moverían'}: {n_mov}")
    print(f"Señales (study_id) distintas encontradas: {len(vistos)}")
    print(f"study_id de la lista que NO están en files: {len(faltan)} {faltan[:10]}")
    print(f"Archivos sin study_id reconocible (no se tocan): {len(sin_id)} {sin_id[:5]}")

if __name__ == "__main__":
    main()