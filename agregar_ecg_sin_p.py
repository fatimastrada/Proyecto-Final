# -*- coding: utf-8 -*-
"""
AGREGAR ECG SIN ONDA P AL SERVIDOR
==================================
Busca en machine_measurements.csv de MIMIC-IV-ECG los ECG donde el equipo
NO informa onda P (p_onset y p_end = 29999, tipico de FA) y crea ENLACES
SIMBOLICOS a sus archivos .hea/.dat en una carpeta SEPARADA
(af_results/validacion_sin_p). La seleccion de af_results/files NO se toca.
No copia los archivos: no ocupa espacio en disco (cuota del cluster).

Estos ECG se usan SOLO para medir la precision del detector de onda P.
Requiere servidor_ecg_5.py (busca tambien en esa carpeta). En MATLAB,
prueba_d.m los pide con /lista?incluir_validacion=1.

Con --lista se eligen solo entre los study_id de un archivo (uno por
linea), por ejemplo los ECG en FA de los mismos pacientes del estudio.

Uso (en el cluster, Python 3.6 o superior, sin librerias extra):
    python3 agregar_ecg_sin_p.py
    python3 agregar_ecg_sin_p.py --n 40 --mimic /ruta/a/mimic-iv-ecg/1.0

Opciones:
    --n       cantidad de ECG sin P a agregar (por defecto 40)
    --mimic   carpeta raiz de MIMIC-IV-ECG (la que tiene
              machine_measurements.csv, record_list.csv y files/)
    --destino carpeta de validacion (por defecto af_results/validacion_sin_p)
    --lista   archivo con study_id candidatos (uno por linea; opcional)
    --semilla semilla de la seleccion aleatoria (reproducible)
"""

import argparse
import csv
import os
import random
import sys

MIMIC_DEF   = "/home/fstrada/physionet.org/files/mimic-iv-ecg/1.0"
DESTINO_DEF = "/home/fstrada/physionet.org/codig/af_results/validacion_sin_p"
NO_MEDIDO   = 29999


def a_num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=40)
    ap.add_argument("--mimic", default=MIMIC_DEF)
    ap.add_argument("--destino", default=DESTINO_DEF)
    ap.add_argument("--semilla", type=int, default=1)
    ap.add_argument("--lista", default=None)
    ap.add_argument("--ids", default=None,
                    help="archivo con study_id SIN P ya seleccionados (por ej. "
                         "ids_sin_p.txt generado en MATLAB); no usa machine_measurements")
    a = ap.parse_args()

    mm_csv = os.path.join(a.mimic, "machine_measurements.csv")
    rl_csv = os.path.join(a.mimic, "record_list.csv")
    if not os.path.isdir(a.mimic):
        sys.exit("No existe la carpeta %s\nIndicar con --mimic la carpeta donde estan "
                 "los ECG originales de MIMIC (.hea/.dat)" % a.mimic)
    if not a.ids and not os.path.isfile(mm_csv):
        sys.exit("No encuentro %s\nUsar --ids ids_sin_p.txt (lista generada en la PC) "
                 "o indicar la carpeta con --mimic" % mm_csv)

    # 1) ECG sin P segun el equipo (con RR medido)
    sin_p = []
    if a.ids:
        with open(a.ids) as f:
            sin_p = [x.strip().split(",")[0] for x in f if x.strip()]
        sin_p = [x for x in sin_p if x.isdigit()]
        print("study_id sin P leidos de %s: %d" % (a.ids, len(sin_p)))
    else:
      print("Leyendo machine_measurements.csv ...")
      with open(mm_csv, newline="") as f:
        for fila in csv.DictReader(f):
            pon, pend, rr = (a_num(fila.get("p_onset")), a_num(fila.get("p_end")),
                             a_num(fila.get("rr_interval")))
            if pon is None or pend is None or rr is None:
                continue
            if pon >= NO_MEDIDO and pend >= NO_MEDIDO and 0 < rr < NO_MEDIDO:
                sin_p.append(fila["study_id"].strip())
      print("ECG sin P en machine_measurements: %d" % len(sin_p))
    if a.lista:
        with open(a.lista) as f:
            permitidos = {x.strip().split(",")[0] for x in f if x.strip()}
        sin_p = [x for x in sin_p if x in permitidos]
        print("... de ellos, en %s: %d" % (a.lista, len(sin_p)))

    # 2) Los que ya estan en el servidor
    os.makedirs(a.destino, exist_ok=True)
    ya = {x[:-4] for x in os.listdir(a.destino) if x.endswith(".hea")}
    candidatos = sorted(set(sin_p) - ya)
    ya_sin_p = len(set(sin_p) & ya)
    print("Sin P que ya estan en el servidor: %d" % ya_sin_p)

    random.seed(a.semilla)
    random.shuffle(candidatos)

    # 3) Rutas de los archivos (record_list.csv o recorrido de files/)
    rutas = {}
    if os.path.isfile(rl_csv):
        with open(rl_csv, newline="") as f:
            for fila in csv.DictReader(f):
                rutas[fila["study_id"].strip()] = os.path.join(a.mimic, fila["path"].strip())
    else:
        print("No hay record_list.csv: recorriendo files/ (puede tardar unos minutos)...")
        buscados = set(candidatos)
        raiz_busq = os.path.join(a.mimic, "files")
        if not os.path.isdir(raiz_busq):
            raiz_busq = a.mimic
        for raiz, _, archivos in os.walk(raiz_busq, followlinks=True):
            for x in archivos:
                if x.endswith(".hea") and x[:-4] in buscados:
                    rutas[x[:-4]] = os.path.join(raiz, x[:-4])

    # 4) Enlaces simbolicos
    agregados = []
    for sid in candidatos:
        if len(agregados) >= a.n:
            break
        base = rutas.get(sid)
        if not base or not (os.path.isfile(base + ".hea") and os.path.isfile(base + ".dat")):
            continue
        for ext in (".hea", ".dat"):
            enlace = os.path.join(a.destino, sid + ext)
            if not os.path.lexists(enlace):
                os.symlink(base + ext, enlace)
        agregados.append(sid)

    print("\nAgregados al servidor: %d ECG sin P" % len(agregados))
    print("Total sin P disponibles ahora: %d" % (ya_sin_p + len(agregados)))
    if len(agregados) < min(a.n, len(candidatos)):
        print("ATENCION: no se encontraron los archivos de todos; revisar --mimic")
    with open(os.path.join(os.path.dirname(a.destino.rstrip("/")),
                           "ecg_sin_p_agregados.txt"), "a") as f:
        for sid in agregados:
            f.write(sid + "\n")


if __name__ == "__main__":
    main()