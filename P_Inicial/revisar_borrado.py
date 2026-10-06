import csv
import os

# ============================================================
# CONFIGURACION
# ============================================================

CSV = "/home/fstrada/physionet.org/codig/ecg_no_sinusales.csv"

CARPETA = "/home/fstrada/physionet.org/codig/af_results/files"


# ============================================================
# LEER STUDY_ID DEL CSV
# ============================================================

study_ids = []

with open(CSV, "r") as f:

    lector = csv.DictReader(f)

    for fila in lector:

        study_id = fila["study_id"].strip()

        if study_id:
            study_ids.append(study_id)


study_ids = sorted(set(study_ids))


print("")
print("==============================================")
print("       COMPROBACION DE ECG A ELIMINAR")
print("==============================================")
print("")

print("Study ID en CSV:", len(study_ids))
print("")


# ============================================================
# COMPROBAR ARCHIVOS
# ============================================================

encontrados = 0
faltantes = 0

archivos_a_eliminar = []

for study_id in study_ids:

    hea = os.path.join(CARPETA, study_id + ".hea")
    dat = os.path.join(CARPETA, study_id + ".dat")

    tiene_hea = os.path.exists(hea)
    tiene_dat = os.path.exists(dat)

    if tiene_hea or tiene_dat:

        encontrados += 1

        if tiene_hea:
            archivos_a_eliminar.append(hea)

        if tiene_dat:
            archivos_a_eliminar.append(dat)

    else:

        faltantes += 1


# ============================================================
# RESULTADOS
# ============================================================

print("Study ID con archivos encontrados:", encontrados)
print("Study ID sin archivos:", faltantes)
print("")
print("Archivos que serían eliminados:",
      len(archivos_a_eliminar))
print("")


# ============================================================
# MOSTRAR PRIMEROS EJEMPLOS
# ============================================================

print("Primeros archivos que serían eliminados:")
print("")

for archivo in archivos_a_eliminar[:30]:

    print("   ", archivo)


print("")
print("==============================================")
print("        NO SE ELIMINO NADA")
print("==============================================")
print("")