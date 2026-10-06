import csv
import os

# ============================================================
# CONFIGURACION
# ============================================================

CSV = "/home/fstrada/physionet.org/codig/machine_measurements.csv.filepart"

CARPETA_ECG = "/home/fstrada/physionet.org/codig/af_results/files"
SALIDA = "/tmp/ecg_no_sinusales.csv"


# ============================================================
# 1. OBTENER LOS STUDY_ID QUE REALMENTE ESTAN DESCARGADOS
# ============================================================

print("")
print("==============================================")
print("     REVISION DE RITMOS DE LOS ECG")
print("==============================================")
print("")

print("Buscando ECG descargados...")

study_descargados = set()

for archivo in os.listdir(CARPETA_ECG):

    if archivo.endswith(".hea"):

        study_id = archivo[:-4]
        study_descargados.add(study_id)


print("ECG descargados (.hea):", len(study_descargados))


# ============================================================
# 2. LEER MACHINE MEASUREMENTS
# ============================================================

print("")
print("Leyendo machine_measurements...")

sinusales = set()
no_sinusales = set()
sin_informacion_ritmo = set()

filas_encontradas = 0


with open(CSV, "r") as f:

    lector = csv.DictReader(f)

    for fila in lector:

        study_id = fila["study_id"].strip()

        # Solo nos interesan los ECG que efectivamente
        # fueron descargados
        if study_id not in study_descargados:
            continue

        filas_encontradas += 1

        # ----------------------------------------------------
        # Juntar todos los report_0 ... report_17
        # ----------------------------------------------------

        reportes = []

        for i in range(18):

            campo = "report_" + str(i)

            valor = fila.get(campo, "")

            if valor is not None:

                valor = valor.strip()

                if valor != "":
                    reportes.append(valor)

        texto = " ".join(reportes).lower()


        # ----------------------------------------------------
        # Determinar ritmo
        # ----------------------------------------------------

        if "sinus rhythm" in texto:

            sinusales.add(study_id)

        elif "sinus" in texto:

            # Por ejemplo:
            # Sinus tachycardia
            # Sinus bradycardia
            # Sinus arrhythmia

            no_sinusales.add(study_id)

        else:

            no_sinusales.add(study_id)

            sin_informacion_ritmo.add(study_id)


# ============================================================
# 3. ECG DESCARGADOS SIN REGISTRO EN EL CSV
# ============================================================

todos_conocidos = sinusales.union(no_sinusales)

sin_csv = study_descargados - todos_conocidos


# ============================================================
# 4. MOSTRAR RESULTADOS
# ============================================================

print("")
print("==============================================")
print("              RESULTADOS")
print("==============================================")
print("")

print("ECG descargados:              ", len(study_descargados))
print("Filas encontradas en CSV:     ", filas_encontradas)
print("Ritmos sinusales:              ", len(sinusales))
print("No identificados como sinusales:", len(no_sinusales))
print("Sin informacion en reportes:   ", len(sin_informacion_ritmo))
print("Sin registro en CSV:           ", len(sin_csv))


# ============================================================
# 5. GUARDAR ECG NO SINUSALES
# ============================================================

print("")
print("Guardando lista de ECG a revisar...")


with open(SALIDA, "w") as f:

    f.write("study_id,motivo\n")

    for study_id in sorted(no_sinusales):

        if study_id in sin_informacion_ritmo:
            motivo = "sin informacion de ritmo"

        else:
            motivo = "no identificado como Sinus rhythm"

        f.write(study_id + "," + motivo + "\n")


print("")
print("Archivo generado:")
print(SALIDA)


# ============================================================
# 6. MOSTRAR ALGUNOS EJEMPLOS
# ============================================================

print("")
print("Primeros ECG no sinusales:")

for study_id in sorted(no_sinusales)[:30]:

    print("   ", study_id)


print("")
print("==============================================")
print("        REVISION FINALIZADA")
print("==============================================")
print("")