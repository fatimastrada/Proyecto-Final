import pandas as pd
import os

# ============================================================
# ARCHIVOS
# ============================================================

ruta_subjects = "/home/fstrada/physionet.org/pacientes_filtrados_subject_id.csv"

ruta_machine = "/home/fstrada/physionet.org/machine_measurements.csv.filepart"

ruta_salida = "/home/fstrada/physionet.org/study_id_ACV_sinusal.csv"


# ============================================================
# 1. LEER LOS SUBJECT_ID DE LOS PACIENTES CON ACV
# ============================================================

print("Leyendo pacientes con ACV...")

pacientes = pd.read_csv(ruta_subjects)

# Asegurarnos de que subject_id tenga el mismo tipo
pacientes["subject_id"] = pacientes["subject_id"].astype(str).str.strip()

# Convertir a conjunto para hacer la búsqueda más rápida
subjects_acv = set(pacientes["subject_id"])

print("Cantidad de pacientes con ACV:", len(subjects_acv))


# ============================================================
# 2. PROCESAR MACHINE_MEASUREMENTS POR BLOQUES
# ============================================================

print("Procesando machine_measurements.csv.filepart...")

resultados = []

for bloque in pd.read_csv(
    ruta_machine,
    chunksize=100000,
    usecols=["subject_id", "study_id", "report_0"]
):

    # Convertir subject_id a texto
    bloque["subject_id"] = bloque["subject_id"].astype(str).str.strip()

    # Limpiar report_0
    bloque["report_0"] = bloque["report_0"].astype(str).str.strip()

    # --------------------------------------------------------
    # FILTRO 1: pacientes que tienen registro de ACV
    # FILTRO 2: report_0 = "Sinus rhythm"
    # --------------------------------------------------------

    filtrado = bloque[
        (bloque["subject_id"].isin(subjects_acv)) &
        (bloque["report_0"] == "Sinus rhythm")
    ]

    if not filtrado.empty:
        resultados.append(
            filtrado[["study_id"]]
        )


# ============================================================
# 3. UNIR LOS RESULTADOS
# ============================================================

if resultados:

    resultados = pd.concat(resultados, ignore_index=True)

    # Eliminar study_id repetidos
    resultados = resultados.drop_duplicates()

    # Ordenar
    resultados = resultados.sort_values("study_id")

else:

    resultados = pd.DataFrame(columns=["study_id"])


# ============================================================
# 4. GUARDAR ARCHIVO
# ============================================================

resultados.to_csv(
    ruta_salida,
    index=False
)


# ============================================================
# 5. MOSTRAR RESULTADO
# ============================================================

print()
print("==========================================")
print("PROCESO TERMINADO")
print("==========================================")
print("Pacientes con ACV:", len(subjects_acv))
print("Study_id con ritmo sinusal:", len(resultados))
print()
print("Archivo creado:")
print(ruta_salida)