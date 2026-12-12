import pandas as pd
import os

# ============================================================
# ARCHIVOS
# ============================================================

carpeta = r"C:\Users\Fatim\Desktop\Facultad\Tesis"

archivo_study = os.path.join(
    carpeta,
    "study_id_ACV_sinusal.csv"
)

archivo_record = os.path.join(
    carpeta,
    "record_list.csv"
)

archivo_salida = os.path.join(
    carpeta,
    "study_id_ACV_sinusal_paths.csv"
)


# ============================================================
# 1. LEER LOS STUDY_ID
# ============================================================

print("Leyendo study_id_ACV_sinusal.csv...")

df_study = pd.read_csv(archivo_study)

df_study["study_id"] = (
    df_study["study_id"]
    .astype(str)
    .str.strip()
)

study_ids = set(df_study["study_id"])

print("Study_id a buscar:", len(study_ids))


# ============================================================
# 2. LEER RECORD_LIST POR BLOQUES
# ============================================================

print("\nBuscando los study_id en record_list...")

resultados = []

for bloque in pd.read_csv(
    archivo_record,
    chunksize=100000
):

    bloque["study_id"] = (
        bloque["study_id"]
        .astype(str)
        .str.strip()
    )

    coincidencias = bloque[
        bloque["study_id"].isin(study_ids)
    ]

    if not coincidencias.empty:
        resultados.append(
            coincidencias[
                ["study_id", "path"]
            ]
        )


# ============================================================
# 3. UNIR RESULTADOS
# ============================================================

if resultados:

    df_resultado = pd.concat(
        resultados,
        ignore_index=True
    )

    df_resultado = df_resultado.drop_duplicates(
        subset=["study_id"]
    )

else:

    df_resultado = pd.DataFrame(
        columns=["study_id", "path"]
    )


# ============================================================
# 4. GUARDAR
# ============================================================

df_resultado.to_csv(
    archivo_salida,
    index=False
)


# ============================================================
# 5. INFORMACIÓN
# ============================================================

print("\n==========================================")
print("PROCESO TERMINADO")
print("==========================================")

print("Study_id buscados:", len(study_ids))
print("Study_id encontrados:", len(df_resultado))
print(
    "Study_id no encontrados:",
    len(study_ids) - len(df_resultado)
)

print("\nArchivo creado:")
print(archivo_salida)

print("\nPrimeras filas:")
print(df_resultado.head(10))