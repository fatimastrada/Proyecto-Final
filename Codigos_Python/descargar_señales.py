import pandas as pd
import os
import shutil

archivo_csv = "/home/fstrada/physionet.org/study_id_ACV_sinusal_paths.csv"
carpeta_salida = "/home/fstrada/physionet.org/codig/stroke_results"
base = "/home/fstrada/physionet.org"

os.makedirs(carpeta_salida, exist_ok=True)

df = pd.read_csv(archivo_csv)

df["study_id"] = df["study_id"].astype(str).str.strip()
df["path"] = df["path"].astype(str).str.strip()

print("Study_id a descargar:", len(df))

copiados = 0
errores = 0

for i, fila in df.iterrows():

    study_id = fila["study_id"]
    ruta = fila["path"]

    # Probar distintas formas de construir la ruta
    posibles = []

    if ruta.startswith("/"):
        posibles.append(ruta)
    else:
        posibles.append(os.path.join(base, ruta))
        posibles.append(os.path.join(base, "files", ruta))

    ruta_base = None

    for posible in posibles:
        if os.path.exists(posible + ".hea") and os.path.exists(posible + ".dat"):
            ruta_base = posible
            break

    if ruta_base is None:
        print("NO ENCONTRADO:", study_id, ruta)
        errores += 1
        continue

    archivo_hea = ruta_base + ".hea"
    archivo_dat = ruta_base + ".dat"

    try:
        shutil.copy2(
            archivo_hea,
            os.path.join(carpeta_salida, study_id + ".hea")
        )

        shutil.copy2(
            archivo_dat,
            os.path.join(carpeta_salida, study_id + ".dat")
        )

        copiados += 1

        if copiados % 100 == 0:
            print("Copiados:", copiados)

    except Exception as e:
        print("ERROR:", study_id, e)
        errores += 1

print()
print("===================================")
print("PROCESO TERMINADO")
print("===================================")
print("Solicitados:", len(df))
print("Copiados:", copiados)
print("Errores:", errores)
print("Destino:", carpeta_salida)