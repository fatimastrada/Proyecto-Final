import pandas as pd
import os
import urllib.request


# ============================================================
# RUTAS
# ============================================================

archivo_csv = r"C:\Users\Fatim\Desktop\Facultad\Tesis\study_id_ACV_sinusal_paths.csv"

carpeta_salida = r"C:\Users\Fatim\Desktop\Facultad\Tesis\Señales_acv"


# ============================================================
# URL DE PHYSIONET
# ============================================================

base_url = "https://physionet.org/files/mimic-iv-ecg/1.0/"


# ============================================================
# CREAR CARPETA
# ============================================================

if not os.path.exists(carpeta_salida):
    os.makedirs(carpeta_salida)


# ============================================================
# LEER CSV
# ============================================================

df = pd.read_csv(archivo_csv)

df["study_id"] = df["study_id"].astype(str).str.strip()
df["path"] = df["path"].astype(str).str.strip()


print()
print("==========================================")
print("DESCARGA DE ECG - ACV SINUSAL")
print("==========================================")
print()

print("Study_id encontrados:", len(df))
print("Destino:", carpeta_salida)
print()


# ============================================================
# CONTADORES
# ============================================================

descargados = 0
saltados = 0
errores = 0


# ============================================================
# DESCARGAR ECG
# ============================================================

for i, fila in df.iterrows():

    study_id = fila["study_id"]
    path = fila["path"]

    url_base = base_url + path

    destino_hea = os.path.join(
        carpeta_salida,
        study_id + ".hea"
    )

    destino_dat = os.path.join(
        carpeta_salida,
        study_id + ".dat"
    )


    # ========================================================
    # COMPROBAR SI YA ESTA DESCARGADO
    # ========================================================

    if (
        os.path.exists(destino_hea)
        and
        os.path.exists(destino_dat)
    ):

        print(
            "[{}/{}] {} -> Ya existe. Se saltea.".format(
                i + 1,
                len(df),
                study_id
            )
        )

        saltados += 1

        continue


    # ========================================================
    # DESCARGAR
    # ========================================================

    print(
        "[{}/{}] Descargando {}...".format(
            i + 1,
            len(df),
            study_id
        )
    )


    try:

        urllib.request.urlretrieve(
            url_base + ".hea",
            destino_hea
        )

        urllib.request.urlretrieve(
            url_base + ".dat",
            destino_dat
        )


        # ====================================================
        # VERIFICAR QUE EXISTAN LOS DOS ARCHIVOS
        # ====================================================

        if (
            os.path.exists(destino_hea)
            and
            os.path.exists(destino_dat)
        ):

            descargados += 1

            print(
                "   OK -> {} descargado.".format(
                    study_id
                )
            )

        else:

            errores += 1

            print(
                "   ERROR -> Faltan archivos."
            )


    except Exception as e:

        print(
            "   ERROR:",
            study_id,
            e
        )


        # ----------------------------------------------------
        # ELIMINAR ARCHIVOS INCOMPLETOS
        # ----------------------------------------------------

        if os.path.exists(destino_hea):
            os.remove(destino_hea)

        if os.path.exists(destino_dat):
            os.remove(destino_dat)

        errores += 1


# ============================================================
# RESUMEN
# ============================================================

print()
print("==========================================")
print("PROCESO TERMINADO")
print("==========================================")
print()

print("Solicitados :", len(df))
print("Descargados :", descargados)
print("Ya existentes:", saltados)
print("Errores     :", errores)

print()
print("Destino:")
print(carpeta_salida)

print()
print("==========================================")