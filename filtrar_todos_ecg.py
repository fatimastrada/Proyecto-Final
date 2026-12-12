import os
import wfdb
import numpy as np
import subprocess
from scipy.signal import butter, filtfilt


# ============================================================
# RUTAS
# ============================================================

BASE = "/home/fstrada/physionet.org/codig/af_results/files"

FILTERED_BASE = "/home/fstrada/physionet.org/codig/af_results/filtered_files"


# ============================================================
# PARÁMETROS DEL FILTRO
# ============================================================

FC = 30.0
ORDEN = 6


# ============================================================
# CREAR CARPETA DE SALIDA
# ============================================================

os.makedirs(
    FILTERED_BASE,
    exist_ok=True
)


# ============================================================
# OBTENER LISTA DE ECG MEDIANTE FIND
# ============================================================

resultado_find = subprocess.check_output(
    [
        "find",
        BASE,
        "-maxdepth", "1",
        "-type", "f",
        "-name", "*.hea"
    ]
).decode("utf-8")

archivos = sorted(
    os.path.basename(ruta.strip())
    for ruta in resultado_find.splitlines()
    if ruta.strip()
)


# ============================================================
# CONTADORES
# ============================================================

total = len(archivos)

procesados = 0
errores = 0
saltados = 0


# ============================================================
# INFORMACIÓN INICIAL
# ============================================================

print("")
print("============================================================")
print("        FILTRADO MASIVO DE ECG")
print("============================================================")
print("")

print("ECG originales:")
print(BASE)

print("")

print("ECG filtrados:")
print(FILTERED_BASE)

print("")

print("Filtro: Butterworth pasa-bajos")
print("Orden :", ORDEN)
print("Fc    :", FC, "Hz")

print("")

print("ECG encontrados:", total)

print("")
print("============================================================")
print("")


# ============================================================
# CAMBIAR AL DIRECTORIO DE SALIDA
# ============================================================

directorio_actual = os.getcwd()

os.chdir(FILTERED_BASE)


# ============================================================
# PROCESAR ECG
# ============================================================

for numero, archivo in enumerate(archivos, start=1):

    study_id = archivo[:-4]


    # --------------------------------------------------------
    # RUTAS DE LOS ARCHIVOS FILTRADOS
    # --------------------------------------------------------

    ruta_filtrado_hea = os.path.join(
        FILTERED_BASE,
        study_id + ".hea"
    )

    ruta_filtrado_dat = os.path.join(
        FILTERED_BASE,
        study_id + ".dat"
    )


    # --------------------------------------------------------
    # COMPROBAR SI YA EXISTEN LOS DOS ARCHIVOS FILTRADOS
    # --------------------------------------------------------

    if (
        os.path.exists(ruta_filtrado_hea)
        and
        os.path.exists(ruta_filtrado_dat)
    ):

        print(
            "[{}/{}] {} -> Ya existe. Se saltea.".format(
                numero,
                total,
                study_id
            )
        )

        saltados += 1

        continue


    # --------------------------------------------------------
    # MOSTRAR PROGRESO
    # --------------------------------------------------------

    print(
        "[{}/{}] Procesando {}".format(
            numero,
            total,
            study_id
        )
    )


    try:

        # ----------------------------------------------------
        # RUTA DEL REGISTRO ORIGINAL
        # ----------------------------------------------------

        ruta = os.path.join(
            BASE,
            study_id
        )


        # ----------------------------------------------------
        # LEER ECG
        # ----------------------------------------------------

        record = wfdb.rdrecord(
            ruta
        )


        ecg = np.asarray(
            record.p_signal,
            dtype=np.float64
        )


        fs = float(
            record.fs
        )


        # ----------------------------------------------------
        # COMPROBAR NYQUIST
        # ----------------------------------------------------

        if FC >= fs / 2:

            raise ValueError(
                "FC >= frecuencia de Nyquist"
            )


        # ----------------------------------------------------
        # DISEÑAR FILTRO BUTTERWORTH
        # ----------------------------------------------------

        b, a = butter(
            ORDEN,
            FC / (fs / 2),
            btype="low"
        )


        # ----------------------------------------------------
        # FILTRAR TODAS LAS DERIVACIONES
        # ----------------------------------------------------

        ecg_filtrado = filtfilt(
            b,
            a,
            ecg,
            axis=0
        )


        # ----------------------------------------------------
        # GUARDAR ECG FILTRADO
        # ----------------------------------------------------

        wfdb.wrsamp(

            record_name=study_id,

            fs=fs,

            units=record.units,

            sig_name=record.sig_name,

            p_signal=ecg_filtrado,

            fmt=["16"] * ecg_filtrado.shape[1]
        )


        procesados += 1


    except Exception as e:

        errores += 1

        print(
            "   ERROR:",
            str(e)
        )


# ============================================================
# VOLVER AL DIRECTORIO ORIGINAL
# ============================================================

os.chdir(directorio_actual)


# ============================================================
# RESUMEN FINAL
# ============================================================

print("")
print("============================================================")
print("              PROCESAMIENTO FINALIZADO")
print("============================================================")
print("")

print("ECG encontrados :", total)
print("ECG ya existentes:", saltados)
print("ECG procesados   :", procesados)
print("ECG con errores  :", errores)

print("")

print("Carpeta salida:")
print(FILTERED_BASE)

print("")

print("============================================================")

