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
# ARCHIVOS DE ERRORES
# ============================================================

ARCHIVO_ERRORES = os.path.join(
    FILTERED_BASE,
    "errores_filtrado.txt"
)

ARCHIVO_ERRORES_DETALLADO = os.path.join(
    FILTERED_BASE,
    "errores_filtrado_detallado.txt"
)

ARCHIVO_RECUPERADOS_NAN = os.path.join(
    FILTERED_BASE,
    "recuperados_nan.txt"
)


# ============================================================
# PARAMETROS DEL FILTRO
# ============================================================

FC = 30.0
ORDEN = 6


# ============================================================
# FUNCION PARA INTERPOLAR NaN
# ============================================================

def interpolar_nan(ecg):

    ecg = np.asarray(
        ecg,
        dtype=np.float64
    ).copy()

    cantidad_canales = ecg.shape[1]

    for canal in range(cantidad_canales):

        x = ecg[:, canal]

        nan_mask = np.isnan(x)

        # Si no hay NaN en este canal
        if not np.any(nan_mask):
            continue

        indices_validos = np.where(
            ~nan_mask
        )[0]

        indices_nan = np.where(
            nan_mask
        )[0]

        # Si toda la derivacion es NaN
        if len(indices_validos) == 0:

            raise ValueError(
                "Una derivacion completa contiene solamente NaN"
            )

        # Interpolacion lineal
        x[nan_mask] = np.interp(
            indices_nan,
            indices_validos,
            x[indices_validos]
        )

        ecg[:, canal] = x

    return ecg


# ============================================================
# CREAR CARPETA DE SALIDA
# ============================================================

os.makedirs(
    FILTERED_BASE,
    exist_ok=True
)


# ============================================================
# OBTENER LISTA DE ECG ORIGINALES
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
recuperados_nan = 0


# ============================================================
# LISTAS
# ============================================================

errores_ids = []
recuperados_nan_ids = []


# ============================================================
# INFORMACION INICIAL
# ============================================================

print("")
print("============================================================")
print("             FILTRADO MASIVO DE ECG")
print("============================================================")
print("")

print("ECG originales:")
print(BASE)

print("")

print("ECG filtrados:")
print(FILTERED_BASE)

print("")

print("Filtro: Butterworth pasa-bajos")
print("Orden:", ORDEN)
print("Fc:", FC, "Hz")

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

    ruta_filtrado_hea = os.path.join(
        FILTERED_BASE,
        study_id + ".hea"
    )

    ruta_filtrado_dat = os.path.join(
        FILTERED_BASE,
        study_id + ".dat"
    )


    # ========================================================
    # COMPROBAR SI YA ESTA COMPLETO
    # ========================================================

    if (
        os.path.isfile(ruta_filtrado_hea)
        and
        os.path.isfile(ruta_filtrado_dat)
    ):

        print(
            "[{}/{}] {} -> YA EXISTE. Se saltea.".format(
                numero,
                total,
                study_id
            )
        )

        saltados += 1

        continue


    # ========================================================
    # SI SOLO EXISTE UNO DE LOS DOS ARCHIVOS
    # ========================================================

    if os.path.exists(ruta_filtrado_hea):

        print(
            "[{}/{}] {} -> Falta .dat. Se vuelve a procesar.".format(
                numero,
                total,
                study_id
            )
        )

        os.remove(ruta_filtrado_hea)


    if os.path.exists(ruta_filtrado_dat):

        print(
            "[{}/{}] {} -> Falta .hea. Se vuelve a procesar.".format(
                numero,
                total,
                study_id
            )
        )

        os.remove(ruta_filtrado_dat)


    # ========================================================
    # PROCESAR
    # ========================================================

    print(
        "[{}/{}] Procesando {}...".format(
            numero,
            total,
            study_id
        )
    )


    try:

        # ----------------------------------------------------
        # LEER ECG ORIGINAL
        # ----------------------------------------------------

        ruta = os.path.join(
            BASE,
            study_id
        )

        record = wfdb.rdrecord(ruta)


        # ----------------------------------------------------
        # CONVERTIR A NUMPY
        # ----------------------------------------------------

        ecg = np.asarray(
            record.p_signal,
            dtype=np.float64
        )


        # ----------------------------------------------------
        # COMPROBAR E INTERPOLAR NaN
        # ----------------------------------------------------

        cantidad_nan = np.isnan(ecg).sum()

        tiene_nan = cantidad_nan > 0

        if tiene_nan:

            print(
                "   AVISO -> Se encontraron {} valores NaN. "
                "Se interpolan.".format(
                    cantidad_nan
                )
            )

            ecg = interpolar_nan(ecg)


        # ----------------------------------------------------
        # COMPROBAR NaN DESPUES DE LA INTERPOLACION
        # ----------------------------------------------------

        if not np.all(np.isfinite(ecg)):

            raise ValueError(
                "La señal contiene NaN o infinitos "
                "despues de la interpolacion"
            )


        # ----------------------------------------------------
        # FRECUENCIA DE MUESTREO
        # ----------------------------------------------------

        fs = float(record.fs)


        # ----------------------------------------------------
        # COMPROBAR NYQUIST
        # ----------------------------------------------------

        if FC >= fs / 2:

            raise ValueError(
                "FC >= frecuencia de Nyquist"
            )


        # ----------------------------------------------------
        # DISEÑAR FILTRO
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
        # COMPROBAR NaN DESPUES DEL FILTRADO
        # ----------------------------------------------------

        if not np.all(np.isfinite(ecg_filtrado)):

            raise ValueError(
                "La señal filtrada contiene NaN o infinitos"
            )


        # ----------------------------------------------------
        # GUARDAR
        # ----------------------------------------------------

        wfdb.wrsamp(

            record_name=study_id,

            fs=fs,

            units=record.units,

            sig_name=record.sig_name,

            p_signal=ecg_filtrado,

            fmt=["16"] * ecg_filtrado.shape[1]
        )


        # ----------------------------------------------------
        # VERIFICAR QUE SE GUARDARON LOS DOS ARCHIVOS
        # ----------------------------------------------------

        if (
            os.path.isfile(ruta_filtrado_hea)
            and
            os.path.isfile(ruta_filtrado_dat)
        ):

            procesados += 1

            print(
                "   OK -> {} filtrado correctamente.".format(
                    study_id
                )
            )


            # ------------------------------------------------
            # REGISTRAR SI FUE RECUPERADO POR NaN
            # ------------------------------------------------

            if tiene_nan:

                recuperados_nan += 1

                recuperados_nan_ids.append(
                    study_id
                )

                with open(
                    ARCHIVO_RECUPERADOS_NAN,
                    "a"
                ) as f:

                    f.write(
                        "{} | {} valores NaN interpolados\n".format(
                            study_id,
                            cantidad_nan
                        )
                    )


        else:

            errores += 1

            mensaje = (
                "No se generaron correctamente .hea y .dat"
            )

            errores_ids.append(
                study_id
            )

            print(
                "   ERROR ->",
                mensaje
            )

            with open(
                ARCHIVO_ERRORES_DETALLADO,
                "a"
            ) as f:

                f.write(
                    "{} | {}\n".format(
                        study_id,
                        mensaje
                    )
                )


    except Exception as e:

        errores += 1

        mensaje = str(e)

        errores_ids.append(
            study_id
        )

        print(
            "   ERROR:",
            mensaje
        )


        # ----------------------------------------------------
        # GUARDAR ID + ERROR
        # ----------------------------------------------------

        with open(
            ARCHIVO_ERRORES_DETALLADO,
            "a"
        ) as f:

            f.write(
                "{} | {}\n".format(
                    study_id,
                    mensaje
                )
            )


# ============================================================
# VOLVER AL DIRECTORIO ORIGINAL
# ============================================================

os.chdir(directorio_actual)


# ============================================================
# GUARDAR SOLO LOS STUDY_ID CON ERROR
# ============================================================

with open(
    ARCHIVO_ERRORES,
    "w"
) as f:

    for study_id in errores_ids:

        f.write(
            study_id + "\n"
        )


# ============================================================
# RESUMEN
# ============================================================

print("")
print("============================================================")
print("             PROCESAMIENTO FINALIZADO")
print("============================================================")
print("")

print("ECG encontrados :", total)
print("ECG ya existentes:", saltados)
print("ECG procesados   :", procesados)
print("ECG recuperados por NaN:", recuperados_nan)
print("ECG con errores  :", errores)

print("")

print(
    "Pendientes aproximados:",
    total - saltados - procesados
)

print("")

print("Lista de errores:")
print(ARCHIVO_ERRORES)

print("")

print("Errores detallados:")
print(ARCHIVO_ERRORES_DETALLADO)

print("")

print("ECG recuperados por NaN:")
print(ARCHIVO_RECUPERADOS_NAN)

print("")

print("Carpeta salida:")
print(FILTERED_BASE)

print("")
print("============================================================")