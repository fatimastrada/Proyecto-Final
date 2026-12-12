import os
import wfdb
import numpy as np

from scipy.signal import butter, filtfilt


BASE = "/home/fstrada/physionet.org/codig/af_results/files"
FILTERED_BASE = "/home/fstrada/physionet.org/codig/af_results/filtered_files"

IDS = [
    "49945783",
    "49945876",
    "49946135",
    "49946240",
    "49946483",
    "49946761",
    "49985904",
    "49986796",
    "49987089",
    "49987338",
    "49987834",
    "49988092",
    "49988505",
    "49988934",
    "49988947",
    "49989354"
]

FC = 30.0
ORDEN = 6


print("")
print("==============================================")
print(" RECUPERACION DE LOS 16 ECG")
print("==============================================")
print("")


procesados = 0
errores = 0


for study_id in IDS:

    print("----------------------------------------------")
    print("ECG:", study_id)

    original = os.path.join(BASE, study_id)
    salida = os.path.join(FILTERED_BASE, study_id)

    try:

        # -------------------------------------------------
        # Leer ECG original
        # -------------------------------------------------

        record = wfdb.rdrecord(original)

        ecg = np.asarray(record.p_signal, dtype=np.float64)

        fs = float(record.fs)

        print("  Original shape:", ecg.shape)
        print("  Fs:", fs)

        # -------------------------------------------------
        # Comprobar NaN
        # -------------------------------------------------

        cantidad_nan = np.isnan(ecg).sum()

        if cantidad_nan > 0:

            print("  NaN encontrados:", cantidad_nan)

            for canal in range(ecg.shape[1]):

                x = ecg[:, canal]

                if np.all(np.isnan(x)):
                    raise ValueError(
                        "Una derivacion completa contiene solamente NaN"
                    )

                if np.any(np.isnan(x)):

                    indices = np.arange(len(x))
                    validos = np.isfinite(x)

                    x[~validos] = np.interp(
                        indices[~validos],
                        indices[validos],
                        x[validos]
                    )

                    ecg[:, canal] = x

        # -------------------------------------------------
        # Filtro Butterworth
        # -------------------------------------------------

        b, a = butter(
            ORDEN,
            FC / (fs / 2.0),
            btype="low"
        )

        ecg_filtrado = filtfilt(
            b,
            a,
            ecg,
            axis=0
        )

        # -------------------------------------------------
        # Comprobar resultado
        # -------------------------------------------------

        if not np.all(np.isfinite(ecg_filtrado)):
            raise ValueError(
                "El ECG filtrado contiene NaN o Inf"
            )

        print("  Filtrado OK")
        print("  Shape filtrado:", ecg_filtrado.shape)

        # -------------------------------------------------
        # Eliminar archivos de salida anteriores
        # -------------------------------------------------

        hea_salida = salida + ".hea"
        dat_salida = salida + ".dat"

        if os.path.exists(hea_salida):
            os.remove(hea_salida)

        if os.path.exists(dat_salida):
            os.remove(dat_salida)

        # -------------------------------------------------
        # Guardar
        # -------------------------------------------------

        wfdb.wrsamp(
            record_name=study_id,
            fs=fs,
            units=record.units,
            sig_name=record.sig_name,
            p_signal=ecg_filtrado,
            fmt=["16"] * ecg_filtrado.shape[1],
            write_dir=FILTERED_BASE
        )

        # -------------------------------------------------
        # Verificar archivos
        # -------------------------------------------------

        if not os.path.exists(hea_salida):
            raise IOError("No se genero el archivo .hea")

        if not os.path.exists(dat_salida):
            raise IOError("No se genero el archivo .dat")

        tam_hea = os.path.getsize(hea_salida)
        tam_dat = os.path.getsize(dat_salida)

        print("  .hea:", tam_hea, "bytes")
        print("  .dat:", tam_dat, "bytes")

        if tam_dat == 0:
            raise IOError(
                "El .dat generado tiene 0 bytes"
            )

        procesados += 1

        print("  >>> RECUPERADO CORRECTAMENTE")

    except Exception as e:

        errores += 1

        print("  >>> ERROR")
        print("  ", type(e).__name__, ":", str(e))


print("")
print("==============================================")
print(" RESULTADO")
print("==============================================")
print("Procesados correctamente:", procesados)
print("Errores:", errores)
print("==============================================")