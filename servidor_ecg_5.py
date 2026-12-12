import wfdb
import os
import json
import urllib.parse
import numpy as np

from http.server import HTTPServer, BaseHTTPRequestHandler


# ============================================================
# RUTAS
# ============================================================

# ECG originales en el cluster
BASE = "/home/fstrada/physionet.org/codig/af_results/files"

# ECG SIN onda P usados SOLO para validar la precision del detector
# (los agrega agregar_ecg_sin_p.py como enlaces). Carpeta separada:
# la seleccion de af_results/files no se toca.
VALIDACION_BASE = "/home/fstrada/physionet.org/codig/af_results/validacion_sin_p"

# ECG filtrados que eventualmente se quieran guardar
FILTERED_BASE = "/home/fstrada/physionet.org/codig/af_results/filtered_files"

# QT Database (PhysioNet) para validar el detector de onda P.
# Descarga (una sola vez, en el cluster):
#   python3 -c "import wfdb; wfdb.dl_database('qtdb', '/home/fstrada/physionet.org/qtdb')"
QTDB_BASE = "/home/fstrada/physionet.org/qtdb"

# Simbolos de latido validos en las anotaciones .q1c
SIMBOLOS_LATIDO = set("NLRAaJSVFejnE/fQ")


# ============================================================
# CREAR CARPETA DE SALIDA
# ============================================================

os.makedirs(
    FILTERED_BASE,
    exist_ok=True
)


# ============================================================
# SERVIDOR
# ============================================================

class ECGHandler(BaseHTTPRequestHandler):


    # ========================================================
    # GET
    # ========================================================

    def do_GET(self):

        url = urllib.parse.urlparse(
            self.path
        )

        params = urllib.parse.parse_qs(
            url.query
        )


        # ====================================================
        # /lista
        #
        # Devuelve los Study ID disponibles
        # ====================================================

        if url.path == "/lista":

            try:

                archivos = os.listdir(BASE)

                ids = []

                for archivo in archivos:

                    if archivo.endswith(".hea"):

                        study_id = archivo[:-4]

                        ids.append(
                            study_id
                        )


                # /lista?incluir_validacion=1 suma los ECG sin P de
                # validacion (solo los usa la evaluacion de prueba_d)
                ids_val = []

                if "incluir_validacion" in params and os.path.isdir(VALIDACION_BASE):

                    ids_val = sorted(
                        a[:-4] for a in os.listdir(VALIDACION_BASE)
                        if a.endswith(".hea")
                    )

                    ids = list(set(ids) | set(ids_val))


                ids.sort()


                respuesta = {

                    "cantidad": len(ids),

                    "ids": ids,

                    "ids_validacion": ids_val

                }


                self.enviar_json(
                    respuesta
                )

                return


            except Exception as e:

                self.enviar_error(
                    str(e)
                )

                return


        # ====================================================
        # /ecg?id=...
        #
        # MATLAB solicita un ECG mediante su Study ID
        # ====================================================

        if url.path == "/ecg":

            study_id = params.get(
                "id",
                [None]
            )[0]


            # ------------------------------------------------
            # Verificar ID
            # ------------------------------------------------

            if study_id is None:

                self.enviar_error(
                    "Falta el parametro id"
                )

                return


            try:

                # ------------------------------------------------
                # Ruta del ECG
                # ------------------------------------------------

                ruta = os.path.join(
                    BASE,
                    study_id
                )

                # Si no esta en la seleccion, buscar en la carpeta
                # de validacion (ECG sin P)
                if (not os.path.exists(ruta + ".hea")
                        and os.path.exists(os.path.join(VALIDACION_BASE, study_id + ".hea"))):

                    ruta = os.path.join(
                        VALIDACION_BASE,
                        study_id
                    )


                archivo_hea = ruta + ".hea"

                archivo_dat = ruta + ".dat"


                # ------------------------------------------------
                # Verificar que existan ambos archivos
                # ------------------------------------------------

                if not os.path.exists(archivo_hea):

                    self.enviar_error(
                        "No existe el archivo .hea para el Study ID "
                        + str(study_id)
                    )

                    return


                if not os.path.exists(archivo_dat):

                    self.enviar_error(
                        "No existe el archivo .dat para el Study ID "
                        + str(study_id)
                    )

                    return


                # ------------------------------------------------
                # Leer ECG con WFDB
                # ------------------------------------------------

                record = wfdb.rdrecord(
                    ruta
                )


                # ------------------------------------------------
                # Datos
                # ------------------------------------------------

                data = record.p_signal.tolist()

                fs = record.fs

                sig_name = record.sig_name


                # ------------------------------------------------
                # IMPORTANTE
                #
                # machine_measurements está ahora en la PC.
                #
                # Por eso el puente no intenta leerlo.
                # MATLAB puede obtener el filtering localmente.
                # ------------------------------------------------

                respuesta = {

                    "id": study_id,

                    "fs": fs,

                    "sig_name": sig_name,

                    "n_samples": len(data),

                    "n_channels": len(data[0]),

                    "data": data

                }


                # ------------------------------------------------
                # Enviar ECG a MATLAB
                # ------------------------------------------------

                self.enviar_json(
                    respuesta
                )

                return


            except Exception as e:

                self.enviar_error(
                    str(e)
                )

                return


        # ====================================================
        # /qtdb_lista
        #
        # Registros de la QT Database con anotacion manual (.q1c)
        # ====================================================

        if url.path == "/qtdb_lista":

            try:
                ids = sorted(
                    a[:-4] for a in os.listdir(QTDB_BASE)
                    if a.endswith(".q1c")
                    and os.path.exists(os.path.join(QTDB_BASE, a[:-4] + ".hea"))
                )
                self.enviar_json({"cantidad": len(ids), "ids": ids})
            except Exception as e:
                self.enviar_error(str(e))
            return


        # ====================================================
        # /qtdb?id=sel100
        #
        # Devuelve el tramo de señal que contiene los latidos
        # anotados a mano (.q1c) y las anotaciones de cada latido:
        #   QRS (pico, inicio) y onda P (inicio, pico, fin).
        # Las posiciones son indices 0-based relativos al tramo;
        # -1 = no anotado.
        # ====================================================

        if url.path == "/qtdb":

            rec_id = params.get("id", [None])[0]

            if rec_id is None:
                self.enviar_error("Falta el parametro id")
                return

            try:
                ruta = os.path.join(QTDB_BASE, rec_id)

                ann = wfdb.rdann(ruta, "q1c")
                sym = list(ann.symbol)
                smp = [int(v) for v in ann.sample]

                latidos = []
                for i, s_ in enumerate(sym):
                    if s_ not in SIMBOLOS_LATIDO:
                        continue
                    lat = {"qrs": smp[i], "qrs_on": -1,
                           "p_on": -1, "p_pico": -1, "p_off": -1}
                    if i > 0 and sym[i-1] == "(":
                        lat["qrs_on"] = smp[i-1]
                    # Onda P anotada antes de este latido (entre el latido
                    # anterior y este)
                    j = i - 1
                    while j >= 0 and sym[j] not in SIMBOLOS_LATIDO:
                        if sym[j] == "p":
                            lat["p_pico"] = smp[j]
                            if j > 0 and sym[j-1] == "(":
                                lat["p_on"] = smp[j-1]
                            if j + 1 < len(sym) and sym[j+1] == ")":
                                lat["p_off"] = smp[j+1]
                            break
                        j -= 1
                    latidos.append(lat)

                if not latidos:
                    self.enviar_error("Sin latidos anotados en " + rec_id)
                    return

                record = wfdb.rdrecord(ruta)
                fs = float(record.fs)
                n_tot = record.p_signal.shape[0]

                # Tramo: desde 2 s antes del primer latido anotado hasta
                # 2 s despues del ultimo
                ini = max(0, min(l["qrs"] for l in latidos) - int(2 * fs))
                fin = min(n_tot, max(l["qrs"] for l in latidos) + int(2 * fs))

                senal = np.nan_to_num(record.p_signal[ini:fin, :]).tolist()

                def rel(v):
                    return v - ini if v >= 0 else -1

                for l in latidos:
                    for k in l:
                        l[k] = rel(l[k])

                self.enviar_json({
                    "id": rec_id,
                    "fs": fs,
                    "sig_name": record.sig_name,
                    "inicio_tramo": ini,
                    "data": senal,
                    "latidos": latidos
                })

            except Exception as e:
                self.enviar_error(str(e))
            return


        # ====================================================
        # RUTA NO ENCONTRADA
        # ====================================================

        self.enviar_error(
            "Ruta no encontrada"
        )


    # ========================================================
    # POST
    # ========================================================

    def do_POST(self):

        url = urllib.parse.urlparse(
            self.path
        )


        # ====================================================
        # /guardar
        #
        # Permite que MATLAB envíe una señal filtrada
        # para guardarla como WFDB en el cluster.
        # ====================================================

        if url.path == "/guardar":

            try:

                # ------------------------------------------------
                # Leer tamaño del mensaje
                # ------------------------------------------------

                longitud = int(
                    self.headers.get(
                        "Content-Length",
                        0
                    )
                )


                # ------------------------------------------------
                # Leer contenido
                # ------------------------------------------------

                cuerpo = self.rfile.read(
                    longitud
                )


                # ------------------------------------------------
                # Convertir JSON
                # ------------------------------------------------

                datos = json.loads(
                    cuerpo.decode(
                        "utf-8"
                    )
                )


                # ------------------------------------------------
                # Obtener información
                # ------------------------------------------------

                study_id = str(
                    datos["id"]
                )


                ecg = np.asarray(
                    datos["data"],
                    dtype=np.float64
                )


                fs = float(
                    datos["fs"]
                )


                sig_name = datos[
                    "sig_name"
                ]


                # ------------------------------------------------
                # Ruta de salida
                # ------------------------------------------------

                ruta_salida = os.path.join(
                    FILTERED_BASE,
                    study_id
                )


                # ------------------------------------------------
                # Guardar como WFDB
                # ------------------------------------------------

                wfdb.wrsamp(

                    record_name=ruta_salida,

                    fs=fs,

                    units=[
                        "mV"
                    ] * len(sig_name),

                    sig_name=sig_name,

                    p_signal=ecg,

                    fmt=[
                        "16"
                    ] * len(sig_name)

                )


                # ------------------------------------------------
                # Respuesta
                # ------------------------------------------------

                respuesta = {

                    "ok": True,

                    "id": study_id,

                    "ruta": ruta_salida

                }


                self.enviar_json(
                    respuesta
                )

                return


            except Exception as e:

                self.enviar_error(
                    str(e)
                )

                return


        # ====================================================
        # RUTA POST NO ENCONTRADA
        # ====================================================

        self.enviar_error(
            "Ruta POST no encontrada"
        )


    # ========================================================
    # ENVIAR JSON
    # ========================================================

    def enviar_json(
        self,
        datos
    ):

        contenido = json.dumps(
            datos
        ).encode(
            "utf-8"
        )


        self.send_response(
            200
        )


        self.send_header(
            "Content-Type",
            "application/json"
        )


        self.send_header(
            "Content-Length",
            str(len(contenido))
        )


        self.end_headers()


        self.wfile.write(
            contenido
        )


    # ========================================================
    # ENVIAR ERROR
    # ========================================================

    def enviar_error(
        self,
        mensaje
    ):

        contenido = json.dumps({

            "error": mensaje

        }).encode(
            "utf-8"
        )


        self.send_response(
            500
        )


        self.send_header(
            "Content-Type",
            "application/json"
        )


        self.send_header(
            "Content-Length",
            str(len(contenido))
        )


        self.end_headers()


        self.wfile.write(
            contenido
        )


# ============================================================
# INICIAR SERVIDOR
# ============================================================

servidor = HTTPServer(

    (
        "127.0.0.1",
        8001
    ),

    ECGHandler

)


print("")
print("================================================")
print("       SERVIDOR ECG - CLUSTER")
print("================================================")
print("")

print("ECG originales:")
print(BASE)

print("")

print("ECG filtrados:")
print(FILTERED_BASE)
print(VALIDACION_BASE)

print("")

print("QT Database:")
print(QTDB_BASE)

print("")

print("Servidor iniciado en puerto 8001")

print("")

print("Esperando solicitudes de MATLAB...")

print("")


servidor.serve_forever()