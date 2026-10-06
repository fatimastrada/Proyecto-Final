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

# ECG filtrados que eventualmente se quieran guardar
FILTERED_BASE = "/home/fstrada/physionet.org/codig/af_results/filtered_files"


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


                ids.sort()


                respuesta = {

                    "cantidad": len(ids),

                    "ids": ids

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

print("")

print("Servidor iniciado en puerto 8001")

print("")

print("Esperando solicitudes de MATLAB...")

print("")


servidor.serve_forever()