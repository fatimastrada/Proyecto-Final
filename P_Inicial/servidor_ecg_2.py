import wfdb
import os
import json
import urllib.parse

from http.server import HTTPServer, BaseHTTPRequestHandler


BASE = "/home/fstrada/physionet.org/codig/af_results/filtered_files"


class ECGHandler(BaseHTTPRequestHandler):

    def do_GET(self):

        # ---------------------------------------------------------
        # Obtener ruta solicitada
        # ---------------------------------------------------------

        url = urllib.parse.urlparse(self.path)

        # =========================================================
        # OPCION 1: LISTAR TODOS LOS ECG
        # =========================================================

        if url.path == "/lista":

            try:

                archivos = os.listdir(BASE)

                ids = []

                for archivo in archivos:

                    if archivo.endswith(".hea"):

                        study_id = archivo[:-4]

                        ids.append(study_id)

                ids.sort()

                respuesta = {
                    "cantidad": len(ids),
                    "ids": ids
                }

                contenido = json.dumps(respuesta).encode("utf-8")

                self.send_response(200)

                self.send_header(
                    "Content-Type",
                    "application/json"
                )

                self.send_header(
                    "Content-Length",
                    str(len(contenido))
                )

                self.end_headers()

                self.wfile.write(contenido)

                return

            except Exception as e:

                self.enviar_error(str(e))

                return


        # =========================================================
        # OPCION 2: LEER UN ECG
        # =========================================================

        params = urllib.parse.parse_qs(url.query)

        record_name = params.get(
            "id",
            [None]
        )[0]

        if record_name is None:

            self.enviar_error(
                "Falta el parametro id"
            )

            return

        try:

            ruta = os.path.join(
                BASE,
                record_name
            )

            # -----------------------------------------------------
            # Leer ECG mediante WFDB
            # -----------------------------------------------------

            record = wfdb.rdrecord(ruta)

            data = record.p_signal.tolist()

            fs = record.fs

            sig_name = record.sig_name

            respuesta = {

                "id": record_name,

                "fs": fs,

                "sig_name": sig_name,

                "n_samples": len(data),

                "n_channels": len(data[0]),

                "data": data

            }

            contenido = json.dumps(
                respuesta
            ).encode("utf-8")


            self.send_response(200)

            self.send_header(
                "Content-Type",
                "application/json"
            )

            self.send_header(
                "Content-Length",
                str(len(contenido))
            )

            self.end_headers()

            self.wfile.write(contenido)


        except Exception as e:

            self.enviar_error(str(e))


    # =============================================================
    # ENVIAR ERROR
    # =============================================================

    def enviar_error(self,mensaje):

        contenido = json.dumps({

            "error": mensaje

        }).encode("utf-8")


        self.send_response(500)

        self.send_header(
            "Content-Type",
            "application/json"
        )

        self.send_header(
            "Content-Length",
            str(len(contenido))
        )

        self.end_headers()

        self.wfile.write(contenido)


# ================================================================
# INICIAR SERVIDOR
# ================================================================

servidor = HTTPServer(
    ("127.0.0.1",8000),
    ECGHandler
)

print("")
print("================================================")
print("      SERVIDOR ECG - CLUSTER UNER")
print("================================================")
print("")
print("Directorio:")
print(BASE)
print("")
print("Servidor iniciado en puerto 8000")
print("")
print("Esperando solicitudes de MATLAB...")
print("")


servidor.serve_forever()