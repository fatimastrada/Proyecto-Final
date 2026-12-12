import wfdb
from http.server import HTTPServer, BaseHTTPRequestHandler
import urllib.parse
import json

BASE = "/home/fstrada/physionet.org/codig/af_results/files"


class ECGHandler(BaseHTTPRequestHandler):

    def do_GET(self):

        params = urllib.parse.parse_qs(
            urllib.parse.urlparse(self.path).query
        )

        record_name = params.get("id", [None])[0]

        if record_name is None:
            self.send_error(400, "Falta el parametro id")
            return

        try:
            ruta = BASE + "/" + record_name

            # Leer ECG directamente desde el cluster
            record = wfdb.rdrecord(ruta)

            # Datos de la señal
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

            contenido = json.dumps(respuesta).encode("utf-8")

            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header(
                "Content-Length",
                str(len(contenido))
            )
            self.end_headers()

            self.wfile.write(contenido)

        except Exception as e:

            mensaje = json.dumps({
                "error": str(e)
            }).encode("utf-8")

            self.send_response(500)
            self.send_header("Content-Type", "application/json")
            self.end_headers()

            self.wfile.write(mensaje)


servidor = HTTPServer(
    ("127.0.0.1", 8000),
    ECGHandler
)

print("Servidor ECG iniciado en puerto 8000")

servidor.serve_forever()