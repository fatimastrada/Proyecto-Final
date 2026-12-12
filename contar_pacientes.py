#!/usr/bin/env python3
"""Cuenta pacientes únicos y estudios en una carpeta de MIMIC-IV-ECG."""
import argparse
import re
from collections import Counter
from pathlib import Path


SUBJECT_ID = re.compile(r"^p\d+$", re.IGNORECASE)
STUDY_ID = re.compile(r"^s\d+$", re.IGNORECASE)


def main():
    parser = argparse.ArgumentParser(
        description="Cuenta subject_id únicos a partir de archivos .hea/.dat."
    )
    parser.add_argument(
        "files_root",
        nargs="?",
        default="/home/fstrada/physionet.org/codig/af_results/files",
        help="Carpeta files de MIMIC-IV-ECG",
    )
    args = parser.parse_args()

    root = Path(args.files_root).expanduser()
    if not root.is_dir():
        raise SystemExit(f"No existe la carpeta: {root}")

    patients = {}
    studies_by_patient = Counter()
    headers_by_patient = Counter()

    for path in root.rglob("*"):
        if not path.is_dir() or not SUBJECT_ID.fullmatch(path.name):
            continue
        patient = path.name.lower()
        patients[patient] = path
        studies_by_patient[patient] = sum(
            1 for child in path.rglob("*") if child.is_dir() and STUDY_ID.fullmatch(child.name)
        )
        headers_by_patient[patient] = sum(
            1 for child in path.rglob("*") if child.name.lower().endswith((".hea", ".hea.gz"))
        )

    print(f"Pacientes únicos: {len(patients)}")
    print(f"Estudios (carpetas s<study_id>): {sum(studies_by_patient.values())}")
    print(f"Encabezados (.hea/.hea.gz): {sum(headers_by_patient.values())}")

    if patients:
        print("\nEstudios por paciente:")
        for patient in sorted(patients):
            print(f"{patient}\t{studies_by_patient[patient]}")
    else:
        print("No se encontraron carpetas con formato p<subject_id>.")
        print("Revisá la ruta y la estructura con: find <ruta> -maxdepth 4 -type f | head")


if __name__ == "__main__":
    main()