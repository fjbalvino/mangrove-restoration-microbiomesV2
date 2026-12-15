"""Project the checked inputs and analysis 38 results without reserialising numbers."""
import csv
import hashlib
import shutil
from pathlib import Path


def project(sources, stage38, target):
    with Path(__file__).with_name("trazabilidad.tsv").open() as manifest:
        for row in csv.DictReader(manifest, delimiter="\t"):
            dest = target / row['archivo']
            dest.parent.mkdir(parents=True, exist_ok=True)
            src = sources[dest.name] if dest.parent.name == '37' else stage38 / dest.name
            if hashlib.sha256(src.read_bytes()).hexdigest() != row['SHA256_origen']:
                raise ValueError(f"Unexpected input {src.name}")
            cols = row['columnas_incluidas']
            if cols == 'todas':
                shutil.copyfile(src, dest)
            else:
                with src.open(newline='') as stream, dest.open('x', newline='') as out:
                    writer = csv.DictWriter(out, cols.split(), extrasaction='ignore', lineterminator='\n')
                    writer.writeheader()
                    writer.writerows(csv.DictReader(stream))
            if hashlib.sha256(dest.read_bytes()).hexdigest() != row['SHA256_paquete']:
                raise ValueError(f"Projection mismatch {dest.name}")
