#!/usr/bin/env python3
"""Reproducir los contrastes locales 35–38 y la figura de síntesis sin acceso a red."""
import argparse
from contextlib import nullcontext
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
SCRIPTS = {
    35: '35_respuestas_locales.py',
    36: '36_ambiente_respuestas.py',
    37: '37_convergencia_integrada.py',
    38: '38_procesos_locales.py',
}


def fingerprint(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def stage_private_files(root, scratch):
    """Read only allowlisted members. Never import code from a data package."""
    inputs = json.loads((HERE / 'inputs.json').read_text(encoding='utf-8'))
    sources = {}
    for stage, entries in inputs.items():
        archive = root / f'{stage}_Analisis_reproducible.zip'
        source = ZipFile(archive) if archive.is_file() else nullcontext(None)
        with source as package:
            for relative, expected in entries.items():
                dest = scratch / relative
                dest.parent.mkdir(exist_ok=True, parents=True)
                reader = package.open(relative) if package else (root / relative).open('rb')
                with reader as stream, dest.open('xb') as copy:
                    shutil.copyfileobj(stream, copy)
                if fingerprint(dest) != expected:
                    raise ValueError('SHA-256 diferente del original en ' + relative)
                # Only the two identical metadata files share a basename.
                if dest.name in sources and fingerprint(sources[dest.name]) != expected:
                    raise ValueError('Entrada ambigua: ' + dest.name)
                sources[dest.name] = dest
    print('Entradas verificadas por SHA-256:', sum(map(len, inputs.values())), flush=True)
    return sources


def inputs_for(stage, scratch, sources, previous):
    """Bind raw inputs and only the immediately preceding run of the pipeline."""
    folder = scratch / f'in_{stage}'
    folder.mkdir()
    for line in (HERE / str(stage) / 'huellas.sha256').read_text().splitlines():
        _, name = line.split(maxsplit=1)
        src = sources.get(name, previous / name)
        if not src.is_file():
            raise FileNotFoundError(f'Falta la entrada {name} para {stage}')
        shutil.copyfile(src, folder / name)
    return folder


def execute(script, out, *args):
    """Each command runs in a separate process using this Python installation."""
    print('Ejecutando', script, flush=True)
    with (out / f'{Path(script).stem}.log').open('x', encoding='utf-8') as log:
        subprocess.run([sys.executable, '-B', str(HERE / script), *map(str, args)],
                       stdout=log, stderr=subprocess.STDOUT, check=True)
        print('OK', file=log)


def run(scratch, sources, out):
    out.mkdir(parents=True, exist_ok=False)
    os.environ['MPLCONFIGDIR'] = str(scratch / 'mpl')
    rows = {}
    execute('35/pruebas35.py', out, '-v')
    for stage, filename in SCRIPTS.items():
        if stage == 35:
            opts = ['--mags', scratch/'entradas/31', '--kaiju', scratch/'entradas/32']
        else:
            opts = ['--insumos', inputs_for(stage, scratch, sources, rows[stage-1])]
        execute(f'{stage}/{filename}', out, *opts, '--raiz', out)
        folders = [p for p in out.glob(f'{stage}_*') if p.is_dir()]
        if len(folders) != 1 or not (folders[0] / 'control.json').is_file():
            raise RuntimeError(f'Falta la salida de {filename}')
        result = rows[stage] = folders[0]
        if stage == 37:
            for name in ('control_pares37', 'diagnostico37'):
                execute(f'37/{name}.py', out, result, *opts)
        if stage != 35:
            execute(f'{stage}/pruebas{stage}.py', out, result)
    execute('figura.py', out, '--a37', rows[37], '--a38', rows[38], '--out', out / 'figura')
    files = sorted(p for folder in [*rows.values(), out/'figura'] for p in folder.iterdir()
                   if p.is_file() and p.name != 'control.json')
    hashes = {str(p.relative_to(out)): fingerprint(p) for p in files}
    if sum(p.name.endswith(('.csv', '.csv.gz', '.npz')) for p in files) != 81:
        raise RuntimeError('Inventario de salidas numéricas incompleto')
    for extension in ('png', 'pdf'):
        if f'figura/Conserved_reference.{extension}' not in hashes:
            raise RuntimeError(f'Falta la figura en {extension}')
    report = {
        'status': 'complete',
        'python': platform.python_version(),
        'inputs_manifest_sha256': fingerprint(HERE/'inputs.json'),
        'stages': {str(n): p.name for n, p in rows.items()},
        'output_sha256': hashes,
    }
    (out / 'run_summary.json').write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
    print('Comprobaciones superadas. Resultados en', out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, required=True, help='Carpeta con ZIP o entradas extraídas')
    parser.add_argument('--out', type=Path, help='Directorio de salida nuevo')
    parser.add_argument('--check-inputs', action='store_true', help='Solo validar las entradas')
    args = parser.parse_args()
    if not __debug__:
        parser.error('Ejecute Python sin optimización (-O)')
    if not args.inputs.is_dir():
        parser.error('Se necesita un directorio de entradas')
    parent = None
    if not args.check_inputs:
        if not args.out:
            parser.error('Indique --out para la corrida completa')
        if args.out.exists():
            parser.error('La salida ya existe. Elija una carpeta nueva')
        parent = args.out.resolve().parent
        parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix='contrastes_', dir=parent) as tmp:
        sources = stage_private_files(args.inputs, Path(tmp))
        if not args.check_inputs:
            try:
                run(Path(tmp), sources, args.out.resolve())
            except subprocess.CalledProcessError as error:
                log = args.out / (Path(error.cmd[2]).stem + '.log')
                print(f'Falló {error.cmd[2]}. Revisar {log}', file=sys.stderr)
                raise SystemExit(error.returncode) from error


if __name__ == '__main__':
    main()
