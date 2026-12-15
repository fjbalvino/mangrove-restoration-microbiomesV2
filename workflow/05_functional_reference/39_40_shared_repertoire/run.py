"""Build 39–40 from verified 35–38 inputs and the matching run of 38."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from datetime import datetime
from zoneinfo import ZoneInfo
from prepare import project

HERE = Path(__file__).resolve().parent
PREV = HERE.parent / '35_38_local_synthesis'
sys.path.insert(0, str(PREV))
from run_all import stage_private_files, fingerprint


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('inputs', 'previous', 'out'):
        parser.add_argument('--'+key, required=True, type=Path)
    args = parser.parse_args()
    if not __debug__ or sys.version_info < (3, 11):
        parser.error('Use Python 3.12 without optimisation')
    prev = args.previous.resolve()
    report = json.loads((prev/'run_summary.json').read_text())
    if (report['status'] != 'complete' or
            report['inputs_manifest_sha256'] != fingerprint(PREV/'inputs.json')):
        parser.error('Use a completed 35–38 run from this release')
    stage38 = prev / report['stages']['38']
    for name, sha in report['output_sha256'].items():
        if fingerprint(prev/name) != sha:
            raise ValueError(f'Changed 35–38 product: {name}')
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    stamp = datetime.now(ZoneInfo('America/Mexico_City')).strftime('%Y%m%d_%H%M%S')
    a = root / ('39_caracterizacion_local_'+stamp)
    b = root / ('40_repertorio_compartido_'+stamp)
    b.mkdir()
    for key in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:
        os.environ[key] = '1'
    os.environ['MPLBACKEND'] = 'Agg'

    def run(script, *opts):
        subprocess.run([sys.executable, '-B', HERE/script, *opts], check=True)

    with TemporaryDirectory(dir=root) as tmp:
        tmp = Path(tmp)
        sources = stage_private_files(args.inputs, tmp/'raw')
        project(sources, stage38, tmp)
        inputs = tmp/'insumos'/'37'
        for folder, scripts in [
            ('global', ['39_composicion.py','verificar39.py']),
            ('codigo', ['39_perfiles.py','verificar_perfiles.py'])
        ]:
            flags = ['--inputs', inputs, '--out', a/('global' if folder=='global' else 'resultados')]
            if folder == 'codigo':
                flags += ['--a38', tmp/'insumos'/'38']
            for script in scripts:
                run(Path(folder)/script, *flags)
        run('40_core.py', a, inputs, stage38, b)
        run('40_tests.py', a, inputs, b)
        run('verify40.py', a, b, prev/report['stages']['37'])
        run('figures.py', a, b)
    outputs = {str(p.relative_to(root)): fingerprint(p) for p in sorted(root.rglob('*')) if p.is_file()}
    (root/'run_summary.json').write_text(json.dumps(dict(status='complete', python=sys.version,
        previous_sha256=fingerprint(prev/'run_summary.json'), output_sha256=outputs), indent=2)+'\n')


if __name__ == '__main__':
    main()
