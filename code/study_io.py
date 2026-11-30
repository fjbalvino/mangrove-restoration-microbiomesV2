"""Input validation and provenance shared by the numerical workflow."""
import hashlib
import json
import subprocess
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
ECO = REPO / 'vendor/Ecologia_de_la_restauracion/scripts'
OLD = REPO / 'vendor/mangrove-restoration-microbiomes/workflow'
STAGES = ['Degraded', 'Early restoration', 'Intermediate restoration',
          'Advanced restoration', 'Conserved']
SITES = ['Carmen', 'Cozumel', 'Tuxpan']
DEPTHS = [5, 20, 40]


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(4 * 1024**2), b''):
            h.update(block)
    return h.hexdigest()


def extract(archive, destination):
    destination = Path(destination).resolve()
    with zipfile.ZipFile(archive) as z:
        for info in z.infolist():
            target = (destination / info.filename).resolve()
            if not target.is_relative_to(destination) or (info.external_attr >> 16) & 0o170000 == 0o120000:
                raise ValueError(f'Unsafe ZIP member: {info.filename}')
        z.extractall(destination)


def dump(value, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + '\n')


def write(table, path, index=False):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(path, sep='\t', index=index)


def cohort(path):
    m = pd.read_csv(path).set_index('sample_id')
    if not m.index.is_unique or len(m) != 51:
        raise ValueError('Expected 51 distinct canonical samples')
    m['profile_id'] = m.index.str.rsplit('_', n=1).str[0]
    m = m.sort_values(['locality', 'profile_id', 'depth_cm'])
    groups = m.groupby('profile_id', sort=False)
    if len(groups) != 17 or groups.depth_cm.apply(list).tolist() != [DEPTHS] * 17:
        raise ValueError('Expected 17 complete paired 5/20/40 cm profiles')
    if not groups[['locality', 'restoration4']].nunique().eq(1).all().all():
        raise ValueError('Locality/stage changes within a plot')
    if not groups.lat_block.nunique().eq(1).all() or m[['profile_id','lat_block']].drop_duplicates().lat_block.nunique() != 17:
        raise ValueError('Profile and lat_block identifiers disagree')
    return m


def matrix(path, samples):
    a = pd.read_csv(path, sep='\t', index_col=0)
    if not a.index.is_unique or not a.columns.is_unique or set(a.columns) != set(samples):
        raise ValueError(f'Nonunique or incompatible matrix IDs: {path}')
    a = a.loc[:, samples]
    if not np.isfinite(a.to_numpy()).all() or (a.to_numpy() < 0).any():
        raise ValueError(f'Invalid abundances: {path}')
    return a


def load_inputs(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text())
    for entry in config['files']:
        p = path.parent / entry['path']
        if not p.is_file() or sha256(p) != entry['sha256']:
            raise ValueError(f'Missing or changed analytical input: {p}')
    return {k: (path.parent / v).resolve() for k,v in config['paths'].items()}


def run_python(script, *args, log=None):
    cmd = [sys.executable, str(script), *map(str,args)]
    if log:
        with Path(log).open('w') as stream:
            subprocess.run(cmd, stdout=stream, stderr=subprocess.STDOUT, check=True)
    else:
        subprocess.run(cmd, check=True)


def verify_generated(data):
    """Rendering fails after any numerical input is edited or replaced."""
    data = Path(data)
    report = json.loads((data.parent/'analysis_manifest.json').read_text())
    if report['status'] != 'PASS' or report['schema'] != 'computed-figure-data-v1':
        raise ValueError('A completed numerical calculation is required before rendering')
    for entry in report['outputs']:
        if sha256(data.parent/entry['path']) != entry['sha256']:
            raise ValueError(f'Computed data changed: {entry["path"]}')
    return report
