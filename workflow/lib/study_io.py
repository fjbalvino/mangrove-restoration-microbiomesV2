"""Input validation and provenance shared by the numerical workflow."""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
LIB = REPO / 'workflow/lib'
WORKFLOW = REPO / 'workflow'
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


def composition_mask(rpk, counts, minimum_occurrence=26):
    """Composition eligibility; exact range avoids roundoff variance in constants."""
    if not rpk.index.equals(counts.index) or not rpk.columns.equals(counts.columns):
        raise ValueError('Different RPK/count feature or sample order')
    variable = np.ptp(np.log1p(rpk.to_numpy()), axis=1) > 0
    return rpk.gt(0).sum(axis=1).ge(minimum_occurrence) & counts.sum(axis=1).ge(10) & variable


def load_inputs(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text())
    if config.get('schema') != 'study-data-v1':
        raise ValueError('Expected study-data-v1 input configuration')
    paths = {k: (path.parent / v).resolve() for k,v in config['paths'].items()}
    for key,p in paths.items():
        if not p.exists(): raise FileNotFoundError(f'{key}: {p}')
    return paths


def run_python(script, *args, log=None):
    cmd = [sys.executable, str(script), *map(str,args)]
    if log:
        with Path(log).open('w') as stream:
            subprocess.run(cmd, stdout=stream, stderr=subprocess.STDOUT, check=True)
    else:
        subprocess.run(cmd, check=True)


def verify_generated(data):
    """Require numerical outputs; no previous release or manuscript is read."""
    data = Path(data)
    if not (data/'sample_design.tsv').is_file():
        raise FileNotFoundError('Run the analyses before rendering figures or tables')
    return {'status': 'COMPUTED'}
