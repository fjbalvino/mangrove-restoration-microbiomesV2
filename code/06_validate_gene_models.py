"""Validate refitted Python models independently in R using a fixed audit sample."""
import argparse
import shutil
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from study_io import OLD, load_inputs, run_python, dump, sha256


def validate(inputs, run):
    paths = load_inputs(inputs)
    model = run / 'gene_models'
    if not (model / 'models/MHI_local_common.npz').exists():
        raise ValueError('Independent validation requires refitted models; omit --use-existing-models')
    target = model / 'validation'
    target.mkdir(exist_ok=False)
    source = paths['genes'] / 'validation'
    selections = ['selected_validation_models.csv', 'stable_refits.csv']
    for name in selections:
        shutil.copyfile(source / name, target / name)
    selected = pd.read_csv(target / selections[0])
    indexes = np.sort(selected.feature_index.unique())
    raw = np.load(model / 'prepared/selected_CLR.npy', mmap_mode='r')[indexes]
    responses = (raw - raw.mean(axis=1, keepdims=True)) / raw.std(axis=1, ddof=1)[:, None]
    table = pd.DataFrame(responses, columns=pd.read_csv(model / 'prepared/metadata.csv').sample_id)
    table.insert(0, 'feature_index', indexes)
    table.to_csv(target / 'responses.csv', index=False)
    upstream = OLD / '06_gene_associations/read_based/r_validation'
    for name in ['compare.py', 'finalize_validation.py']:
        shutil.copyfile(upstream / name, target / name)
    with (run / 'logs/gene_R_validation.log').open('w') as log:
        subprocess.run(['Rscript', str(upstream / 'validate_lmer.R'), str(model)], check=True, stdout=log, stderr=subprocess.STDOUT)
    run_python(target / 'compare.py', log=run / 'logs/gene_R_compare.log')
    # R versions can expose additional finite-difference boundary cases.
    # Keep the original tolerance and independently refit every flagged model.
    comparison = pd.read_csv(target / 'R_python_comparison.tsv', sep='\t')
    keys = ['axis', 'feature_index', 'model']
    flagged = comparison[(comparison.quantity.eq('df') & comparison.abs_diff.ge(.001)) |
                         (comparison.quantity.eq('p') & comparison.abs_diff.ge(1e-6))][keys]
    fixed = pd.read_csv(target / 'stable_refits.csv')
    pd.concat([fixed, flagged], ignore_index=True).drop_duplicates(keys).to_csv(target / 'stable_refits.csv', index=False)
    with (run / 'logs/gene_R_stable.log').open('w') as log:
        subprocess.run(['Rscript', str(upstream / 'stable_R_derivatives.R'), str(model)], check=True, stdout=log, stderr=subprocess.STDOUT)
    run_python(target / 'finalize_validation.py', log=run / 'logs/gene_R_finalize.log')
    dump(dict(status='PASS', selection_inputs=[dict(file=name, sha256=sha256(source / name)) for name in selections],
              response_source='selected_CLR.npy; row centering and sample SD',
              summary_sha256=sha256(target / 'validation_summary.json')),
         run / 'gene_R_validation_manifest.json')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs', type=Path, required=True)
    p.add_argument('--run', type=Path, required=True)
    a = p.parse_args()
    validate(a.inputs.resolve(), a.run.resolve())
