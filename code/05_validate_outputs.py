"""Validate release completeness and optionally compare recomputed numerical baselines.

Reference tables are used only here, after calculation; they never supply a plot
or table value. A complete release requires fresh Python and R computations.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image
from study_io import REPO, dump, sha256, load_inputs, verify_generated, run_python

TABLES = ['Table_1', 'Table_S1', 'Table_S2A', 'Table_S2B', 'Table_S2C',
          'Table_S3A', 'Table_S3B', 'Table_S3C', 'Table_S3D', 'Table_S3D_dispersion',
          'Table_S4', 'Table_S5A', 'Table_S5B', 'Table_S5C', 'Table_S5D', 'Table_S6',
          'Table_S7A', 'Table_S7B', 'Table_S7_stage_tests', 'Table_S8A', 'Table_S8B',
          'Table_S8C', 'Table_S8D', 'Table_S8E', 'Table_S8F', 'Table_S9']


def validate(run, inputs=None):
    analysis = verify_generated(run / 'source_data')
    tables = json.loads((run / 'regenerated_tables/table_manifest.json').read_text())
    if tables['status'] != 'PASS' or tables['uncomputed']:
        raise ValueError('Incomplete table calculation cannot pass release validation')
    if {x['id'] for x in tables['tables']} != set(TABLES):
        raise ValueError('Table inventory differs from the complete manuscript/supplement registry')
    for entry in tables['tables']:
        if sha256(run / 'regenerated_tables' / entry['file']) != entry['sha256']:
            raise ValueError('Changed table: ' + entry['id'])
    figures = json.loads((run / 'regenerated_figures/figure_manifest.json').read_text())
    if figures['analysis_manifest_sha256'] != sha256(run / 'analysis_manifest.json'):
        raise ValueError('Figures belong to a different calculation')
    if len(figures['outputs']) != 16: raise ValueError('Missing figure formats')
    for entry in figures['outputs']:
        path = run / 'regenerated_figures' / entry['file']
        if sha256(path) != entry['sha256']: raise ValueError('Changed figure: ' + path.name)
        if path.suffix == '.png':
            with Image.open(path) as im:
                if min(im.info.get('dpi', (0, 0))) < 599: raise ValueError('PNG resolution below 600 dpi')
    full = json.loads((run / 'full_tables_manifest.json').read_text())
    if full['status'] != 'PASS': raise ValueError('Full model calculation is incomplete')
    for entry in full['outputs']:
        if sha256(run / entry['path']) != entry['sha256']: raise ValueError('Changed model output')
    r = json.loads((run / 'gene_models/validation/validation_summary.json').read_text())
    if r['status'] != 'PASS': raise ValueError('Independent R validation requires review')
    run_python(REPO / 'code/verify_panel_summaries.py', '--run', run)
    report = dict(status='PASS', figures=8, numerical_table_sections=len(tables['tables']),
                  samples=analysis['samples'], independent_plots=analysis['profiles'],
                  R_gene_validation=r, baseline_comparisons=[])
    if inputs:
        paths = load_inputs(inputs)
        for variant in ['primary','fractional','reference56','both_mates','supported_fractional']:
            name = variant + '_normalized.tsv'
            a = pd.read_csv(run / 'source_data' / name, sep='\t', index_col=0)
            b = pd.read_csv(paths['panel'] / name, sep='\t', index_col=0)
            if set(a.index) != set(b.index) or set(a.columns) != set(b.columns):
                raise ValueError('Normalized matrix identity differs')
            b = b.loc[a.index, a.columns]
            np.testing.assert_allclose(a, b, atol=1e-8, rtol=1e-8, err_msg=name)
            report['baseline_comparisons'].append(dict(file=name, cells=int(a.size), max_absolute_error=float(np.abs(a-b).max().max())))
        for path in sorted((run / 'gene_models/models').glob('*_all_results.tsv.gz')):
            a = pd.read_csv(path, sep='\t'); b = pd.read_csv(paths['genes'] / 'models' / path.name, sep='\t')
            keys = ['gene_numeric_id','family','depth_cm']
            a = a.set_index(keys).sort_index(); b = b.set_index(keys).sort_index()
            pd.testing.assert_index_equal(a.index,b.index)
            numeric = a.select_dtypes(include=np.number).columns.intersection(b.select_dtypes(include=np.number).columns)
            for column in numeric:
                np.testing.assert_allclose(a[column], b[column], rtol=1e-9, atol=1e-10, equal_nan=True, err_msg=path.name+': '+column)
            for column in ['usable', 'singular']: pd.testing.assert_series_equal(a[column], b[column])
            report['baseline_comparisons'].append(dict(file=path.name, rows=len(a), numeric_columns=list(numeric), status='PASS'))
    dump(report, run / 'release_validation.json')
    print('PASS: eight figures and all numerical table sections; no manuscript text used as input.')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run', type=Path, required=True)
    p.add_argument('--inputs', type=Path, help='Optional original numerical baselines for independent comparison')
    a = p.parse_args(); validate(a.run.resolve(), a.inputs)
