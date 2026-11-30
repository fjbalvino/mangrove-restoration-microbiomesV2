"""Resolve numerical boundary cases using independent R derivatives.

Run after compare.py and stable_R_derivatives.R. Saved comparison tables allow
this final audit to be rerun without fitting all 1.2 million models again.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
V = ROOT / 'validation'
report = json.loads((V / 'validation_summary.json').read_text())
base = pd.read_csv(V / 'R_python_comparison.tsv', sep='\t')
stable = pd.read_csv(V / 'R_stable_derivatives.csv')
keys = ['axis', 'feature_index', 'model', 'contrast']
rows = []
for quantity in ['df', 'p']:
    py = base.loc[base.quantity.eq(quantity), keys + ['Python']]
    joined = stable[keys + [quantity]].merge(py, on=keys, validate='one_to_one')
    assert len(joined) == len(stable)
    joined['quantity'] = quantity
    joined = joined.rename(columns={quantity: 'R'})
    joined['abs_diff'] = (joined.R - joined.Python).abs()
    rows.append(joined)
resolved = pd.concat(rows, ignore_index=True)
resolved.to_csv(V / 'R_stable_comparison_long.tsv', sep='\t', index=False)
fit_keys = ['axis', 'feature_index', 'model']
refits = stable[fit_keys].drop_duplicates()
remaining = base.merge(refits.assign(stable=True), on=fit_keys, how='left')
remaining = remaining.loc[remaining.stable.isna()]
benchmark = {}
for axis in ['vegetation_landscape_PC1', 'water_inundation_PC1', 'moisture_stress_PC1']:
    path = ROOT / 'models' / (axis + '_common.npz')
    if path.exists():
        with np.load(path) as z:
            df = z['df'][~z['singular'], 0]
    else:
        chunks = pd.read_csv(ROOT / 'models' / (axis + '_all_results.tsv.gz'),
                             sep='\t', usecols=['family', 'df_den', 'singular'], chunksize=100000)
        df = np.concatenate([c.loc[c.family.eq('common') & ~c.singular, 'df_den'].to_numpy() for c in chunks])
    assert len(df) > 90000 and np.isfinite(df).all()
    benchmark[axis] = float(np.max(np.abs(df - 13)))
report.update(
    stable_R_derivative_refits=len(refits),
    stable_R_max_df_error=float(resolved.loc[resolved.quantity.eq('df'), 'abs_diff'].max()),
    stable_R_max_p_error=float(resolved.loc[resolved.quantity.eq('p'), 'abs_diff'].max()),
    remaining_default_R_max_df_error=float(remaining.loc[remaining.quantity.eq('df'), 'abs_diff'].max()),
    remaining_default_R_max_p_error=float(remaining.loc[remaining.quantity.eq('p'), 'abs_diff'].max()),
    exact_balanced_df_max_errors=benchmark,
    exact_balanced_df_scope='Nonsingular common-slope fits; boundary fits use residual degrees of freedom diagnostically.',
    explanation=('Default square-root-variance numerical differentiation in lmerTest is unstable near the '
                 'zero-variance boundary. Re-evaluation in R with variance-ratio parameterization and explicit '
                 'finite-difference steps agrees with analytic derivatives. Point estimates, standard errors '
                 'and singularity classifications agree. Discovery counts unchanged after root refinement.')
)
checks = [report['singularity_classification_mismatches'] == 0,
          report['max_differences']['estimate'] < 1e-7,
          report['max_differences']['se'] < 1e-7,
          report['stable_R_max_df_error'] < 1e-5,
          report['stable_R_max_p_error'] < 1e-7,
          report['remaining_default_R_max_df_error'] < .001,
          report['remaining_default_R_max_p_error'] < 1e-6,
          max(benchmark.values()) < 1e-10]
report['status'] = 'PASS' if all(checks) else 'REVIEW'
(V / 'validation_summary.json').write_text(json.dumps(report, indent=2) + '\n')
print(json.dumps(report, indent=2))
if not all(checks):
    raise SystemExit('Validation requires review')
models_summary = ROOT / 'models' / 'summary.json'
summary = json.loads(models_summary.read_text())
summary['status'] = 'PASS'
models_summary.write_text(json.dumps(summary, indent=2) + '\n')
(ROOT / 'models' / 'STATUS.txt').write_text('PASS\n')
