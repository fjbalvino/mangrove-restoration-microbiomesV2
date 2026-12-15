"""Check an output directory against independent identities and the upstream 40B table."""
from pathlib import Path
import sys
import json
import numpy as np
import pandas as pd
from hashlib import sha256

if not __debug__:
    raise RuntimeError('Run without -O')
out = Path(sys.argv[1])
manifest = json.loads((out/'manifest.json').read_text())
assert manifest['script'] == sha256(Path(__file__).with_name('40A2_core.py').read_bytes()).hexdigest()
for name, expected in manifest['outputs'].items():
    assert sha256((out/name).read_bytes()).hexdigest() == expected

def read(key):
    return pd.read_csv(out/(key+'.tsv'), sep='\t', keep_default_na=False)

features = read('features')
assert not features.duplicated(['layer','id']).any()
assert len(features) == 14992
if len(sys.argv) > 2:
    old = pd.read_csv(sys.argv[2], sep='\t', keep_default_na=False)
    old = old.drop_duplicates(['capa','id']).set_index(['capa','id'])
    assert len(old) == len(features)
    actual = features.set_index(['layer','id']).share_pct
    np.testing.assert_allclose(actual, old.share_pct.loc[actual.index], atol=1e-10)
for layer, counts in [('KO',[985,662,2061,4094]),('PFAM',[847,773,2031,3539])]:
    f = features.query('layer == @layer').set_index('id')
    g = read('groups').query('layer == @layer').set_index('group')
    assert g.n.tolist() == counts
    assert f.groupby('group').size().tolist() == counts
    np.testing.assert_allclose(g.filter(regex='_pct$').sum(),100)
    np.testing.assert_allclose(g.locality_pct, f.groupby('group').share_pct.sum())
    grid = read('grid').query('layer == @layer')
    assert len(grid) == 15 and not grid.duplicated(['threshold_pct','offset']).any()
    for _, z in grid.groupby('offset'):
        assert z.n.is_monotonic_decreasing and z.locality_pct.is_monotonic_decreasing
    main = grid.query('offset == 1 and threshold_pct == 0.01').iloc[0]
    np.testing.assert_allclose(g.locality_pct.iloc[:2].sum(),main.locality_pct)
    assert read('omissions').query('layer == @layer').samples.value_counts().to_dict()=={48:17,42:1}
    summaries = read('matched').query('layer == @layer')
    assert len(summaries) == 4
    for s in summaries.itertuples():
        p = read('pairs')
        p = p[(p.layer == layer) & (p.match_variability == s.match_variability)
              & (p.caliper_log2 == s.caliper_log2)]
        assert p.core_id.is_unique and p.other_id.is_unique and len(p) == s.pairs
        a, b = f.loc[p.core_id], f.loc[p.other_id]
        assert a.group.isin(['I','II']).all() and b.group.isin(['III','IV']).all()
        np.testing.assert_array_equal(a.prevalence, b.prevalence)
        for col in ['log2_mean_relative'] + (['log2_residual_rms'] if s.match_variability else []):
            assert abs(a[col].values-b[col].values).max() <= s.caliper_log2
        np.testing.assert_allclose(a.locality_ss.sum()/b.locality_ss.sum(), s.ss_ratio)
print('40A.2 checks passed')
