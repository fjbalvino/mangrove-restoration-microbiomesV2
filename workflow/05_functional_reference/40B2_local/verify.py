"""Regression checks and independent recalc of the main 40B.2 comparisons."""
import json,sys
from pathlib import Path
from hashlib import sha256
import numpy as np
import pandas as pd

if not __debug__:
    raise RuntimeError('Run without -O')
out=Path(sys.argv[1])
manifest=json.loads((out/'manifest.json').read_text())
assert manifest['script']==sha256(Path(__file__).with_name('40B2_local.py').read_bytes()).hexdigest()
for name,value in manifest['outputs'].items():
    assert sha256((out/name).read_bytes()).hexdigest()==value

def read(name):
    return pd.read_csv(out/(name+'.tsv'),sep='\t',keep_default_na=False)

key=['layer','id']
d=read('catalogue').set_index(key)
c=read('cells').set_index(key).loc[d.index]
v=read('vertical').set_index(key).loc[d.index]
assert d.index.is_unique and c.shape==(14992,15) and v.shape==(14992,17)
assert np.array_equal(c.eq(d.top_site,axis=0).sum(axis=1),d.winning_cells)
assert np.array_equal(d.filter(regex='^detections_').sum(axis=1),d.prevalence)
assert (d.positive_wins<=d.positive_cells).all()
assert (d[d.prevalence==51].positive_wins==d[d.prevalence==51].winning_cells).all()
for layer,expected in [('KO',(2061,1739)),('PFAM',(2031,1795))]:
    a=d.loc[layer]
    np.testing.assert_allclose(a.share_pct.sum(),100)
    b=a[a.group=='III']
    assert (len(b),sum(b.prevalence==51))==expected
assert sum(d.primary!='')==437
assert len(read('environment'))==91 and d.environment_hit.sum()==88
assert read('components').groupby('kind').set_id.nunique().to_dict()=={'rule':90,'example':8,'panel':17}
assert len(read('evidence'))==270
for k in ('K00404','K00405','K00406','K17218'):
    assert c.loc[('KO',k)].equals(c.loc[('KO','K17218')])
    assert (c.loc[('KO',k)]=='Tuxpan').sum()==13
for k in ('K17218','K19713','K04561','K02305'):
    z=v.loc[('KO',k)].filter(regex='^TX')
    assert len(z)==5 and z['TX1']<0 and (z.drop('TX1')>0).all()
for k in ('K08093','K08094'):
    row=d.loc[('KO',k)]
    assert row.top_site=='Carmen' and row.primary=='Cozumel'
print('40B.2 verified')
