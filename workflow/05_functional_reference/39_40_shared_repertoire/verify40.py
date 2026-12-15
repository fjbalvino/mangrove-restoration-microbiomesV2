"""Independent regression checks against module 37 and direct stage means."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
from scipy.stats import spearmanr

a,b,previous = map(Path,sys.argv[1:])
d = pd.read_csv(b/'distances.csv').set_index('sample_id')
ref = pd.read_csv(previous/'01_distancias.csv').set_index('muestra')
tests = pd.read_csv(b/'tests.csv').set_index(['test','layer'])
features = pd.read_csv(b/'inventario.csv')
assert d.shape[0]==42 and d.index.is_unique and len(tests)==18
for db, n, count in [('KO',1647,662),('PFAM',1620,773)]:
    x = features[(features.capa==db)&features.nucleo]
    assert len(x)==n and (x.q_BH<=.05).sum()==count
    np.testing.assert_allclose(d[db+'_all'],ref.loc[d.index,'Pfam' if db=='PFAM' else db],rtol=1e-9)
    check = pd.read_csv(b/'proximidad.csv')
    for subset, tag in [('all','todos'),('core','nucleo'),('other','fuera_nucleo')]:
        key = db+'_'+subset
        g = d.groupby(['locality','depth_cm','estadio'])[key].mean().unstack()
        ratios = 100*(1-g.A/g.D)
        source = check[(check.capa==db)&(check.grupo==tag)].set_index(['sitio','cm'])
        np.testing.assert_allclose(ratios,source.reduccion_pct_recentrada.reindex(ratios.index),atol=1e-9)
        by_depth = ((g.I+g.A-g.D-g.E)/2).groupby(level=1).mean()
        rho = np.mean([spearmanr(t.estadio.map(dict(D=0,E=1,I=2,A=3)),-t[key]).statistic
                       for _,t in d.groupby(['locality','depth_cm'])])
        np.testing.assert_allclose(tests.xs(key,level=1).loc[
            ['40cm','40-minus-shallow','ordinal'],'estimate'],
            [by_depth[40],by_depth[40]-by_depth.loc[[5,20]].mean(),rho],atol=1e-10)
assert tests.loc[('40cm','KO_all'),'extreme']==36880
assert tests.p_holm.ge(tests.p).all()
for name in ['control','sin_localidad']:
    table = pd.read_csv(b/(name+'.csv'))
    assert len(table)==270 and np.isfinite(table.reduccion_pct).all()
print('Verified all 42 distances per layer, 18 estimands, core overlaps and threshold checks.')
