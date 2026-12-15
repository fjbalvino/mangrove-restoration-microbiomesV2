"""Controles independientes y pruebas pequeñas. python pruebas36.py RUTA_RESULTADOS"""
from importlib import import_module
import sys
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import spearmanr

a=import_module('36_ambiente_respuestas')
out=Path(sys.argv[1])
def get(i):
    return pd.read_csv(next(out.glob(i+'_*')))
def check():
    # Two crosses have different net balances.
    r=a.panel_stats(np.array([-.5,3.,-.25,1.]),np.array([1.5,-1.,-.1,.7]))
    assert (r['n_convergen'],r['n_divergen'],r['n_sobrepasan'],r['n_descendentes'])==(3,1,1,1)
    w=a.panel_stats(np.array([-1.,.95,-3.,1.]),np.array([1.,-1.,.8,-2.]),margin=2)
    assert w['n_sobrepasan']==w['n_descendentes']==1
    assert a.panel_stats(np.array([1.]),np.array([0.]))['n_sobrepasan']==0
    assert np.isnan(a.panel_stats(np.array([]),np.array([]))['convergencia'])
    np.testing.assert_allclose(a.holm(np.array([.04,.001,.03])),[.06,.003,.06])
    m=get('01')
    # Manual checks of the matched reference using metadata-defined depths.
    assert m.groupby('perfil').cm.apply(lambda v: sorted(v) == [5, 20, 40]).all()
    assert np.all(m[m.estadio.eq('C')][['Kaiju','MAG']].values==0)
    z=get('07')
    test=get('08')
    for row in test.itertuples():
        rho=np.mean([spearmanr(g[row.variable],g[row.respuesta]).statistic for _,g in z.groupby(a.CELL)])
        assert abs(rho-row.rho_media)<1e-10
    assert test.p_holm.min()>.05 and len(test)==25
    alt=get('05')
    new=alt.query('estadio=="A" and escenario=="base"').pivot(index=['sitio','cm'],columns='catalogo',values='ganancia')
    assert (new.gt(0).sum(1).value_counts().to_dict()=={0:5,1:2,2:2})
    # Compare the detailed export with the profile graph inputs.
    x=get('14')
    assert len(x)==13375 and len(x[a.KEY].drop_duplicates())==2320
    cases=get('16')
    assert len(cases)==202 and cases.cruce_margen_2x.sum()==6
    print('OK. Clases, márgenes, ajuste Holm, 25 correlaciones, referencias, distancias y tablas verificadas.')
if __name__=='__main__':
    check()
