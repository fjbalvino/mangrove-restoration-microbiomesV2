"""Reconstruct field measurements, means and PCA from the source workbook.

Column selections and unit conversions follow the field workbook.
No values are obtained from a manuscript, image, or reported summary.
"""
import sys as _sys
from pathlib import Path as _Path
_repo = next(p for p in _Path(__file__).resolve().parents if (p/'workflow/lib').is_dir())
_sys.path[:0] = [str(_repo/'workflow/lib')] + [str(p) for p in (_repo/'workflow').iterdir() if p.is_dir()]
import numpy as np
import pandas as pd
from study_io import write

VARIABLES=['temperature','salinity','pH','redox','nitrite_N','nitrate_N',
           'ammoniacal_N','phosphate','sulfide']


def calculate(field, meta, out):
    book=field/'datos/Bacterias_Fisicos_y_nutrientes.xlsx'
    p=pd.read_excel(book,sheet_name='Fisicoquimicos')
    n=pd.read_excel(book,sheet_name='Nutrientes')
    if p.shape!=(228,17) or n.shape!=(171,40):
        raise ValueError('Field workbook dimensions differ from the documented input')
    p.columns=range(1,18);n.columns=range(1,41)
    checks=[p[16]-p[15]-235,n[15]-n[12]*n[14]*3.2857,
            n[25]-n[22]*24/n[23],n[26]-n[25]*1.2143,n[27]-n[26]*.944,
            n[33]-n[30]*n[32],n[39]-n[36]*n[38]]
    if any(v.abs().max()>1e-8 for v in checks):
        raise ValueError('Workbook unit-conversion formula check failed')
    keys=['locality','local_site','profile','depth_label']
    def ids(d):
        return pd.DataFrame({name:d[c].astype(str).str.strip() for name,c in zip(keys,[1,9,10,11])})
    physical=ids(p).assign(temperature=p[12],salinity=p[13],pH=p[14],redox=p[16])
    nutrient=ids(n).assign(nitrite_N=n[12]*n[14],nitrate_N=n[18],ammoniacal_N=n[25],phosphate=n[33],sulfide=n[39])
    d=physical.query('depth_label!="Sup"').merge(nutrient,on=keys,validate='one_to_one')
    mapping=pd.read_csv(field/'config/sitios_estadios.csv')
    d=d.merge(mapping,on=['locality','local_site'],validate='many_to_one')
    d['depth_cm']=pd.to_numeric(d.depth_label).astype(int)
    if len(d)!=171 or d[VARIABLES].isna().any().any() or not d.groupby(['site_id','depth_cm']).size().eq(3).all():
        raise ValueError('Field observations are not 19 plots × 3 cores × 3 depths')
    write(d,out/'field_observations_171.tsv')
    means=d.groupby(['site_id','locality','stage','depth_cm','matched_51'],sort=True)[VARIABLES].mean().reset_index()
    sample_map=meta.reset_index()[['sample_id','profile_id','depth_cm']].rename(columns={'profile_id':'site_id'})
    means=means.merge(sample_map,on=['site_id','depth_cm'],how='left',validate='one_to_one')
    write(means,out/'environment_57_plot_depth_means.tsv')
    matched=means[means.matched_51.eq(1)].set_index('sample_id').loc[meta.index]
    if not matched.locality.equals(meta.locality) or not matched.depth_cm.equals(meta.depth_cm):
        raise ValueError('Environmental and metagenomic pairing disagrees')
    write(matched,out/'environment_51_plot_depth_means.tsv',index=True)
    rows=[]
    for var in VARIABLES:
        wide=matched.pivot(index='site_id',columns='depth_cm',values=var)
        scale=matched[var].median() if var in VARIABLES[4:] else 1
        delta=wide[40]-wide[5]
        rows.append(dict(variable=var,scale=scale,median_5=wide[5].median()/scale,
                         median_20=wide[20].median()/scale,median_40=wide[40].median()/scale,
                         increase=int(delta.gt(0).sum()),decrease=int(delta.lt(0).sum()),ties=int(delta.eq(0).sum())))
    write(pd.DataFrame(rows),out/'environment_medians_and_directions.tsv')
    # Environmental PCA of the 57 plot-depth field means.
    x=means[VARIABLES].copy()
    for v in VARIABLES[4:]:x[v]=np.arcsinh(x[v]/d.loc[d[v].gt(0),v].median())
    x=(x-x.mean())/x.std(ddof=1)
    u,s,vt=np.linalg.svd(x,full_matrices=False)
    signs=np.sign(vt[np.arange(len(vt)),np.abs(vt).argmax(axis=1)])
    scores=u*s*signs;loadings=vt.T*signs
    write(pd.DataFrame(scores,index=means.site_id+'_'+means.depth_cm.astype(str),
                       columns=[f'PC{i+1}' for i in range(len(s))]),out/'environment_pca_scores.tsv',index=True)
    write(pd.DataFrame(loadings,index=VARIABLES,columns=[f'PC{i+1}' for i in range(len(s))]),out/'environment_pca_loadings.tsv',index=True)
    return matched
