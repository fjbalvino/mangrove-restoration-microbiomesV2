"""Recompute model families and enrichments; figure selection contains IDs, never values."""
import sys as _sys
from pathlib import Path as _Path
_repo = next(p for p in _Path(__file__).resolve().parents if (p/'workflow/lib').is_dir())
_sys.path[:0] = [str(_repo/'workflow/lib')] + [str(p) for p in (_repo/'workflow').iterdir() if p.is_dir()]
import json
import shutil
import sys
import numpy as np
import pandas as pd
from study_io import WORKFLOW, write, dump, run_python

AXES=['MHI_local','vegetation_landscape_PC1','water_inundation_PC1',
      'moisture_stress_PC1','physicochemical_PC1','nutrients_redox_PC1']
LABELS=['MHI','Vegetation–landscape','Surface-water signal','NDMI','Physicochemistry','Nutrients–sulfide']
EXAMPLES=[('K21572','SusD starch-binding proteins'),('K02027','Multiple-sugar binding proteins'),('K01179','Endoglucanases')]


def bh(p):
    p=np.asarray(p,float)
    if not np.isfinite(p).all() or ((p<0)|(p>1)).any():raise ValueError('Invalid P values')
    order=np.argsort(p,kind='stable');q=np.empty(len(p))
    q[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
    return q


def calculate(paths,run,out):
    source=run/'gene_models'
    run_python(WORKFLOW/'06_gene_associations/read_based/fit_random_intercept.py','--analysis-root',source,log=run/'logs/gene_refit.log')
    run_python(WORKFLOW/'06_gene_associations/read_based/summarize_models.py','--analysis-root',source,log=run/'logs/gene_summary.log')
    data={};original={};families=[];unique={.1:set(),.05:set()};counts=[]
    for axis,label in zip(AXES,LABELS):
        d=pd.read_csv(source/'models'/f'{axis}_all_results.tsv.gz',sep='\t',usecols=['gene_numeric_id','family','depth_cm','p','q','usable','singular','estimate_sd'])
        if len(d)!=500000 or d.duplicated(['gene_numeric_id','family','depth_cm']).any():raise ValueError('Incomplete model output')
        if (d.usable & d.singular).any():raise ValueError('Singular fit marked usable')
        original[axis]=d
        for family,g in d.groupby('family',sort=False):data[axis,family]=g
    # Recompute each complete family, retaining unusable fits at p=1.
    for axes in [AXES[:1],AXES[1:]]:
        for family in ['common','interaction','slopes']:
            pieces=[data[a,family] for a in axes]
            p=np.concatenate([np.where(x.usable,x.p,1) for x in pieces]);q=bh(p);off=0
            for axis,g in zip(axes,pieces):
                new=q[off:off+len(g)];off+=len(g);u=g.usable.to_numpy()
                np.testing.assert_allclose(new[u],g.q.to_numpy()[u],atol=1e-12,rtol=1e-10)
                original[axis].loc[g.index,'q']=np.where(u,new,np.nan)
            usable=np.concatenate([x.usable.to_numpy() for x in pieces])
            families.append(dict(group='MHI' if len(axes)==1 else 'environment',family=family,tests=len(p),usable=int(usable.sum()),minimum_q=float(q[usable].min()) if usable.any() else None))
    sensitivity=[]
    for axis,label in zip(AXES,LABELS):
        d=original[axis];row=dict(predictor=label)
        for family,dep,col in [('common',0,'common_q10'),('slopes',5,'depth5_q10'),('slopes',20,'depth20_q10'),('slopes',40,'depth40_q10'),('interaction',0,'interaction_q10')]:
            g=d[d.family.eq(family)&d.depth_cm.eq(dep)]
            row[col]=int((g.usable&g.q.le(.1)).sum())
            sensitivity.append(dict(axis=axis,family=family,depth_cm=dep,n_q010=row[col],n_q005=int((g.usable&g.q.le(.05)).sum())))
        counts.append(row)
        if axis!='MHI_local':
            for cutoff in unique:unique[cutoff].update(d.loc[d.usable&d.q.le(cutoff),'gene_numeric_id'])
    write(pd.DataFrame(counts),out/'environment_gene_discoveries.tsv')
    write(pd.DataFrame(sensitivity),out/'environment_gene_sensitivity_counts.tsv')
    write(pd.DataFrame(families),out/'environment_gene_test_families.tsv')
    dump({str(k):len(v) for k,v in unique.items()},out/'environment_distinct_genes.json')
    return source
