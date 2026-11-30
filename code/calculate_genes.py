"""Recompute model families and enrichments; figure selection contains IDs, never values."""
import json
import shutil
import sys
import numpy as np
import pandas as pd
from study_io import OLD, write, dump, run_python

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


def calculate(paths,run,out,refit):
    source=paths['genes']
    canonical=pd.read_csv(paths['metadata']).set_index('sample_id')
    prepared=pd.read_csv(source/'prepared/metadata.csv').set_index('sample_id')
    if not prepared.index.is_unique or set(canonical.index)!=set(prepared.index):
        raise ValueError('Gene-model samples differ from the canonical cohort')
    for col in ['depth_cm','locality','restoration4','lat_block','MHI_local']:
        pd.testing.assert_series_equal(canonical[col],prepared.loc[canonical.index,col],check_names=False)
    if refit:
        source=run/'gene_models';source.mkdir()
        shutil.copytree(paths['genes']/'prepared',source/'prepared')
        run_python(OLD/'06_gene_associations/read_based/fit_random_intercept.py','--analysis-root',source,log=run/'logs/gene_refit.log')
        run_python(OLD/'06_gene_associations/read_based/summarize_models.py','--analysis-root',source,log=run/'logs/gene_summary.log')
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
    ora=run/'enrichment';single=run/'enrichment_single_KO'
    for dest,extra in [(ora,[]),(single,['--single-ko'])]:
        run_python(OLD/'09_environment_enrichment/explore_enrichment.py','--source',source,'--output',dest,*extra,log=run/f'logs/{dest.name}.log')
        run_python(OLD/'09_environment_enrichment/explore_modules.py','--source',source,'--reference',paths['enrichment']/'reference','--output',dest,*extra,log=run/f'logs/{dest.name}_modules.log')
    terms=pd.read_csv(ora/'primary_enriched_terms.tsv',sep='\t')
    sk=pd.read_csv(single/'all_ORA_tests.tsv.gz',sep='\t').query('gene_q_cutoff==0.1')
    terms=terms.merge(sk[['axis','ontology','direction','term','q_ora_global','enriched_exploratory']].rename(columns={'q_ora_global':'q_ora_single_KO','enriched_exploratory':'retained_single_KO'}),on=['axis','ontology','direction','term'],how='left',validate='one_to_one')
    names=pd.read_csv(paths['enrichment']/'reference/kegg_ko_names.tsv',sep='\t',header=None,names=['term','name']);names.term=names.term.str.replace('ko:','',regex=False)
    terms=terms.merge(names,on='term',how='left',validate='many_to_one')
    write(terms,out/'environment_primary_enriched_terms.tsv')
    selected=[]
    for term,label in EXAMPLES:
        z=terms[terms.term.eq(term)&terms.ontology.eq('KO')&terms.axis.eq('moisture_stress_PC1')&terms.direction.eq('negative')]
        if len(z)!=1:raise ValueError(f'Illustrative term does not meet primary reporting criteria: {term}')
        row=z.iloc[0].to_dict();row['function']=label;selected.append(row)
    write(pd.DataFrame(selected),out/'environment_selected_function_enrichment.tsv')
    write(terms.groupby(['axis','ontology','direction']).agg(enriched_terms=('term','size'),retained_gene_q005=('retained_gene_q005','sum'),retained_single_KO=('retained_single_KO','sum')).reset_index(),out/'environment_enrichment_counts.tsv')
    modules=pd.read_csv(ora/'primary_enriched_modules.tsv',sep='\t')
    sm=pd.read_csv(single/'all_module_ORA_tests.tsv.gz',sep='\t').query('gene_q_cutoff==0.1')
    modules=modules.merge(sm[['axis','direction','module','q_ora_modules','enriched_exploratory']].rename(columns={'q_ora_modules':'q_ora_single_KO','enriched_exploratory':'retained_single_KO'}),on=['axis','direction','module'],how='left',validate='one_to_one')
    write(modules,out/'environment_candidate_modules.tsv')
    # PCA loadings are recalculated from their numerical inputs, aligned to fitted axes.
    m=pd.read_csv(source/'prepared/metadata.csv')
    blocks=[['shdi','ndvi_p50','ndvi_sd'],['ndwi_p50','ndwi_sd','mndwi_p50','mndwi_sd','water_prop_mndwi'],['ndmi_p50','ndmi_sd'],['temperature_c','salinity_ups','ph','redox_shallow_mv'],['n_no2_umol_l','n_no3_umol_l','n_nh3_mg_l_campo','n_nh4plus_umol_l','p_po4_3_umol_l','s_2_umol']]
    loadings=[]
    for axis,cols in zip(AXES[1:],blocks):
        a=m[cols].copy();a=a.loc[:,a.isna().mean().le(.2)&a.count().ge(5)&a.std().gt(0)];a=a.fillna(a.median());a=(a-a.mean())/a.std(ddof=1)
        u,s,vt=np.linalg.svd(a,full_matrices=False);sign=np.sign(np.corrcoef(u[:,0]*s[0],m[axis])[0,1]);corr=np.corrcoef(u[:,0]*s[0]*sign,m[axis])[0,1]
        if corr<1-1e-9:raise ValueError(f'Axis reconstruction differs: {axis}, correlation={corr}')
        loadings.extend(dict(axis=axis,variable=v,loading=float(x*sign),fraction_PC1=float(s[0]**2/(s*s).sum())) for v,x in zip(a.columns,vt[0]))
    write(pd.DataFrame(loadings),out/'environment_axes_definition.tsv')
    return source
