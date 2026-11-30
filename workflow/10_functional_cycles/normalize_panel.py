"""Build the five normalizations from RPK, annotation patterns and fixed definitions."""
import sys as _sys
from pathlib import Path as _Path
_repo = next(p for p in _Path(__file__).resolve().parents if (p/'workflow/lib').is_dir())
_sys.path[:0] = [str(_repo/'workflow/lib')] + [str(p) for p in (_repo/'workflow').iterdir() if p.is_dir()]
import json
import re
import sys
import numpy as np
import pandas as pd
from study_io import WORKFLOW, matrix, write, dump

VARIANTS=['primary','fractional','reference56','both_mates','supported_fractional']
CYCLES=['C','N','S','P','CH4_C1']


def bounds(fractional, full, keys, patterns, statuses):
    sizes={k:set() for k in keys}
    for p in patterns:
        if p['status'] in statuses and len(p['labels'])>1:
            for k in set(p['labels']) & set(keys):sizes[k].add(len(p['labels']))
    lo={};hi={}
    for k in keys:
        a,b=fractional.loc[k],full.loc[k]
        if (b<a-1e-6).any():raise ValueError('Full-term quantity below fractional quantity')
        difference=np.maximum(0,b-a)
        lo[k]=np.maximum(0,b-difference/(1-1/min(sizes[k]))) if sizes[k] else a
        hi[k]=np.maximum(0,b-difference/(1-1/max(sizes[k]))) if sizes[k] else a
    return pd.DataFrame(lo).T,pd.DataFrame(hi).T


def calculate(paths,meta,out):
    panel=paths['panel']/'reproducibilidad/panel'
    links=pd.read_csv(panel/'kegg_KO_pathway_links.tsv',sep='\t',names=['KO','map'])
    links.KO=links.KO.str.replace('ko:','',regex=False);links['map']=links['map'].str.replace('path:','',regex=False)
    maps={'map01200':'C','map00710':'C','map00720':'C','map00680':'CH4_C1','map00910':'N','map00920':'S','map00440':'P'}
    scope=[dict(KO=z.KO,cycle=maps[z.map],source=z.map) for z in links.itertuples() if z.map in maps]
    rules=pd.read_csv(panel/'operational_rules.tsv',sep='\t')
    processes=pd.read_csv(panel/'curated_processes.tsv',sep='\t').set_index('id')
    rules=rules[rules.process_id.map(processes.cycle).isin(CYCLES)].copy()
    for z in rules.itertuples():
        cycle=processes.loc[z.process_id,'cycle']
        if cycle in CYCLES:scope.extend(dict(KO=k,cycle=cycle,source=z.rule_id) for k in sorted(set(re.findall(r'K\d{5}',z.expression))))
    scope=pd.DataFrame(scope).drop_duplicates();keys=sorted(scope.KO.unique())
    ref=(paths['panel']/'reproducibilidad/expanded_analysis/uscg_76_kegg_min_2313.lst').read_text().split()
    if len(ref)!=76 or len(set(ref))!=76:raise ValueError('Expected 76 unique reference KOs')
    patterns=json.loads((paths['functional']/'03_unit_annotations/annotation_patterns.json').read_text())['KO']
    def read(name):return matrix(paths['functional']/'matrices'/name,meta.index)
    r=read('KO_complete_RPK.tsv');f=read('KO_complete_full_terms_RPK.tsv')
    available=[k for k in keys if k in r.index]
    lo,hi=bounds(r,f,sorted(set(available+ref)),patterns,{'complete_consensus'})
    exact=[k for k in available if np.allclose(lo.loc[k],hi.loc[k],rtol=1e-8,atol=1e-7)]
    num=r.loc[available].copy();num.loc[exact]=lo.loc[exact]
    eligible=[k for k in available if num.loc[k].gt(1e-7).all()]
    reg=pd.DataFrame([dict(KO=k,available=k in available,quantification='single_KO' if k in exact else 'fractional_provisional',eligible=k in eligible,positive_samples=int(num.loc[k].gt(1e-7).sum()) if k in available else 0) for k in keys])
    strict=[k for k in ref if np.allclose(lo.loc[k],hi.loc[k],rtol=1e-8,atol=1e-7) and lo.loc[k].gt(0).all()]
    variants={'primary':num.div(r.loc[ref].median()),'fractional':r.loc[available].div(r.loc[ref].median()),'reference56':num.div(lo.loc[strict].median())}
    rb=read('KO_complete_both_RPK.tsv');fb=read('KO_complete_full_terms_both_RPK.tsv')
    lb,hb=bounds(rb,fb,available,patterns,{'complete_consensus'});nb=rb.loc[available].copy();nb.loc[exact]=lb.loc[exact]
    variants['both_mates']=nb.div(rb.loc[ref].median())
    rs=read('KO_supported_RPK.tsv');variants['supported_fractional']=rs.loc[available].div(rs.loc[ref].median())
    for name,v in variants.items():write(v,out/f'{name}_normalized.tsv',index=True)
    write(reg,out/'eligibility.tsv');write(scope,out/'scope.tsv')
    write(rules,out/'operational_rules.tsv');write(processes,out/'curated_processes.tsv',index=True)
    # Component rules: single-KO bounds preserve unknown/absent distinctions.
    sys.path.insert(0,str(WORKFLOW/'09_environment_enrichment'))
    import rule_logic as logic
    cr=read('KO_complete_counts.tsv');cf=read('KO_complete_full_terms_counts.tsv')
    allkeys=sorted(set().union(*(set(re.findall(r'K\d{5}',s)) for s in rules.expression)))
    present=[k for k in allkeys if k in cr.index]
    low,high=bounds(cr,cf,present,patterns,{'complete_consensus'})
    states={}
    for k in present:
        tol=1e-6+1e-9*np.maximum(cr.loc[k],cf.loc[k])
        states[k]=np.where(low.loc[k]>tol,1,np.where(high.loc[k]<=tol,0,2))
    rows=[]
    for z in rules.itertuples():
        vv=logic.evaluate(logic.parse(z.expression),states,len(meta))
        rows.extend(dict(rule_id=z.rule_id,process_id=z.process_id,sample_id=s,state=['not_met','met','unknown'][v]) for s,v in zip(meta.index,vv))
    evidence=pd.DataFrame(rows).merge(meta.reset_index()[['sample_id','restoration4','depth_cm','locality']],validate='many_to_one')
    write(evidence,out/'rule_sample_evidence_recomputed.tsv')
    deep=evidence[evidence.depth_cm.eq(40)]
    retained={s:set(g.groupby('rule_id').state.apply(lambda x:len(x)==3 and x.eq('met').all()).loc[lambda x:x].index) for s,g in deep.groupby('restoration4') if s in ['Degraded','Conserved']}
    dump(dict(total_rules=len(rules),conserved_met=len(retained['Conserved']),shared_with_degraded=len(retained['Conserved']&retained['Degraded']),conserved_rule_ids=sorted(retained['Conserved']),shared_rule_ids=sorted(retained['Conserved']&retained['Degraded'])),out/'deep_reference_rules.json')
    return variants,reg,scope
