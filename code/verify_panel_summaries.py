"""Independently verify computed paired depth effects from normalized matrices."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import binomtest
import argparse
from study_io import verify_generated

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--run',type=Path,required=True)
args=parser.parse_args()
ROOT=args.run.resolve()
DATA=ROOT/'source_data'
verify_generated(DATA)
meta=pd.read_csv(DATA/'sample_design.tsv',sep='\t').set_index('sample_id')
arch=pd.read_csv(DATA/'profundidad_437_sensibilidades.tsv',sep='\t')
eligible=pd.read_csv(DATA/'catalogue_eligibility.tsv',sep='\t').query('eligible==True').KO.tolist()
assert len(meta)==51 and len(eligible)==437 and meta['plot'].nunique()==17
assert meta.groupby('plot').depth_cm.apply(lambda x:sorted(x)==[5,20,40]).all()
ids5=meta.query('depth_cm==5').reset_index().set_index('plot').sample_id.sort_index()
ids40=meta.query('depth_cm==40').reset_index().set_index('plot').sample_id.loc[ids5.index]

def holm(p):
    p=np.asarray(p); order=np.argsort(p);result=np.empty(len(p))
    result[order]=np.minimum(1,np.maximum.accumulate(p[order]*(len(p)-np.arange(len(p)))))
    return result

report={'cohort_samples':51,'independent_plots':17,'eligible_KOs':437,'variants':{}}
supported=[]
for variant in ['primary','fractional','reference56','both_mates','supported_fractional']:
    mat=pd.read_csv(DATA/f'{variant}_normalized.tsv',sep='\t',index_col=0).loc[eligible]
    valid=mat.gt(1e-7).all(axis=1).to_numpy()
    low=mat.loc[valid,ids5].to_numpy();high=mat.loc[valid,ids40].to_numpy()
    assert np.isfinite(low).all() and np.isfinite(high).all()
    assert (low>0).all() and (high>0).all()
    delta=np.log2(high)-np.log2(low)
    inc=(delta>1e-12).sum(axis=1);dec=(delta< -1e-12).sum(axis=1)
    valid_p=[binomtest(int(i),int(i+d),.5).pvalue if i+d else 1. for i,d in zip(inc,dec)]
    p=np.ones(437);p[valid]=valid_p
    adj=holm(p);med=np.full(437,np.nan);med[valid]=np.median(delta,axis=1)
    reference=arch.query('variant==@variant').set_index('KO').loc[eligible]
    np.testing.assert_array_equal(valid,reference.estimable)
    for calc,column in [(med,'mediana_log2'),(2**med,'razon_mediana'),(p,'p'),(adj,'p_Holm_437')]:
        np.testing.assert_allclose(calc,reference[column],atol=1e-10,rtol=1e-10,err_msg=f'{variant}: {column}')
    for calc,column in [(inc,'aumentan'),(dec,'disminuyen'),(np.sort(delta,axis=1)[:,4],'IC_mediana_log2_inferior'),(np.sort(delta,axis=1)[:,12],'IC_mediana_log2_superior')]:
        np.testing.assert_allclose(calc,reference.loc[valid,column],atol=1e-10,rtol=1e-10,err_msg=f'{variant}: {column}')
    selected=set(np.array(eligible)[adj<.05]);supported.append(selected)
    report['variants'][variant]={'verified_rows':len(reference),'estimable':int(valid.sum()),'not_estimable_retained_with_P1':int((~valid).sum()),'Holm_significant':len(selected),'down':int(((adj<.05)&(med<0)).sum()),'up':int(((adj<.05)&(med>0)).sum())}
assert report['variants']['primary']['down']==55 and report['variants']['primary']['up']==1
common=sorted(set.intersection(*supported))
assert len(common)==37
directions=arch[arch.KO.isin(common)].pivot(index='KO',columns='variant',values='mediana_log2')
assert np.sign(directions).nunique(axis=1).eq(1).all()
report['shared_supported_markers_all_five']=common
stagepath=DATA/'stage_tests_5_variants.tsv'
if stagepath.exists():
    stage=pd.read_csv(stagepath,sep='\t')
    for variant,g in stage.groupby('variant'):
        assert len(g)==437*3 and not g.duplicated(['KO','target']).any()
        np.testing.assert_allclose(holm(g.p),g.p_holm,rtol=0,atol=1e-12)
    report['stage_table_rows']=len(stage)
report['status']='PASS'
(ROOT/'verification_report.json').write_text(json.dumps(report,indent=2))
print('Independent paired estimates, exact sign tests, Holm values and intervals: PASS')
