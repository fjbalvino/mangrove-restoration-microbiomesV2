"""Full 437 × 3 × 5 stage analysis using the original 99,999-draw bootstrap."""
import sys as _sys
from pathlib import Path as _Path
_repo = next(p for p in _Path(__file__).resolve().parents if (p/'workflow/lib').is_dir())
_sys.path[:0] = [str(_repo/'workflow/lib')] + [str(p) for p in (_repo/'workflow').iterdir() if p.is_dir()]
import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from study_io import LIB,STAGES,cohort,write,dump
sys.path.insert(0,str(LIB))
from stats_cns import Design,adjust

DESIGN=None
SIGNS=None


def initialize(x):
    global DESIGN,SIGNS
    DESIGN=Design(x)
    SIGNS=np.random.default_rng(2026111701).choice(np.array([-1.,1.]),size=(99999,17))


def fit_one(item):
    variant,ko,arr=item
    rows=[];effects=[]
    if arr is None:
        return [dict(variant=variant,KO=ko,target=t,p=1.,status='not_estimable_zero') for t in ['restoration','depth20_by_stage','depth40_by_stage']],[]
    for target,y in [('restoration',arr.mean(axis=1)),('depth20_by_stage',arr[:,1]-arr[:,0]),('depth40_by_stage',arr[:,2]-arr[:,0])]:
        result=DESIGN.wild_test(y,SIGNS)
        rows.append(dict(variant=variant,KO=ko,target=target,status='estimated',**result))
        beta=DESIGN.fit(y)[0][0]
        effects.extend(dict(variant=variant,KO=ko,target=target,stage=s,log2_ratio=float(beta[3+j]),ratio=float(2**beta[3+j])) for j,s in enumerate(STAGES[:-1]))
    return rows,effects


def calculate(run,workers):
    d=run/'source_data';meta=pd.read_csv(d/'sample_design.tsv',sep='\t').set_index('sample_id')
    # Original producer sorts profiles lexically before constructing random weights.
    meta=meta.sort_values(['profile_id','depth_cm']);p=meta.iloc[::3]
    if len(p)!=17 or meta.groupby('profile_id').depth_cm.apply(list).tolist()!=[[5,20,40]]*17:raise ValueError('Invalid pairing')
    x=np.column_stack([np.ones(len(p)),*(p.locality.eq(s) for s in ['Cozumel','Tuxpan']),*(p.restoration4.eq(s) for s in STAGES[:-1])]).astype(float)
    eligible=pd.read_csv(d/'eligibility.tsv',sep='\t').query('eligible').KO.tolist()
    tasks=[]
    for variant in ['primary','fractional','reference56','both_mates','supported_fractional']:
        a=pd.read_csv(d/f'{variant}_normalized.tsv',sep='\t',index_col=0).loc[eligible,meta.index]
        for ko,row in a.iterrows():tasks.append((variant,ko,np.log2(row.to_numpy()).reshape(17,3) if row.gt(1e-7).all() else None))
    tests=[];effects=[]
    with ProcessPoolExecutor(max_workers=workers,initializer=initialize,initargs=(x,)) as pool:
        for i,(rows,eff) in enumerate(pool.map(fit_one,tasks,chunksize=1)):
            tests.extend(rows);effects.extend(eff)
            if i%50==0:print('Stage features',i+1,'/',len(tasks),flush=True)
    t=pd.DataFrame(tests)
    for _,ix in t.groupby('variant',sort=False).groups.items():t.loc[ix,'p_holm']=adjust(t.loc[ix,'p'])
    write(t,d/'stage_tests_5_variants.tsv');write(pd.DataFrame(effects),d/'stage_effects_5_variants.tsv')
    dump(dict(status='PASS',features=len(eligible),tests=len(t),draws=99999,seed=2026111701,workers=workers),run/'stage_models_summary.json')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run',type=Path,required=True);p.add_argument('--workers',type=int,default=2);a=p.parse_args()
    if a.workers<1:p.error('--workers must be positive')
    calculate(a.run.resolve(),a.workers)
