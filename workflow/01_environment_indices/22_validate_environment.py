#!/usr/bin/env python3
"""Independently verify environmental geometry and all primary permutation tests."""
from pathlib import Path
import argparse,json,hashlib
import numpy as np,pandas as pd
def dummy(s):return pd.get_dummies(s,drop_first=True,dtype=float).to_numpy()
def validate(out,metadata):
 checks=[]
 def check(name,ok,detail=None):
  checks.append({'check':name,'passed':bool(ok),'detail':detail})
  if not ok:raise AssertionError(name)
 m=pd.read_csv(out/'22_design_17.csv');pr=pd.read_csv(out/'22_primary_tests.csv')
 prov=json.loads((out/'22_provenance.json').read_text())
 check('Canonical metadata hash unchanged',hashlib.sha256(metadata.read_bytes()).hexdigest()==prov['canonical_sha256'])
 check('All R tests completed',(out/'22_tests_STATUS.txt').read_text().strip()=='COMPLETED')
 meta=pd.read_csv(metadata).set_index('sample_id');d51=pd.read_csv(out/'22_design_51.csv');meta=meta.loc[d51.sample_id]
 transform=pd.read_csv(out/'22_transformations.csv').set_index('variable');cols=prov['sediment_variables']
 a=meta[cols].copy()
 for v in cols[4:]:a[v]=np.arcsinh(a[v]/a.loc[a[v]>0,v].median())
 a=(a-a.mean())/a.std(ddof=1);z=pd.read_csv(out/'22_sediment_z_51.csv').set_index('sample_id').loc[d51.sample_id,cols]
 check('Independently reconstructed transformed sediment matrix',np.allclose(a,z,rtol=0,atol=1e-12))
 check('Finite complete active matrix',np.isfinite(z).all().all())
 result=[]
 for domain,filename in [('sediment','22_sediment_profile_means_17.csv'),('landscape','22_landscape_z_17.csv')]:
  y=pd.read_csv(out/filename).set_index('profile_id').loc[m.profile_id].to_numpy()
  for term,nuis,perfile,key in [('restoration4','locality','22_permutations_stage_within_locality.csv','stage'),('locality','restoration4','22_permutations_locality_within_stage.csv','locality')]:
   x0=np.column_stack([np.ones(len(m)),dummy(m[nuis])]);xf=np.column_stack([x0,dummy(m[term])])
   q0=np.linalg.qr(x0,mode='reduced')[0];qf=np.linalg.qr(xf,mode='reduced')[0]
   h0=q0@(q0.T@y);e0=y-h0;ef=y-qf@(qf.T@y)
   dfn=xf.shape[1]-x0.shape[1];dfd=len(m)-xf.shape[1]
   ss=sum((e0**2).ravel())-sum((ef**2).ravel());sse=np.sum(ef**2);F=(ss/dfn)/(sse/dfd);R2=ss/np.sum((y-y.mean(axis=0))**2)
   expected=pr.set_index('test').loc[domain+'_'+key]
   check(domain+' '+key+' observed pseudo-F',abs(F-expected.pseudo_F)<1e-10,float(F))
   check(domain+' '+key+' total R2',abs(R2-expected.R2_total)<1e-10,float(R2))
   pp=pd.read_csv(out/perfile).to_numpy(int)-1
   check(domain+' '+key+' permutation count',len(pp)==expected.permutations)
   check(domain+' '+key+' blocked permutations',(m[nuis].to_numpy()[pp]==m[nuis].to_numpy()).all())
   null=[]
   for start in range(0,len(pp),2000):
    yp=h0[None,:,:]+e0[pp[start:start+2000]]
    fitfull=np.einsum('ni,bnp->bip',qf,yp);fitnull=np.einsum('ni,bnp->bip',q0,yp)
    ssfull=np.sum(fitfull**2,axis=(1,2));ssnull=np.sum(fitnull**2,axis=(1,2));ssy=np.sum(yp**2,axis=(1,2))
    null.extend(((ssfull-ssnull)/dfn)/((ssy-ssfull)/dfd))
   null=np.asarray(null);P=(1+np.sum(null>=F-np.sqrt(np.finfo(float).eps)))/(len(null)+1)
   reference=pd.read_csv(out/f'22_null_{domain}_{key}.csv').F.to_numpy()
   check(domain+' '+key+' full permutation null',np.max(abs(null-reference))<1e-9,float(np.max(abs(null-reference))))
   check(domain+' '+key+' P value',abs(P-expected.p_value)<1e-12,float(P))
   result.append({'test':domain+'_'+key,'F_independent':F,'R2_independent':R2,'P_independent':P,'max_null_error':np.max(abs(null-reference))})
 # Recompute the family-wise adjustment independently.
 p=pr.p_value.to_numpy();order=np.argsort(p);adjusted=np.zeros(len(p));adjusted[order]=np.minimum(1,np.maximum.accumulate(p[order]*np.arange(len(p),0,-1)))
 check('Holm four-primary-test family',np.allclose(adjusted,pr.p_Holm_4,atol=1e-12,rtol=0))
 pd.DataFrame(result).to_csv(out/'22_independent_primary_validation.csv',index=False)
 (out/'22_independent_validation.json').write_text(json.dumps({'all_passed':all(x['passed'] for x in checks),'checks':checks},indent=2)+'\n')
 print('Independent checks passed:',len(checks));print(pd.DataFrame(result).to_string(index=False))
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);p.add_argument('--metadata',type=Path,required=True);a=p.parse_args();validate(a.out,a.metadata)
