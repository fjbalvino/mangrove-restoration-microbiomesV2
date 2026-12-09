#!/usr/bin/env python3
"""Prepare environmental PCAs from the single reviewed restoration metadata.

This script is descriptive. Statistical tests are run by 22_test_environment.R.
"""
from pathlib import Path
import argparse,hashlib,json
import numpy as np,pandas as pd

SED=['temperature_c','salinity_ups','ph','redox_shallow_mv','n_no2_umol_l','n_no3_umol_l','n_nh4plus_umol_l','p_po4_3_umol_l','s_2_umol']
LAND=['shdi','ndvi_p50','ndvi_sd','ndwi_p50','ndwi_sd','mndwi_p50','mndwi_sd','water_prop_mndwi','ndmi_p50','ndmi_sd','field_inundation_cm']
SUP=['field_sup_temperature_c','field_sup_salinity_ups','field_sup_ph','field_sup_redox_mv']
STAGES=['Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved']
def std(x):return (x-x.mean(axis=0))/x.std(axis=0,ddof=1)
def pca(x):
 y=np.asarray(x,float);y=y-y.mean(axis=0);u,s,vt=np.linalg.svd(y,full_matrices=False);v=vt.T
 sign=np.sign(v[np.argmax(abs(v),axis=0),np.arange(v.shape[1])]);sign[sign==0]=1
 return u*s*sign,v*sign,s*s/sum(s*s)
def write(df,out,name):df.to_csv(out/name,index=False)
def build(metadata,manifest,out):
 if out.exists():raise FileExistsError('Choose a new output directory')
 spec=json.loads(manifest.read_text());digest=hashlib.sha256(metadata.read_bytes()).hexdigest()
 assert metadata.name==spec['canonical_filename'] and digest==spec['sha256'],'Not the current reviewed metadata'
 m=pd.read_csv(metadata);assert m.shape==(51,81) and not m.sample_id.duplicated().any()
 m=m.sort_values(['locality','profile_id','depth_cm']).reset_index(drop=True)
 assert m.profile_id.nunique()==17 and m.groupby('profile_id').depth_cm.apply(lambda x:set(x)=={5,20,40}).all()
 assert m[SED+LAND].notna().all().all()
 assert (m.groupby('profile_id')[LAND+['locality','restoration4']].nunique()==1).all().all()
 out.mkdir(parents=True)
 design=m[['sample_id','profile_id','locality','restoration4','depth_cm']].copy()
 profiles=m.drop_duplicates('profile_id').reset_index(drop=True)
 pdesign=profiles[['profile_id','locality','restoration4']].copy()
 write(design,out,'22_design_51.csv');write(pdesign,out,'22_design_17.csv')
 write(pd.crosstab(profiles.locality,profiles.restoration4).reset_index(),out,'22_replication.csv')
 transformation=[];trans=m[SED].astype(float).copy()
 for v in SED:
  med=float(m.loc[m[v]>0,v].median()) if v in SED[4:] else None
  if med is not None:trans[v]=np.arcsinh(m[v]/med)
  transformation.append({'variable':v,'transform':'asinh(x / median_positive)' if med else 'identity','median_positive':med,'mean_after_transform':trans[v].mean(),'SD_after_transform':trans[v].std(ddof=1),'level':'horizon'})
 z=std(trans);landz=std(profiles[LAND].astype(float))
 for v in LAND:transformation.append({'variable':v,'transform':'identity','median_positive':None,'mean_after_transform':profiles[v].mean(),'SD_after_transform':profiles[v].std(ddof=1),'level':'plot'})
 # Averaging in the transformed environmental geometry gives equal depth weights.
 pm=z.assign(profile_id=m.profile_id).groupby('profile_id').mean().loc[profiles.profile_id].reset_index(drop=True)
 def matrix(d,idcol,ids,name):write(pd.concat([pd.Series(ids,name=idcol).reset_index(drop=True),d.reset_index(drop=True)],axis=1),out,name)
 matrix(z,'sample_id',m.sample_id,'22_sediment_z_51.csv');matrix(pm,'profile_id',profiles.profile_id,'22_sediment_profile_means_17.csv')
 matrix(landz,'profile_id',profiles.profile_id,'22_landscape_z_17.csv')
 write(pd.DataFrame(transformation),out,'22_transformations.csv')
 def savepca(x,ids,name):
  score,rotation,fraction=pca(x);n=score.shape[1];axes=['PC'+str(k+1) for k in range(n)]
  write(pd.concat([ids.reset_index(drop=True),pd.DataFrame(score,columns=axes)],axis=1),out,f'22_{name}_scores.csv')
  corr=np.corrcoef(np.column_stack([x,score]),rowvar=False)[:x.shape[1],x.shape[1]:]
  rows=[{'variable':v,'axis':axes[k],'rotation':rotation[j,k],'correlation':corr[j,k],'contribution_pct':100*rotation[j,k]**2} for j,v in enumerate(x.columns) for k in range(n)]
  write(pd.DataFrame(rows),out,f'22_{name}_loadings.csv')
  write(pd.DataFrame({'axis':axes,'fraction':fraction,'cumulative_fraction':np.cumsum(fraction)}),out,f'22_{name}_variance.csv')
  return score,fraction
 savepca(z,design,'sediment_51');score,frac=savepca(pm,pdesign,'sediment_profiles')
 loc=pd.get_dummies(profiles.locality,drop_first=True,dtype=float).to_numpy();q=np.linalg.qr(np.column_stack([np.ones(17),loc]))[0]
 residual=pd.DataFrame(pm.to_numpy()-q@(q.T@pm.to_numpy()),columns=SED)
 matrix(residual,'profile_id',profiles.profile_id,'22_sediment_locality_residuals_17.csv')
 savepca(residual,pdesign,'sediment_locality_adjusted')
 savepca(landz,pdesign,'landscape_profiles')
 landres=pd.DataFrame(landz.to_numpy()-q@(q.T@landz.to_numpy()),columns=LAND)
 savepca(landres,pdesign,'landscape_locality_adjusted')
 # Descriptive combined view: equal inertia for three broad environmental domains.
 integrated=pd.concat([std(pm),landz],axis=1)
 weights={v:1/np.sqrt(4 if v in SED[:4] else 5 if v in SED[4:] else 11) for v in integrated}
 integrated=integrated.mul(pd.Series(weights));savepca(integrated,pdesign,'integrated_balanced')
 write(pd.DataFrame({'variable':list(weights),'weight':list(weights.values())}),out,'22_integrated_weights.csv')
 # All prespecified sensitivities use the same input cohort and complete profiles.
 for name,fn in [('raw',lambda x,med:x),('log1p',lambda x,med:np.log1p(x/med))]:
  t=m[SED].astype(float).copy()
  for v in SED[4:]:t[v]=fn(t[v],m.loc[m[v]>0,v].median())
  zs=std(t);ps=zs.assign(profile_id=m.profile_id).groupby('profile_id').mean().loc[profiles.profile_id].reset_index(drop=True)
  matrix(ps,'profile_id',profiles.profile_id,f'22_sensitivity_{name}_profiles.csv')
 matrix(pm.drop(columns='temperature_c'),'profile_id',profiles.profile_id,'22_sensitivity_no_temperature_profiles.csv')
 # Supplementary Sup correlations use only observed plots, without imputing CC5/CC6.
 sup=[]
 for v in SUP:
  ok=profiles[v].notna()
  for k in range(3):sup.append({'variable':v,'axis':f'PC{k+1}','n_plots':int(ok.sum()),'correlation':np.corrcoef(profiles.loc[ok,v],score[ok,k])[0,1]})
 write(pd.DataFrame(sup),out,'22_Sup_supplementary_correlations.csv')
 matrix(pm,'profile_id',profiles.profile_id,'22_sediment_profile_geometry.csv')
 write(pd.DataFrame({'variable':SED,'min_raw':m[SED].min(),'max_raw':m[SED].max(),'n_zero':(m[SED]==0).sum(),'n_missing':m[SED].isna().sum()}).reset_index(drop=True),out,'22_variable_audit.csv')
 for name,x in [('sediment',z),('landscape',landz)]:write(x.corr().rename_axis('variable').reset_index(),out,f'22_{name}_correlations.csv')
 info={'canonical_filename':metadata.name,'canonical_sha256':digest,'n_samples':51,'n_profiles':17,'stage_order':STAGES,
 'sediment_variables':SED,'landscape_variables':LAND,'supplementary_Sup':SUP,'software':{'numpy':np.__version__,'pandas':pd.__version__},
 'PCA_note':'PCA axes are descriptive. Inference uses all environmental dimensions, not selected PCs.','profile_geometry':'mean of transformed and standardized horizons; no second standardization for primary sediment tests',
 'units':'Nutrient transformations invariant to multiplicative unit conversion; final assay units remain unconfirmed','date_confounding':'Localities sampled on different dates in September–October 2024'}
 (out/'22_provenance.json').write_text(json.dumps(info,indent=2)+'\n')
 print('Prepared six ordinations, primary/sensitivity inputs and complete audit:',out)
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--metadata',type=Path,required=True);p.add_argument('--manifest',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
 if not a.out.name.startswith('22_'):p.error('Output folder must start with 22_')
 build(a.metadata,a.manifest,a.out)
