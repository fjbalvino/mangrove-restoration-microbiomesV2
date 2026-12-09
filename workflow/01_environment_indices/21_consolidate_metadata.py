#!/usr/bin/env python3
"""Build the canonical 51-sample metadata from expanded metadata and verified V2 inputs.

Frozen releases remain historical inputs; output is a new validated canonical table.
No taxonomic matrices, ecological models, or significance tests are changed here.
"""
from pathlib import Path
import argparse, hashlib, json
import numpy as np
import pandas as pd

BLOCKS = {
 'vegetation_landscape':['shdi','ndvi_p50','ndvi_sd'],
 'water_inundation':['ndwi_p50','ndwi_sd','mndwi_p50','mndwi_sd','water_prop_mndwi'],
 'moisture_stress':['ndmi_p50','ndmi_sd'],
 'physicochemical':['temperature_c','salinity_ups','ph','redox_shallow_mv'],
 'nutrients_redox':['n_no2_umol_l','n_no3_umol_l','n_nh4plus_umol_l','p_po4_3_umol_l','s_2_umol']}
ANCHORS={'vegetation_landscape':('shdi',1),'water_inundation':('water_prop_mndwi',-1),
 'moisture_stress':('ndmi_p50',1),'physicochemical':('salinity_ups',1),'nutrients_redox':('s_2_umol',1)}
VARIABLES=sum(BLOCKS.values(),[])
HASHES={
 'metadata/samples.csv':'60bef1ca20826705d60921a8686e875f98e04866455b649ca3ac195f3380e15d',
 'indices/MHI_calibration.csv':'53a1be21d7e7d2c4bf1ffdf8ecd0b71db761cd75224e41711e158401809d1895',
 'indices/HI_design.csv':'c981f3ea1898407ba1eddf9e0768761fa495b2ac88a458c98c4e742cfb7bd41a',
 'indices/HI_CLR.csv':'e3a96cef362757833ecf2897473c200f6c1539d393347e8dfd32919328972787',
 'field/config/sitios_estadios.csv':'a9096c73e72ac6b45aa2d7e2f63d201d9399cfc5fb521e194763dd36d73c02ff',
 'field/datos/Bacterias_Fisicos_y_nutrientes.xlsx':'839e277e4c8ea8cd18e05d54921df263fa4108244c46ff78136a71d6ede908e4'}
SOURCE_HASH='01f8b4d19178e12fcbf3386430c73aebe39f08de431c5d86ae89c3287a73c2ba'

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def pca(frame,columns,anchor=None):
 x=frame[columns].astype(float)
 x=x.loc[:,(x.isna().mean()<=.2)&(x.notna().sum()>=5)&(x.std()>0)]
 x=x.fillna(x.median());z=(x-x.mean())/x.std(ddof=1)
 u,s,vt=np.linalg.svd(z.to_numpy(),full_matrices=False);v=vt.T
 signs=np.sign(v[np.argmax(abs(v),axis=0),np.arange(v.shape[1])]);signs[signs==0]=1
 if anchor:signs[0]=anchor[1]*np.sign(v[list(x.columns).index(anchor[0]),0])
 return u*s*signs,v*signs,s*s/sum(s*s),list(x.columns)

def build(source,release,out):
 if out.exists():raise FileExistsError('Output already exists; nothing replaced')
 checks=[]
 def check(name,ok):
  checks.append({'check':name,'passed':bool(ok)})
  if not ok:raise AssertionError(name)
 check('Expanded metadata hash',sha(source)==SOURCE_HASH)
 for name,value in HASHES.items():check('Frozen input '+name,sha(release/name)==value)
 old=pd.read_csv(source,dtype=str,keep_default_na=False)
 m=old.copy();base=pd.read_csv(release/'metadata/samples.csv').set_index('sample_id').loc[m.sample_id].reset_index()
 check('51 unique samples, same order',len(m)==51 and m.sample_id.nunique()==51 and base.sample_id.equals(m.sample_id))
 for col in ['locality','restoration4','depth_cm']:
  check('Design preserved '+col,np.array_equal(m[col].astype(str),base[col].astype(str)))
 # Use field-verified V2 predictors; no silent mixing of historical PCA scores.
 for col in VARIABLES:m[col]=base[col]
 m['profile_id']=base.profile_id
 check('17 complete profiles',m.profile_id.nunique()==17 and m.groupby('profile_id').depth_cm.apply(lambda x:set(x.astype(int))=={5,20,40}).all())
 check('No missing environmental predictors',np.isfinite(m[VARIABLES].to_numpy(float)).all())
 check('pH unchanged',np.allclose(m.ph,old.ph.astype(float),rtol=0,atol=1e-12))
 p=pd.read_excel(release/'field/datos/Bacterias_Fisicos_y_nutrientes.xlsx',sheet_name='Fisicoquimicos')
 mapping=pd.read_csv(release/'field/config/sitios_estadios.csv')
 f=p.iloc[:,[0,8,9,10,11,12,13,15,16]].copy()
 f.columns=['locality','local_site','core','depth_label','temperature_c','salinity_ups','ph','redox_shallow_mv','inundation_cm']
 for col in ['locality','local_site','core','depth_label']:f[col]=f[col].astype(str).str.strip()
 f=f.merge(mapping,on=['locality','local_site'],validate='many_to_one')
 sediment=f[f.depth_label!='Sup'].copy();sediment['depth_cm']=sediment.depth_label.astype(int)
 physical=['temperature_c','salinity_ups','ph','redox_shallow_mv']
 means=sediment.groupby(['site_id','depth_cm'])[physical].mean()
 matched=means.loc[list(zip(m.profile_id,m.depth_cm.astype(int)))]
 for col in physical:check('Field means '+col,np.allclose(m[col].astype(float),matched[col],rtol=0,atol=.05 if col=='redox_shallow_mv' else 1e-8))
 sup=f[f.depth_label=='Sup']
 check('Sup has three cores per plot',sup.groupby('site_id').size().eq(3).all() and len(sup)==57)
 check('Inundation recorded only at Sup',f.loc[f.depth_label!='Sup','inundation_cm'].isna().all())
 extra=physical+['inundation_cm'];supmeans=sup.groupby('site_id')[extra].mean()
 newnames={'temperature_c':'field_sup_temperature_c','salinity_ups':'field_sup_salinity_ups',
 'ph':'field_sup_ph','redox_shallow_mv':'field_sup_redox_mv','inundation_cm':'field_inundation_cm'}
 for col in extra:m[newnames[col]]=m.profile_id.map(supmeans[col])
 check('Sup missingness preserved',set(m.loc[m.field_sup_ph.isna(),'profile_id'])=={'CC5','CC6'} and m.field_inundation_cm.notna().all())
 check('Sup chemical fields share observed missingness',all(m[c].isna().equals(m.field_sup_ph.isna()) for c in list(newnames.values())[:4]))
 loadings=[]
 for block,columns in BLOCKS.items():
  for axis in [1,2]:
   oldname=f'{block}_pc{axis}'
   if oldname in m:m=m.rename(columns={oldname:f'{block}_PC{axis}'})
  scores,rotation,fraction,names=pca(m,columns,ANCHORS[block])
  for k in range(2):
   m[f'{block}_PC{k+1}']=scores[:,k]
   loadings.extend({'block':block,'axis':k+1,'variable':v,'loading':rotation[j,k],'variance_fraction':fraction[k]} for j,v in enumerate(names))
 scores,rotation,fraction,names=pca(m,[v for v in VARIABLES if v!='shdi'])
 for k in range(3):
  m[f'ECI_PC{k+1}']=scores[:,k]
  loadings.extend({'block':'ECI','axis':k+1,'variable':v,'loading':rotation[j,k],'variance_fraction':fraction[k]} for j,v in enumerate(names))
 cal=pd.read_csv(release/'indices/MHI_calibration.csv')
 cal['profile_id']=cal.sample_id.str.rsplit('_',n=1).str[0]
 cal['salinity_ups']=means.loc[list(zip(cal.profile_id,cal.depth_cm)),'salinity_ups'].to_numpy()
 check('57 MHI calibration observations',len(cal)==57 and cal.sample_id.nunique()==57)
 mhis=[];mhparams=[]
 for loc,g in cal.groupby('locality'):
  x=g[VARIABLES].to_numpy(float);med=np.median(x,axis=0);mad=np.median(abs(x-med),axis=0)
  check('Finite nonzero MHI scaling '+loc,np.isfinite(x).all() and (mad>0).all())
  z=(x-med)/mad;centroid=z[g.restoration4=='Conserved'].mean(axis=0);distance=np.linalg.norm(z-centroid,axis=1)
  h=1-2*(distance-distance.min())/np.ptp(distance)
  mhis.append(pd.DataFrame({'sample_id':g.sample_id,'MHI_local':h,'MHI_local_raw':-distance}))
  mhparams.extend({'locality':loc,'variable':v,'median':med[j],'MAD':mad[j],'conserved_centroid':centroid[j],
   'distance_min':distance.min(),'distance_max':distance.max()} for j,v in enumerate(VARIABLES))
 mh=pd.concat(mhis).set_index('sample_id');m['MHI_local']=m.sample_id.map(mh.MHI_local)
 # HI/RBMA1 is the historical Kraken-derived taxonomic index, not a Kaiju index.
 hi_meta=pd.read_csv(release/'indices/HI_design.csv');clr=pd.read_csv(release/'indices/HI_CLR.csv',index_col=0)
 x=clr.loc[:,hi_meta.sample_id].T.to_numpy(float)
 design=np.column_stack([np.ones(len(hi_meta))]+[(hi_meta[c].to_numpy()[:,None]==np.sort(hi_meta[c].unique())[1:]).astype(float) for c in ['locality','depth_cm']])
 q=np.linalg.qr(design,mode='reduced')[0];res=x-q@(q.T@x);res-=res.mean(axis=0)
 u,s,v=np.linalg.svd(res,full_matrices=False);h=u[:,0]*s[0]
 if np.median(h[hi_meta.collapsed_stage=='Preserved'])<np.median(h[hi_meta.collapsed_stage=='Degraded']):h=-h
 hi=pd.DataFrame({'sample_id':hi_meta.sample_id,'HI':h}).set_index('sample_id')
 m['HI']=m.sample_id.map(hi.HI);m['RBMA1']=m.HI
 derived=[c for c in m if c.startswith('ECI_') or '_PC' in c]+['HI','RBMA1','MHI_local']
 check('All derived indices finite',np.isfinite(m[derived].to_numpy(float)).all())
 seq=[c for c in old if c.startswith('seq_')]
 check('Sequencing fields preserved exactly',m[seq].equals(old[seq]))
 for prefix in ['seq_raw','seq_filtered']:
  check(prefix+' units',np.allclose(m[prefix+'_Gb'].astype(float),m[prefix+'_bases'].astype(float)/1e9,rtol=1e-7))
  check(prefix+' read pairs',np.array_equal(m[prefix+'_reads'].astype('int64'),m[prefix+'_read_pairs'].astype('int64')*2))
 check('No duplicate columns',not m.columns.duplicated().any())
 changes=[]
 for col in old:
  newcol=col.replace('_pc2','_PC2')
  a=old[col];b=m[newcol]
  try:
   av=pd.to_numeric(a).to_numpy();bv=pd.to_numeric(b).to_numpy();changed=~np.isclose(av,bv,rtol=1e-10,atol=1e-10,equal_nan=True)
  except (ValueError,TypeError):changed=a.astype(str).to_numpy()!=b.astype(str).to_numpy()
  for i in np.flatnonzero(changed):changes.append({'sample_id':m.sample_id.iloc[i],'variable_old':col,'variable_canonical':newcol,'old':a.iloc[i],'canonical':b.iloc[i]})
 out.mkdir(parents=True)
 target=out/'metadata_restauracion_manglares.csv';m.to_csv(target,index=False)
 pd.DataFrame(changes).to_csv(out/'21_changed_cells.tsv',sep='\t',index=False)
 pd.DataFrame(loadings).to_csv(out/'21_PCA_loadings.tsv',sep='\t',index=False)
 mh.reset_index().to_csv(out/'21_MHI_calibration_scores.tsv',sep='\t',index=False)
 pd.DataFrame(mhparams).to_csv(out/'21_MHI_calibration_parameters.tsv',sep='\t',index=False)
 hi.reset_index().to_csv(out/'21_HI_reference_scores.tsv',sep='\t',index=False)
 supmeans.rename(columns=newnames).to_csv(out/'21_field_sup_plot_means.tsv',sep='\t')
 provenance={'canonical_filename':target.name,'sha256':sha(target),'n_samples':len(m),'n_profiles':17,'n_columns':len(m.columns),
  'input_hashes':HASHES,'expanded_metadata_sha256':sha(source),'changed_cells':len(changes),
  'HI_source':'V2 frozen HI_CLR.csv (Kraken); NOT a Kaiju-derived index',
  'environment_definition':'19 original variables in five blocks; ECI uses 18, excluding SHDI; Sup variables not included in PCA/MHI',
  'MHI_calibration_n':57,'nutrient_unit_status':'Legacy column names preserved; assay units and chemical-species interpretation require protocol confirmation',
  'sup_measurement_level':'plot; three-core mean, repeated across its depths; not 51 independent observations; chemical Sup measurements missing in CC5 and CC6, retained as missing; inundation observed as zero',
  'software':{'numpy':np.__version__,'pandas':pd.__version__},'checks':checks,'all_checks_passed':all(c['passed'] for c in checks)}
 (out/'21_metadata_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
 print(json.dumps({k:provenance[k] for k in ['n_samples','n_profiles','n_columns','changed_cells','sha256','all_checks_passed']},indent=2))

if __name__=='__main__':
 a=argparse.ArgumentParser(description=__doc__)
 a.add_argument('--expanded',type=Path,required=True);a.add_argument('--release',type=Path,required=True);a.add_argument('--out',type=Path,required=True)
 args=a.parse_args()
 if not args.out.name.startswith('21_'):a.error('Output directory must start with 21_')
 build(args.expanded,args.release,args.out)
