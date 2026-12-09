#!/usr/bin/env python3
"""Describe the V2 environmental inputs without changing manuscript models.

Uses verified v0.5.0 inputs and follows the PCA/conversion definitions in module 01.
Outputs are descriptive; no new tests of restoration or local biomarkers.
"""
from pathlib import Path
import argparse, hashlib, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--inputs',type=Path,required=True,help='V2 data directory containing FILE_MANIFEST.tsv')
parser.add_argument('--out',type=Path,required=True,help='New output directory with prefix 20_')
args=parser.parse_args()
IN=args.inputs.resolve(); OUT=args.out.resolve()
if not OUT.name.startswith('20_'):parser.error('Output directory must start with 20_')
if OUT.exists():parser.error('Output already exists; no files changed')
OUT.mkdir(parents=True,exist_ok=False)
BLOCKS={
 'vegetation_landscape':['shdi','ndvi_p50','ndvi_sd'],
 'water_inundation':['ndwi_p50','ndwi_sd','mndwi_p50','mndwi_sd','water_prop_mndwi'],
 'moisture_stress':['ndmi_p50','ndmi_sd'],
 'physicochemical':['temperature_c','salinity_ups','ph','redox_shallow_mv'],
 'nutrients_redox':['n_no2_umol_l','n_no3_umol_l','n_nh4plus_umol_l','p_po4_3_umol_l','s_2_umol']}
ANCHORS={'vegetation_landscape':('shdi',1),'water_inundation':('water_prop_mndwi',-1),
 'moisture_stress':('ndmi_p50',1),'physicochemical':('salinity_ups',1),'nutrients_redox':('s_2_umol',1)}
VARS=sum(BLOCKS.values(),[])
FIELD=['temperature','salinity','pH','redox','nitrite_N','nitrate_N','ammoniacal_N','phosphate','sulfide']
LOC=['Tuxpan','Cozumel','Carmen']; COLORS={'Tuxpan':'#397c91','Cozumel':'#b28a39','Carmen':'#568473'}
STAGES=['Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved']
checks=[]
def check(name,truth):
 checks.append({'check':name,'passed':bool(truth)})
 if not truth: raise AssertionError(name)
def write(df,name):df.to_csv(OUT/name,sep='\t',index=False)
manifest=pd.read_csv(IN/'FILE_MANIFEST.tsv',sep='\t')
check('Release manifest hash',hashlib.sha256((IN/'FILE_MANIFEST.tsv').read_bytes()).hexdigest()=='dbec896bb3e82303b8a2aa2623a7b2436a5c2b564239fcabb68b8949e2072ffe')
for name in ['metadata/samples.csv','indices/MHI_calibration.csv','field/config/sitios_estadios.csv','field/datos/Bacterias_Fisicos_y_nutrientes.xlsx']:
 p=IN/name; ref=manifest.set_index('path').loc[name]
 check('Input hash '+name,hashlib.sha256(p.read_bytes()).hexdigest()==ref.sha256 and p.stat().st_size==ref.bytes)
m=pd.read_csv(IN/'metadata/samples.csv'); cal=pd.read_csv(IN/'indices/MHI_calibration.csv')
check('Cohort 51 samples/17 complete profiles',len(m)==51 and m.sample_id.nunique()==51 and m.profile_id.nunique()==17 and (m.groupby('profile_id').depth_cm.apply(lambda x:set(x)=={5,20,40})).all())
check('No missing environmental predictors',m[VARS].notna().all().all())
mapping=pd.read_csv(IN/'field/config/sitios_estadios.csv')
p=pd.read_excel(IN/'field/datos/Bacterias_Fisicos_y_nutrientes.xlsx',sheet_name='Fisicoquimicos')
n=pd.read_excel(IN/'field/datos/Bacterias_Fisicos_y_nutrientes.xlsx',sheet_name='Nutrientes')
check('Workbook dimensions',p.shape==(228,17) and n.shape==(171,40))
conv=[p.iloc[:,15]-p.iloc[:,14]-235,n.iloc[:,14]-n.iloc[:,11]*n.iloc[:,13]*3.2857,
 n.iloc[:,24]-n.iloc[:,21]*24/n.iloc[:,22],n.iloc[:,25]-n.iloc[:,24]*1.2143,
 n.iloc[:,26]-n.iloc[:,25]*.944,n.iloc[:,32]-n.iloc[:,29]*n.iloc[:,31],n.iloc[:,38]-n.iloc[:,35]*n.iloc[:,37]]
check('Seven upstream conversion identities',all(x.abs().max()<=1e-8 for x in conv))
def ids(d):
 z=d.iloc[:,[0,8,9,10]].copy();z.columns=['locality','local_site','core','depth_label']
 return z.map(lambda x:str(x).strip())
physical=ids(p).assign(temperature=p.iloc[:,11],salinity=p.iloc[:,12],pH=p.iloc[:,13],redox=p.iloc[:,15])
nutrient=ids(n).assign(nitrite_N=n.iloc[:,11]*n.iloc[:,13],nitrate_N=n.iloc[:,17],ammoniacal_N=n.iloc[:,24],phosphate=n.iloc[:,32],sulfide=n.iloc[:,38])
physical=physical[physical.depth_label!='Sup']
f=physical.merge(nutrient,on=['locality','local_site','core','depth_label'],validate='one_to_one').merge(mapping,on=['locality','local_site'],validate='many_to_one')
f['depth_cm']=f.depth_label.astype(int)
check('171 observations: 19 plots x 3 cores x 3 depths',len(f)==171 and f.site_id.nunique()==19 and f.groupby(['site_id','depth_cm']).size().eq(3).all() and f[FIELD].notna().all().all())
g=f.groupby(['site_id','locality','stage','depth_cm','matched_51'],as_index=False)[FIELD].mean()
g=g.merge(m[['sample_id','profile_id','depth_cm']],left_on=['site_id','depth_cm'],right_on=['profile_id','depth_cm'],how='left',validate='one_to_one')
g51=g[g.matched_51==1].set_index('sample_id').loc[m.sample_id].reset_index()
check('Sample/locality/depth matching',g51.locality.equals(m.locality) and g51.depth_cm.equals(m.depth_cm))
for a,b in [('salinity','salinity_ups'),('temperature','temperature_c'),('pH','ph')]:
 check('Field means match metadata: '+a,np.allclose(g51[a],m[b],rtol=0,atol=1e-8))
redox_diff=pd.DataFrame({'sample_id':m.sample_id,'field_mean_mV':g51.redox,'metadata_mV':m.redox_shallow_mv})
redox_diff['difference_mV']=redox_diff.field_mean_mV-redox_diff.metadata_mV
write(redox_diff,'20_redox_reconciliation.tsv')
check('Redox agrees within recorded rounding (0.05 mV)',redox_diff.difference_mV.abs().max()<=.05)
cal_join=cal.assign(site_id=cal.sample_id.str.rsplit('_',n=1).str[0]).merge(g[['site_id','depth_cm','salinity']],on=['site_id','depth_cm'],validate='one_to_one')
check('Calibration salinity matches 57 field means',len(cal_join)==57 and np.allclose(cal_join.salinity,cal_join.salinity_ups,rtol=0,atol=1e-8))
scale={v:float(g51[v].median()) for v in FIELD[4:]}
scaled=g51.copy()
for v in FIELD[4:]:scaled[v]=scaled[v]/scale[v]
write(f,'20_field_observations_171.tsv');write(g,'20_field_means_57.tsv');write(g51,'20_field_means_51.tsv');write(scaled,'20_field_scaled_51.tsv')
write(pd.DataFrame([{'variable':k,'cohort_median_divisor':v,'display_unit':'relative to cohort median; assay units unresolved'} for k,v in scale.items()]),'20_nutrient_scaling.tsv')
summ=[]
for (loc,depth),d in scaled.groupby(['locality','depth_cm']):
 for v in FIELD:
  summ.append({'locality':loc,'depth_cm':depth,'variable':v,'n_profiles':len(d),
  'median':d[v].median(),'q25':d[v].quantile(.25),'q75':d[v].quantile(.75),'min':d[v].min(),'max':d[v].max()})
summary=pd.DataFrame(summ);write(summary,'20_locality_depth_summary.tsv')
direction=[]
for loc in LOC:
 for v in FIELD:
  wide=g51[g51.locality==loc].pivot(index='site_id',columns='depth_cm',values=v);delta=wide[40]-wide[5]
  direction.append({'locality':loc,'variable':v,'n_profiles':len(delta),'increase':sum(delta>0),'decrease':sum(delta<0),'ties':sum(delta==0),'median_paired_change':delta.median()/(scale.get(v,1))})
write(pd.DataFrame(direction),'20_paired_depth_directions.tsv')
write(scaled.groupby(['locality','stage','depth_cm'],as_index=False)[FIELD].mean(),'20_stage_depth_means_descriptive.tsv')
write(g51.groupby(['locality','stage']).site_id.nunique().reset_index(name='n_profiles'),'20_design_counts.tsv')
write(scaled.groupby(['locality','stage','depth_cm'])[FIELD].mean().groupby(['locality','depth_cm']).mean().reset_index(),'20_stage_balanced_means.tsv')
check('Remote covariates constant across depths',(m.groupby('profile_id')[VARS[:10]].nunique().max()<=1).all())
def pca(frame,cols,anchor=None):
 x=frame[cols].astype(float);x=x.loc[:,(x.isna().mean()<=.2)&(x.notna().sum()>=5)&(x.std()>0)]
 x=x.fillna(x.median());z=(x-x.mean())/x.std(ddof=1)
 u,s,vt=np.linalg.svd(z.to_numpy(),full_matrices=False);rot=vt.T
 sign=np.sign(rot[np.argmax(abs(rot),axis=0),np.arange(rot.shape[1])]);sign[sign==0]=1
 if anchor:sign[0]=anchor[1]*np.sign(rot[list(x.columns).index(anchor[0]),0])
 rot*=sign;score=u*s*sign;fraction=s*s/sum(s*s)
 return score,rot,fraction,list(x.columns)
axisdef=[];scores=m[['sample_id','profile_id','locality','restoration4','depth_cm']].copy()
for block,cols in BLOCKS.items():
 sc,ro,fr,cn=pca(m,cols,ANCHORS[block]);scores[block+'_PC1']=sc[:,0];scores[block+'_PC2']=sc[:,1]
 for j,v in enumerate(cn):axisdef.append({'block':block,'variable':v,'loading_PC1':ro[j,0],'loading_PC2':ro[j,1],'fraction_PC1':fr[0],'fraction_PC2':fr[1]})
write(pd.DataFrame(axisdef),'20_block_PCA_loadings.tsv');write(scores,'20_block_PCA_scores.tsv')
write(scores.groupby(['locality','depth_cm'],as_index=False).median(numeric_only=True),'20_block_PCA_locality_medians.tsv')
sc,ro,fr,cn=pca(m,[v for v in VARS if v!='shdi'])
write(pd.DataFrame(ro,index=cn,columns=['PC'+str(i+1) for i in range(len(cn))]).rename_axis('variable').reset_index(),'20_ECI_loadings.tsv')
eciscores=m[['sample_id','profile_id','locality','restoration4','depth_cm']].copy()
for i in range(3):eciscores['PC'+str(i+1)]=sc[:,i]
write(eciscores,'20_ECI_scores.tsv')
write(pd.DataFrame({'PC':range(1,len(fr)+1),'fraction':fr}),'20_ECI_variance.tsv')
field_input=g[FIELD].copy()
for v in FIELD[4:]:field_input[v]=np.arcsinh(field_input[v]/f.loc[f[v]>0,v].median())
scf,rof,frf,cnf=pca(field_input,FIELD)
fs=g[['site_id','locality','stage','depth_cm','matched_51']].copy();fs['PC1']=scf[:,0];fs['PC2']=scf[:,1]
write(fs,'20_field_PCA_scores_57.tsv')
write(pd.DataFrame({'variable':FIELD,'loading_PC1':rof[:,0],'loading_PC2':rof[:,1],'fraction_PC1':frf[0],'fraction_PC2':frf[1]}),'20_field_PCA_loadings.tsv')
write(field_input,'20_field_PCA_transformed_input.tsv')
# Summaries of landscape predictors use one row per profile.
remote=m.drop_duplicates('profile_id')
write(remote[['profile_id','locality','restoration4']+VARS[:10]],'20_landscape_profiles_17.tsv')
write(remote.groupby('locality')[VARS[:10]].agg(['median','min','max']).stack(level=0,future_stack=True).rename_axis(['locality','variable']).reset_index(),'20_landscape_summary.tsv')
# Reference contrasts are within locality and depth, descriptive, not inferential.
refs=scaled[scaled.stage=='Conserved'].set_index(['locality','depth_cm'])
contrasts=[]
for _,row in scaled[scaled.stage!='Conserved'].iterrows():
 ref=refs.loc[(row.locality,row.depth_cm)]
 for v in FIELD:contrasts.append({'sample_id':row.sample_id,'profile_id':row.site_id,'locality':row.locality,'stage':row.stage,'depth_cm':row.depth_cm,'variable':v,'value':row[v],'reference':ref[v],'difference':row[v]-ref[v]})
write(pd.DataFrame(contrasts),'20_local_reference_contrasts.tsv')
# Publication-quality descriptive graphics, preserving measured depths.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
pv=['salinity','redox','pH','ammoniacal_N','phosphate','sulfide']
labels=['Salinidad práctica','Potencial redox (mV)','pH','N amoniacal / mediana','Fosfato / mediana','Sulfuro / mediana']
fig,axes=plt.subplots(3,6,figsize=(14.2,7.5),sharey=True,layout='constrained')
for i,loc in enumerate(LOC):
 dd=scaled[scaled.locality==loc]
 for j,(v,label) in enumerate(zip(pv,labels)):
  ax=axes[i,j]
  for site,part in dd.groupby('site_id'):
   part=part.sort_values('depth_cm');con=part.stage.iloc[0]=='Conserved'
   ax.plot(part[v],part.depth_cm,color='#172b34' if con else COLORS[loc],alpha=1 if con else .28,lw=1.8 if con else .7,ls='--' if con else '-',marker='s' if con else None,ms=3,zorder=2 if con else 1)
  med=dd.groupby('depth_cm')[v].median();ax.plot(med.values,med.index,color=COLORS[loc],lw=2.2,marker='o',ms=4,zorder=3)
  ax.set_ylim(43,2);ax.set_yticks([5,20,40]);ax.grid(axis='y',alpha=.15)
  vals=scaled[v];pad=max((vals.max()-vals.min())*.04,.02);ax.set_xlim(vals.min()-pad,vals.max()+pad)
  if i==0:ax.set_title(label,fontweight='bold',pad=10)
  if j==0:ax.set_ylabel(('Ciudad del Carmen' if loc=='Carmen' else loc)+'\nProfundidad nominal (cm)',fontweight='bold')
fig.suptitle('Ambiente medido en los 17 perfiles con metagenoma',fontsize=14,fontweight='bold')
fig.legend(handles=[Line2D([0],[0],color='gray',lw=.8,alpha=.5,label='Parcela'),Line2D([0],[0],color='gray',lw=2.2,marker='o',label='Mediana por localidad'),Line2D([0],[0],color='#172b34',lw=1.8,ls='--',marker='s',label='Referencia conservada local')],loc='outside lower center',ncol=3,frameon=False)
for ext in ['png','pdf','svg']:fig.savefig(OUT/('20_perfiles_ambientales_V2.'+ext),dpi=350,bbox_inches='tight')
plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(11.4,5.1),layout='constrained')
for ax,dat,perc,title,loadcols in [(axs[0],eciscores,fr,'PCA global ECI: 18 variables, 51 horizontes',(ro,cn)),(axs[1],fs,frf,'PCA de campo: 9 variables, 57 horizontes',(rof,FIELD))]:
 for loc in LOC:
  dd=dat[dat.locality==loc];pk='profile_id' if 'profile_id' in dat else 'site_id'
  for _,part in dd.groupby(pk):
   part=part.sort_values('depth_cm');ax.plot(part.PC1,part.PC2,color=COLORS[loc],alpha=.22,lw=.7)
  for depth,mark in [(5,'o'),(20,'s'),(40,'^')]:
   part=dd[dd.depth_cm==depth]
   ax.scatter(part.PC1,part.PC2,c=COLORS[loc],marker=mark,s=32,edgecolor='white',lw=.35)
 if 'matched_51' in dat:
  z=dat[dat.matched_51==0];ax.scatter(z.PC1,z.PC2,s=70,facecolor='none',edgecolor='black',lw=.8)
 ax.axhline(0,color='.85',lw=.6);ax.axvline(0,color='.85',lw=.6)
 ax.set_xlabel(f'PC1 ({perc[0]*100:.1f}%)');ax.set_ylabel(f'PC2 ({perc[1]*100:.1f}%)');ax.set_title(title,fontweight='bold',fontsize=10)
fig.legend(handles=[Line2D([0],[0],marker='o',lw=0,color=COLORS[l],label='Ciudad del Carmen' if l=='Carmen' else l) for l in LOC]+[Line2D([0],[0],marker=m,lw=0,color='.4',label=f'{d} cm') for d,m in [(5,'o'),(20,'s'),(40,'^')]]+[Line2D([0],[0],marker='o',lw=0,markerfacecolor='none',markeredgecolor='black',label='Parcela sin metagenoma (panel derecho)')],loc='outside lower center',ncol=4,frameon=False)
for ext in ['png','pdf','svg']:fig.savefig(OUT/('20_PCA_ambientales_V2.'+ext),dpi=350,bbox_inches='tight')
plt.close(fig)
(OUT/'20_validation.json').write_text(json.dumps({'all_passed':all(x['passed'] for x in checks),'checks':checks,'new_inferential_tests':False,'nutrient_display':'cohort-median scaled','landscape_independent_units':17,'field_campaign_plots':19,'sequenced_plots':17,'salinity_corrected_release':'0.5.0'},indent=2)+'\n')
print('COMPLETED',len(checks),'checks; descriptive outputs:',OUT)
print(pd.DataFrame(axisdef).groupby('block').fraction_PC1.first().round(4).to_string())
print('Global ECI PC1,PC2',fr[:2]);print('Field PCA PC1,PC2',frf[:2])
