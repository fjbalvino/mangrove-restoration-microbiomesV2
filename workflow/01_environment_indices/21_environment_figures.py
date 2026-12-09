from pathlib import Path
import argparse, hashlib
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from metadata_current import load_current_metadata
parser=argparse.ArgumentParser(description='Plot all environmental variables with their measurement levels; no inferential tests.')
parser.add_argument('--metadata',type=Path,required=True)
parser.add_argument('--field-scaled',type=Path,required=True,help='20_field_scaled_51.tsv from verified script 20')
parser.add_argument('--manifest',type=Path)
parser.add_argument('--out',type=Path,required=True)
args=parser.parse_args()
OUT=args.out
if not OUT.name.startswith('21_'):parser.error('Output directory must start with 21_')
if OUT.exists():parser.error('Output exists; choose a new directory')
m=load_current_metadata(args.metadata,args.manifest).reset_index(drop=True)
expected_field_sha='f378576685b3c40f6237a749c3afdeb7a2ff9a617638c2605755791a8f263f41'
if hashlib.sha256(args.field_scaled.read_bytes()).hexdigest()!=expected_field_sha:raise ValueError('Field summary differs from reviewed script 20 output')
scaled=pd.read_csv(args.field_scaled,sep='\t')
if scaled.sample_id.duplicated().any() or set(scaled.sample_id)!=set(m.sample_id):raise ValueError('Field sample identities differ')
check=scaled.set_index('sample_id').loc[m.sample_id]
for a,b in [('salinity','salinity_ups'),('pH','ph'),('temperature','temperature_c'),('redox','redox_shallow_mv')]:
 if not np.allclose(check[a],m[b],rtol=0,atol=.05 if a=='redox' else 1e-8):raise ValueError('Field mismatch: '+a)
if not np.array_equal(check.depth_cm,m.depth_cm) or not np.array_equal(check.site_id,m.profile_id):raise ValueError('Field profile/depth mismatch')
OUT.mkdir(parents=True)
colors={'Tuxpan':'#397c91','Cozumel':'#ad8134','Carmen':'#52856e'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
vars=['temperature','salinity','pH','redox','nitrite_N','nitrate_N','ammoniacal_N','phosphate','sulfide']
labels=['Temperatura (°C)','Salinidad práctica','pH','Potencial redox (mV)','Nitrito / mediana','Nitrato / mediana','N amoniacal / mediana','Fosfato / mediana','Sulfuro / mediana']
for loc in colors:
 fig,axes=plt.subplots(3,3,figsize=(10.6,8.5),layout='constrained',sharey=True)
 d=scaled[scaled.locality==loc]
 for ax,v,label in zip(axes.flat,vars,labels):
  for site,part in d.groupby('site_id'):
   part=part.sort_values('depth_cm');ref=part.stage.iloc[0]=='Conserved'
   ax.plot(part[v],part.depth_cm,color='#172b34' if ref else colors[loc],ls='--' if ref else '-',marker='s' if ref else None,ms=3,alpha=1 if ref else .4,lw=1.4 if ref else .8)
  med=d.groupby('depth_cm')[v].median();ax.plot(med,med.index,lw=2.2,marker='o',ms=4,color=colors[loc])
  q=d.groupby('depth_cm')[v].quantile([.25,.75]).unstack();ax.fill_betweenx(q.index,q[.25],q[.75],color=colors[loc],alpha=.1)
  lo,hi=scaled[v].min(),scaled[v].max();pad=max((hi-lo)*.05,.02);ax.set_xlim(lo-pad,hi+pad);ax.set_ylim(43,2);ax.set_yticks([5,20,40]);ax.set_xlabel(label);ax.grid(axis='y',alpha=.2)
 for ax in axes[:,0]:ax.set_ylabel('Profundidad nominal (cm)')
 title='Ciudad del Carmen' if loc=='Carmen' else loc
 fig.suptitle(title+' · nueve variables medidas en los horizontes',fontweight='bold',fontsize=15)
 fig.legend(handles=[Line2D([0],[0],color=colors[loc],alpha=.4,lw=.8,label='Parcela'),Line2D([0],[0],color=colors[loc],lw=2.2,marker='o',label='Mediana; sombra = IQR'),Line2D([0],[0],color='#172b34',ls='--',marker='s',label='Referencia conservada local')],loc='outside lower center',ncol=3,frameon=False)
 for ext in ['png','pdf','svg']:fig.savefig(OUT/f'21_perfiles_{loc}.{ext}',dpi=250,bbox_inches='tight')
 plt.close(fig)
profiles=m.drop_duplicates('profile_id').sort_values(['locality','profile_id'])
remote=['shdi','ndvi_p50','ndvi_sd','ndwi_p50','ndwi_sd','mndwi_p50','mndwi_sd','water_prop_mndwi','ndmi_p50','ndmi_sd']
z=(profiles[remote]-profiles[remote].mean())/profiles[remote].std(ddof=1)
fig,ax=plt.subplots(figsize=(10,7.1),layout='constrained');im=ax.imshow(z,cmap='RdBu_r',vmin=-2.5,vmax=2.5,aspect='auto')
ax.set_xticks(range(10),['SHDI','NDVI p50','NDVI SD','NDWI p50','NDWI SD','MNDWI p50','MNDWI SD','Agua MNDWI','NDMI p50','NDMI SD'],rotation=45,ha='right')
stage={'Degraded':'D','Early restoration':'E','Intermediate restoration':'I','Advanced restoration':'A','Conserved':'C'}
ax.set_yticks(range(17),[f'{r.profile_id} · {stage[r.restoration4]}' for r in profiles.itertuples()])
ax.set_title('Contexto de paisaje · 17 parcelas independientes',fontweight='bold',pad=12)
fig.colorbar(im,ax=ax,label='Desviaciones estándar respecto a las 17 parcelas',shrink=.75)
fig.supxlabel('D = degradado; E = temprano; I = intermedio; A = avanzado; C = conservado',fontsize=9)
for ext in ['png','pdf','svg']:fig.savefig(OUT/f'21_contexto_paisaje.{ext}',dpi=250,bbox_inches='tight')
plt.close(fig)
vs=['field_sup_temperature_c','field_sup_salinity_ups','field_sup_ph','field_sup_redox_mv','field_inundation_cm']
labs=['Temperatura Sup (°C)','Salinidad Sup','pH Sup','Eh Sup (mV)','Inundación instantánea (cm)']
fig,axes=plt.subplots(1,5,figsize=(13,4),layout='constrained')
for ax,v,label in zip(axes,vs,labs):
 for i,loc in enumerate(colors):
  d=profiles[profiles.locality==loc];vals=d[v].dropna();offset=np.linspace(-.14,.14,len(vals));ax.scatter(np.full(len(vals),i)+offset,vals,color=colors[loc],s=28)
  ax.plot([i-.25,i+.25],[vals.median()]*2,color='black',lw=1.5)
 ax.set_title(label,fontsize=9);ax.set_xticks(range(3),['Tuxpan','Cozumel','Carmen'],rotation=40,ha='right');ax.grid(axis='y',alpha=.2)
fig.suptitle('Registro Sup del libro de campo: una media por parcela',fontweight='bold')
fig.supxlabel('Fisicoquímica Sup: Tuxpan n=5, Cozumel n=6, Carmen n=4. Inundación: 5, 6 y 6; no es hidroperiodo.',fontsize=9)
for ext in ['png','pdf','svg']:fig.savefig(OUT/f'21_registro_Sup.{ext}',dpi=250,bbox_inches='tight')
plt.close(fig)
print('Five figures generated; three locality profiles, landscape and Sup')
