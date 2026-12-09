#!/usr/bin/env python3
"""Plot environmental ordinations using the manuscript V2 aesthetics."""
from pathlib import Path
import argparse,json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run',type=Path,required=True);p.add_argument('--aesthetics',type=Path,required=True);a=p.parse_args();OUT=a.run
style=json.loads(a.aesthetics.read_text());C=style['stage_colors'];LC=style['locality_colors'];MK=style['locality_markers_matplotlib'];ST=list(C);LOCS=['Carmen','Cozumel','Tuxpan']
LABELS={'temperature_c':'Temperature','salinity_ups':'Salinity','ph':'pH','redox_shallow_mv':'Redox',
'n_no2_umol_l':'Nitrite','n_no3_umol_l':'Nitrate','n_nh4plus_umol_l':'Ammoniacal N','p_po4_3_umol_l':'Phosphate','s_2_umol':'Sulfide',
'shdi':'Landscape diversity','ndvi_p50':'NDVI median','ndvi_sd':'NDVI dispersion','ndwi_p50':'NDWI median','ndwi_sd':'NDWI dispersion','mndwi_p50':'MNDWI median','mndwi_sd':'MNDWI dispersion','water_prop_mndwi':'Water proportion','ndmi_p50':'NDMI median','ndmi_sd':'NDMI dispersion','field_inundation_cm':'Instantaneous inundation'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#25343e','text.color':'#25343e','pdf.fonttype':42,'svg.fonttype':'none'})
def read(name):return pd.read_csv(OUT/('22_'+name+'.csv'))
def size(depth):return ((2.5+2.3*np.sqrt((np.asarray(depth)-5)/35))*72/25.4)**2
def save(fig,name):
 for ext in ['png','pdf','svg']:fig.savefig(OUT/(name+'.'+ext),dpi=350,facecolor='white',bbox_inches='tight')
 plt.close(fig)
def panel(ax,name,axes=(1,2),color='stage',label=False,lines=True):
 d=read(name+'_scores');v=read(name+'_variance').fraction.to_numpy();x,y=['PC'+str(i) for i in axes]
 if lines and 'depth_cm' in d:
  for _,g in d.groupby('profile_id'):
   g=g.sort_values('depth_cm');ax.plot(g[x],g[y],color='#9da6aa',lw=.65,alpha=.6,zorder=1)
 for loc in LOCS:
  g=d[d.locality==loc];colors=g.restoration4.map(C) if color=='stage' else [LC[loc]]*len(g)
  ax.scatter(g[x],g[y],s=size(g.depth_cm) if 'depth_cm' in g else 65,c=colors,marker=MK[loc],edgecolors='#25343e',lw=.65,alpha=.94,zorder=3)
 if label:
  labels=d[d.depth_cm==40] if 'depth_cm' in d else d
  for r in labels.itertuples():
   offset={'CC3':(-18,-13),'TX4':(4,7),'TX6':(-17,-13),'CZ4':(4,5),'CC1':(-20,7),'CC6':(4,-1)}.get(r.profile_id,(4,4)) if name=='sediment_locality_adjusted' else ({'CZ2':(4,8),'CZ4':(-18,-10)}.get(r.profile_id,(4,4)) if name=='landscape_profiles' else (4,4))
   ax.annotate(r.profile_id,(getattr(r,x),getattr(r,y)),xytext=offset,textcoords='offset points',fontsize=7,zorder=4)
 ax.axhline(0,c='#d6dce0',lw=.65,zorder=0);ax.axvline(0,c='#d6dce0',lw=.65,zorder=0)
 ax.set_xlabel(f'{x} ({v[axes[0]-1]*100:.1f}%)');ax.set_ylabel(f'{y} ({v[axes[1]-1]*100:.1f}%)');ax.margins(.15);ax.set_aspect('equal',adjustable='datalim')
 return d
def legends(fig,depth=True,local_colors=False):
 stages=[Line2D([],[],marker='o',color='none',markerfacecolor=C[s],markeredgecolor='#25343e',markersize=6,label=s.replace(' restoration','')) for s in ST]
 fig.legend(handles=stages,loc='lower center',bbox_to_anchor=(.5,.039 if depth else .018),ncol=5,frameon=False,title='Restoration stage',title_fontsize=9,fontsize=8)
 handles=[Line2D([],[],marker=MK[l],color='none',markerfacecolor=LC[l] if local_colors else '#d9dfe2',markeredgecolor='#25343e',markersize=6,label=l) for l in LOCS]
 if depth:handles += [Line2D([],[],marker='o',color='none',markerfacecolor='#a4aeb4',markeredgecolor='#25343e',markersize=np.sqrt(size([z])[0]),label=f'{z} cm') for z in [5,20,40]]
 fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,-.009 if depth else -.025),ncol=6 if depth else 3,frameon=False,fontsize=8)
def subtitle(ax,text):ax.text(0,1.01,text,transform=ax.transAxes,fontsize=8,va='bottom',color='#58666e')
primary=read('primary_tests').set_index('test')
fig,axs=plt.subplots(2,2,figsize=(12,10));fig.subplots_adjust(left=.08,right=.97,top=.92,bottom=.16,hspace=.37,wspace=.27)
panel(axs[0,0],'sediment_51',color='locality');axs[0,0].set_title('A  Sediment environments by locality',loc='left',fontweight='bold',pad=22)
subtitle(axs[0,0],'51 horizons · lines connect depths within a plot')
panel(axs[0,1],'sediment_51',color='stage');axs[0,1].set_title('B  The same PCA, coloured by stage',loc='left',fontweight='bold',pad=22)
subtitle(axs[0,1],'Same coordinates and axis limits as panel A')
axs[0,1].set_xlim(axs[0,0].get_xlim());axs[0,1].set_ylim(axs[0,0].get_ylim())
panel(axs[1,0],'sediment_locality_adjusted',color='stage',label=True,lines=False);axs[1,0].set_title('C  Profile means after locality adjustment',loc='left',fontweight='bold',pad=22)
r=primary.loc['sediment_stage'];subtitle(axs[1,0],f'17 plots · stage test: R² = {r.R2_total:.3f}; Holm P = {r.p_Holm_4:.4f}')
loads=read('sediment_51_loadings');order=list(LABELS)[:9];matrix=loads.pivot(index='variable',columns='axis',values='correlation').loc[order,['PC1','PC2','PC3']]
ax=axs[1,1];im=ax.imshow(matrix,cmap='RdBu_r',vmin=-1,vmax=1,aspect='auto');ax.set_xticks(range(3),matrix.columns);ax.set_yticks(range(9),[LABELS[v] for v in order]);ax.tick_params(labelsize=8)
for i in range(9):
 for j in range(3):ax.text(j,i,f'{matrix.iloc[i,j]:.2f}',ha='center',va='center',fontsize=8,color='white' if abs(matrix.iloc[i,j])>.65 else '#25343e')
ax.set_title('D  Variables defining the sediment axes',loc='left',fontweight='bold',pad=22);subtitle(ax,'Correlation with PC scores; all nine variables retained')
fig.colorbar(im,ax=ax,fraction=.045,pad=.025,label='Variable–axis correlation');legends(fig,depth=True,local_colors=True)
fig.suptitle('Environmental differentiation across mangrove restoration conditions',fontsize=14,fontweight='bold',y=.985)
save(fig,'22_PCA_sediment_main')
# PC3 captures a different dimension, including the date-confounded temperature.
fig,axs=plt.subplots(1,2,figsize=(12,5.6));fig.subplots_adjust(left=.08,right=.97,top=.87,bottom=.25,wspace=.27)
panel(axs[0],'sediment_51',(1,3),'locality',label=False);panel(axs[1],'sediment_51',(2,3),'stage',label=False)
axs[0].set_title('A  PC1–PC3 · localities',loc='left',fontweight='bold',pad=12);axs[1].set_title('B  PC2–PC3 · restoration stages',loc='left',fontweight='bold',pad=12)
legends(fig,True,True);save(fig,'22_PCA_sediment_PC3')
# Landscape and the integrated alternative remain plot-level analyses.
fig,axs=plt.subplots(1,3,figsize=(15,5.6));fig.subplots_adjust(left=.055,right=.99,top=.86,bottom=.24,wspace=.30)
panel(axs[0],'landscape_profiles',color='stage',label=True,lines=False);axs[0].set_title('A  Landscape and inundation',loc='left',fontweight='bold',pad=24)
r=primary.loc['landscape_stage'];subtitle(axs[0],f'11 variables · stage Holm P = {r.p_Holm_4:.4f}')
panel(axs[1],'landscape_locality_adjusted',color='stage',label=True,lines=False);axs[1].set_title('B  Landscape after locality adjustment',loc='left',fontweight='bold',pad=24);subtitle(axs[1],'17 plots · nuisance locality means removed')
panel(axs[2],'integrated_balanced',color='stage',label=True,lines=False);axs[2].set_title('C  Integrated environmental view',loc='left',fontweight='bold',pad=24);subtitle(axs[2],'20 variables · three equally weighted domains')
legends(fig,False,False);save(fig,'22_PCA_landscape_integrated')
# Stage means are adjusted, descriptive summaries; no pairwise significance claims.
d=read('stage_adjusted_means');tests=read('variable_stage_tests').set_index('variable')
fig,axs=plt.subplots(1,2,figsize=(12,6.4),gridspec_kw={'width_ratios':[9,11]});fig.subplots_adjust(left=.18,right=.98,top=.83,bottom=.27,wspace=.12)
for ax,domain in zip(axs,['sediment','landscape']):
 dd=d[d.domain==domain];order=[v for v in LABELS if v in dd.variable.values];z=dd.pivot(index='stage',columns='variable',values='adjusted_mean').loc[ST,order]
 im=ax.imshow(z,cmap='RdBu_r',vmin=-1.8,vmax=1.8,aspect='auto')
 ax.set_xticks(range(len(order)),[LABELS[v]+(' *' if tests.loc[v,'q_BH_20']<.05 else '') for v in order],rotation=50,ha='right',fontsize=8)
 ax.set_yticks(range(5),[s.replace(' restoration','') for s in ST] if domain=='sediment' else [])
 for i in range(5):
  for j in range(len(order)):ax.text(j,i,f'{z.iloc[i,j]:.1f}',ha='center',va='center',fontsize=7,color='white' if abs(z.iloc[i,j])>1.2 else '#25343e')
 ax.set_title('Sediment profile means' if domain=='sediment' else 'Landscape and inundation',fontweight='bold',pad=12)
 if domain=='sediment':
  for tick,s in zip(ax.get_yticklabels(),ST):tick.set_bbox(dict(facecolor=C[s],edgecolor='none',pad=3))
cbax=fig.add_axes([.36,.94,.38,.025]);fig.colorbar(im,cax=cbax,orientation='horizontal',label='Locality-adjusted mean in standardized environmental units')
fig.text(.18,.02,'* Exploratory stage test: BH across 20 variables < 0.05. Colours inside the heatmap encode values, not stage.\nEqual weight to each locality; these are adjusted means, not temporal trajectories or pairwise tests.',fontsize=8)
save(fig,'22_stage_environment_adjusted_means')
# All-variable correlation diagnostics and dispersion display.
fig,axs=plt.subplots(1,2,figsize=(13,6.2));fig.subplots_adjust(left=.14,right=.96,top=.89,bottom=.29,wspace=.38)
for ax,domain in zip(axs,['sediment','landscape']):
 z=read(domain+'_correlations').set_index('variable');labels=[LABELS[v] for v in z.index];im=ax.imshow(z,cmap='RdBu_r',vmin=-1,vmax=1)
 ax.set_xticks(range(len(z)),labels,rotation=55,ha='right',fontsize=7);ax.set_yticks(range(len(z)),labels,fontsize=7);ax.set_title(domain.title()+' variable correlations',fontweight='bold',pad=12)
fig.colorbar(im,ax=axs,fraction=.02,pad=.025,label='Pearson correlation after transformation');save(fig,'22_environment_correlation_diagnostics')
var=read('sediment_51_variance');fig,ax=plt.subplots(figsize=(6.5,4));ax.bar(np.arange(1,len(var)+1),var.fraction*100,color='#608b8b');ax.plot(np.arange(1,len(var)+1),var.cumulative_fraction*100,marker='o',color='#25343e');ax.set_xticks(range(1,10));ax.set_xlabel('Principal component');ax.set_ylabel('Explained variance (%)');ax.set_title('Sediment PCA: axis and cumulative variance',fontweight='bold');save(fig,'22_sediment_scree')
print('Six figure sets saved using the V2 aesthetic manifest')
