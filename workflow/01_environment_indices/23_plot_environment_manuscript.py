#!/usr/bin/env python3
"""Manuscript environmental PCA: localities, adjusted stages and matching correlations."""
from pathlib import Path
import argparse,json,hashlib
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib.lines import Line2D

ORDER=['temperature_c','salinity_ups','ph','redox_shallow_mv','n_no2_umol_l','n_no3_umol_l','n_nh4plus_umol_l','p_po4_3_umol_l','s_2_umol']
LABELS=['Temperature','Salinity','pH','Eh','Nitrite','Nitrate','Ammoniacal N','Phosphate','Sulfide']

def main(run,aesthetics,out):
 out.mkdir(parents=True,exist_ok=True)
 cfg=json.loads(aesthetics.read_text());colors=cfg['stage_colors'];loccolors=cfg['locality_colors'];markers=cfg['locality_markers_matplotlib'];stages=list(colors)
 s=pd.read_csv(run/'22_sediment_locality_adjusted_scores.csv');loc=pd.read_csv(run/'22_sediment_profiles_scores.csv')
 variance=pd.read_csv(run/'22_sediment_locality_adjusted_variance.csv');locvar=pd.read_csv(run/'22_sediment_profiles_variance.csv')
 y=pd.read_csv(run/'22_sediment_locality_residuals_17.csv').set_index('profile_id').loc[s.profile_id,ORDER]
 means=pd.read_csv(run/'22_sediment_profile_means_17.csv').set_index('profile_id').loc[loc.profile_id,ORDER]
 assert len(s)==len(loc)==17 and s.profile_id.is_unique and loc.profile_id.is_unique
 assert s.profile_id.tolist()==loc.profile_id.tolist()
 assert s.groupby('restoration4').size().sort_values().tolist()==[3,3,3,3,5]
 assert loc.groupby('locality').size().to_dict()=={'Carmen':6,'Cozumel':6,'Tuxpan':5}
 assert np.max(np.abs(y.assign(locality=s.locality.to_numpy()).groupby('locality').mean().to_numpy()))<1e-10
 # Independently reconstruct the unadjusted profile PCA; preserve its original geometry.
 centered=means.to_numpy()-means.to_numpy().mean(0);u,singular,vt=np.linalg.svd(centered,full_matrices=False);scores=u*singular
 observed=loc[[f'PC{i}' for i in range(1,10)]].to_numpy()
 for k in range(9):assert min(np.max(abs(scores[:,k]-observed[:,k])),np.max(abs(scores[:,k]+observed[:,k])))<1e-9
 assert np.allclose(singular**2/sum(singular**2),locvar.fraction,atol=1e-10)
 load=pd.read_csv(run/'22_sediment_locality_adjusted_loadings.csv')
 corr=load.pivot(index='variable',columns='axis',values='correlation').loc[ORDER,['PC1','PC2','PC3']]
 actual=np.corrcoef(np.column_stack([y,s[['PC1','PC2','PC3']]]),rowvar=False)[:9,9:]
 assert np.allclose(actual,corr.to_numpy(),atol=1e-10)
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','axes.labelcolor':'#28333b','text.color':'#28333b'})
 fig=plt.figure(figsize=(9.3,7.65))
 gs=fig.add_gridspec(2,2,width_ratios=[1.85,1],left=.075,right=.965,bottom=.20,top=.925,wspace=.40,hspace=.48)
 axloc=fig.add_subplot(gs[0,0]);ax=fig.add_subplot(gs[1,0]);hx=fig.add_subplot(gs[:,1])
 radius2=-2*np.log(1-.68);ellipse_rows=[]
 def ellipses(axis,data,group,palette,panel):
  rows=[]
  for name in palette:
   g=data[data[group]==name];xy=g[['PC1','PC2']].to_numpy();mu=xy.mean(0);cov=np.cov(xy,rowvar=False,ddof=1)
   vals,vecs=np.linalg.eigh(cov);ix=np.argsort(vals)[::-1];vals=vals[ix];vecs=vecs[:,ix]
   assert len(g)>=3 and vals.min()>0
   angle=np.degrees(np.arctan2(vecs[1,0],vecs[0,0]));width,height=2*np.sqrt(radius2*vals)
   axis.add_patch(Ellipse(mu,width,height,angle=angle,facecolor=palette[name],edgecolor='none',alpha=.10,zorder=0))
   axis.add_patch(Ellipse(mu,width,height,angle=angle,facecolor='none',edgecolor=palette[name],lw=1.05,zorder=1))
   row={'panel':panel,'grouping':group,'group':name,'n_profiles':len(g),'PC1_centroid':mu[0],'PC2_centroid':mu[1],'cov_11':cov[0,0],'cov_12':cov[0,1],'cov_22':cov[1,1],'ellipse_width':width,'ellipse_height':height,'ellipse_angle_deg':angle,'normal_probability':.68,'mahalanobis_radius_squared':radius2}
   rows.append(row);ellipse_rows.append(row)
  return rows
 def points(axis,data,palette,group,centroids):
  for locality,marker in markers.items():
   g=data[data.locality==locality];axis.scatter(g.PC1,g.PC2,s=33,c=g[group].map(palette),marker=marker,edgecolor='#25343e',lw=.65,zorder=4)
  for r in centroids:axis.scatter(r['PC1_centroid'],r['PC2_centroid'],s=77,c=palette[r['group']],marker='D',edgecolor='#18222a',lw=1.05,zorder=5)
 def axes(axis,var):
  axis.axhline(0,color='#e0e5e8',lw=.6,zorder=-1);axis.axvline(0,color='#e0e5e8',lw=.6,zorder=-1)
  axis.set_aspect('equal',adjustable='datalim');axis.set_xlabel(f'PC1 ({100*var.fraction.iloc[0]:.1f}%)');axis.set_ylabel(f'PC2 ({100*var.fraction.iloc[1]:.1f}%)');axis.tick_params(labelsize=8)
 # Panel A intentionally retains locality variation; residualizing locality would erase it.
 locell=ellipses(axloc,loc,'locality',loccolors,'A');points(axloc,loc,loccolors,'locality',locell);axes(axloc,locvar)
 # Use ellipse extents in automatic limits, so no group contour is clipped.
 axloc.relim();axloc.update_datalim(loc[['PC1','PC2']].to_numpy());axloc.autoscale_view();axloc.margins(.16)
 axloc.set_title('A  Environmental differences among sites',loc='left',fontweight='bold',fontsize=10,pad=25)
 axloc.text(0,1.06,'17 profile means before locality adjustment',transform=axloc.transAxes,fontsize=8.5,color='#58666e')
 stageell=ellipses(ax,s,'restoration4',colors,'B');points(ax,s,colors,'restoration4',stageell)
 # Panel B retains the prior adjusted coordinates and the same nine vectors.
 scale=1.70;offsets={'Temperature':(-9,-5),'Salinity':(10,20),'pH':(-22,-21),'Eh':(-17,4),'Nitrite':(-25,5),'Nitrate':(22,16),'Ammoniacal N':(28,4),'Phosphate':(31,-16),'Sulfide':(38,-2)};vectors=[]
 for v,label in zip(ORDER,LABELS):
  tip=corr.loc[v,['PC1','PC2']].to_numpy()*scale
  ax.annotate('',xy=tip,xytext=(0,0),arrowprops={'arrowstyle':'-|>','color':'#515b62','lw':.75,'mutation_scale':7},zorder=2)
  ax.annotate('Temp.' if label=='Temperature' else label,xy=tip,xytext=offsets[label],textcoords='offset points',fontsize=8.5,ha='center',va='center',color='#333e45',arrowprops={'arrowstyle':'-','color':'#8d969b','lw':.45},bbox={'facecolor':'white','edgecolor':'none','pad':.8,'alpha':.9},zorder=6)
  vectors.append({'panel':'B','variable':v,'label':label,'PC1_r':corr.loc[v,'PC1'],'PC2_r':corr.loc[v,'PC2'],'common_display_multiplier':scale,'arrow_x':tip[0],'arrow_y':tip[1]})
 ax.set_xlim(-4.05,4.55);ax.set_ylim(-2.45,2.5);axes(ax,variance)
 ax.set_title('B  Restoration stages after locality adjustment',loc='left',fontweight='bold',fontsize=10,pad=25)
 ax.text(0,1.06,'17 profile means; locality means removed',transform=ax.transAxes,fontsize=8.5,color='#58666e')
 im=hx.imshow(corr,vmin=-1,vmax=1,cmap='RdBu_r',aspect='auto');hx.set_xticks(range(3),corr.columns,fontsize=8.5);hx.set_yticks(range(9),LABELS,fontsize=8.5)
 for i in range(9):
  for j in range(3):hx.text(j,i,f'{corr.iloc[i,j]:.2f}',ha='center',va='center',fontsize=8,color='white' if abs(corr.iloc[i,j])>.65 else '#25343e')
 hx.set_title('C  Variable–axis correlations',loc='left',fontweight='bold',fontsize=10,pad=25)
 hx.text(0,1.025,'Locality-adjusted PCA in panel B',transform=hx.transAxes,fontsize=8.5,color='#58666e')
 cb=fig.colorbar(im,ax=hx,fraction=.045,pad=.03);cb.set_ticks([-1,0,1]);cb.ax.tick_params(labelsize=8);cb.set_label('Correlation',fontsize=8.5)
 hs=[Line2D([],[],marker=markers[k],linestyle='none',markerfacecolor=loccolors[k],markeredgecolor='#25343e',markersize=5.5,label=k) for k in markers]
 hs.append(Line2D([],[],marker='D',linestyle='none',markerfacecolor='white',markeredgecolor='#18222a',markersize=6,label='Group centroid'))
 fig.legend(handles=hs,loc='lower center',bbox_to_anchor=(.5,.095),ncol=4,frameon=False,fontsize=8.5,title='Localities (panel A); shapes also identify localities in panel B',title_fontsize=8,handletextpad=.4,columnspacing=1.5)
 hs=[Line2D([],[],marker='o',linestyle='none',markerfacecolor=colors[k],markeredgecolor='#25343e',markersize=5.5,label=k.replace(' restoration','')) for k in stages]
 fig.legend(handles=hs,loc='lower center',bbox_to_anchor=(.5,.032),ncol=5,frameon=False,fontsize=8.5,title='Restoration stages (panel B)',title_fontsize=8,handletextpad=.4,columnspacing=1.4)
 fig.text(.5,.010,'Ellipses: descriptive 68% normal contours, not confidence intervals; 5–6 profiles per site, 3–5 per stage.',ha='center',fontsize=7.4,color='#58666e')
 for ext in ['png','pdf','svg']:fig.savefig(out/f'23_environment_manuscript.{ext}',dpi=450,bbox_inches='tight',facecolor='white')
 plt.close(fig)
 pd.DataFrame(ellipse_rows).to_csv(out/'23_centroids_ellipses.csv',index=False);pd.DataFrame(vectors).to_csv(out/'23_vectors.csv',index=False);corr.to_csv(out/'23_matching_axis_correlations.csv')
 inputs=['22_sediment_profiles_scores.csv','22_sediment_profiles_variance.csv','22_sediment_profile_means_17.csv','22_sediment_locality_adjusted_scores.csv','22_sediment_locality_adjusted_loadings.csv','22_sediment_locality_adjusted_variance.csv','22_sediment_locality_residuals_17.csv']
 provenance={'panels':{'A':'Unadjusted 17-profile PCA grouped by locality; no stage adjustment in the display','B':'Locality-residualized 17-profile PCA grouped by restoration stage','C':'Correlations for the adjusted PCA in B only'},'n_profiles':17,'variance_A_PC1_PC2':float(locvar.fraction.iloc[:2].sum()),'variance_B_PC1_PC2':float(variance.fraction.iloc[:2].sum()),'ellipses':'covariance(ddof=1); Mahalanobis radius sqrt(chi2_2(0.68)); fitted normal contour, no mean-confidence correction','centroids':'Arithmetic means of plotted profile scores within each displayed group; not model marginal means','depth':'Three horizons equally averaged within profile; no depth-size encoding of aggregated observations','inference':'Original analysis 22 unchanged; site display does not remove stage variation, but the reported locality test conditions on stage','inputs_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [*[run/name for name in inputs],aesthetics]}}
 (out/'23_figure_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n');print('Validated unadjusted profile PCA, adjusted correlations, 8 nonsingular ellipses and 9 vectors')
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run',type=Path,required=True);p.add_argument('--aesthetics',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();assert a.out.name.startswith('23_');main(a.run,a.aesthetics,a.out)
