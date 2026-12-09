#!/usr/bin/env python3
"""Compact manuscript PCA: locality-residualized profile means, descriptive ellipses and matching correlations."""
from pathlib import Path
import argparse,json,hashlib
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib.lines import Line2D
import matplotlib.patheffects as pe

def main(run,aesthetics,out):
 out.mkdir(parents=True,exist_ok=True)
 cfg=json.loads(aesthetics.read_text());stagecolors=cfg['stage_colors'];markers=cfg['locality_markers_matplotlib'];stages=list(stagecolors)
 s=pd.read_csv(run/'22_sediment_locality_adjusted_scores.csv');load=pd.read_csv(run/'22_sediment_locality_adjusted_loadings.csv');variance=pd.read_csv(run/'22_sediment_locality_adjusted_variance.csv')
 y=pd.read_csv(run/'22_sediment_locality_residuals_17.csv').set_index('profile_id').loc[s.profile_id]
 assert len(s)==17 and s.profile_id.is_unique
 assert np.max(np.abs(y.assign(locality=s.locality.to_numpy()).groupby('locality').mean().to_numpy()))<1e-10
 # Reconstruct the correlations from the displayed scores, not the 51-horizon PCA.
 corrs=np.corrcoef(np.column_stack([y,s[['PC1','PC2','PC3']]]),rowvar=False)[:9,9:]
 order=['temperature_c','salinity_ups','ph','redox_shallow_mv','n_no2_umol_l','n_no3_umol_l','n_nh4plus_umol_l','p_po4_3_umol_l','s_2_umol']
 labels=['Temperature','Salinity','pH','Eh','Nitrite','Nitrate','Ammoniacal N','Phosphate','Sulfide']
 corr=load.pivot(index='variable',columns='axis',values='correlation').loc[order,['PC1','PC2','PC3']]
 assert np.allclose(corrs,corr.to_numpy(),atol=1e-10)
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','axes.labelcolor':'#28333b','text.color':'#28333b'})
 fig=plt.figure(figsize=(9.3,5.05));gs=fig.add_gridspec(1,2,width_ratios=[1.85,1],left=.07,right=.96,bottom=.26,top=.86,wspace=.40);ax=fig.add_subplot(gs[0]);hx=fig.add_subplot(gs[1])
 ellipse_rows=[];radius2=-2*np.log(1-.68)
 for stage in stages:
  g=s[s.restoration4==stage];xy=g[['PC1','PC2']].to_numpy();mu=xy.mean(0);cov=np.cov(xy,rowvar=False,ddof=1);vals,vecs=np.linalg.eigh(cov);ix=np.argsort(vals)[::-1];vals=vals[ix];vecs=vecs[:,ix]
  assert len(g)>=3 and vals.min()>0
  angle=np.degrees(np.arctan2(vecs[1,0],vecs[0,0]));width,height=2*np.sqrt(radius2*vals)
  ax.add_patch(Ellipse(mu,width,height,angle=angle,facecolor=stagecolors[stage],edgecolor='none',alpha=.10,zorder=0))
  ax.add_patch(Ellipse(mu,width,height,angle=angle,facecolor='none',edgecolor=stagecolors[stage],lw=1.05,zorder=1))
  ellipse_rows.append({'stage':stage,'n_profiles':len(g),'PC1_centroid':mu[0],'PC2_centroid':mu[1],'cov_11':cov[0,0],'cov_12':cov[0,1],'cov_22':cov[1,1],'ellipse_width':width,'ellipse_height':height,'ellipse_angle_deg':angle,'normal_probability':.68,'mahalanobis_radius_squared':radius2})
 for loc,marker in markers.items():
  g=s[s.locality==loc];ax.scatter(g.PC1,g.PC2,s=34,c=g.restoration4.map(stagecolors),marker=marker,edgecolor='#25343e',lw=.65,zorder=4)
 for r in ellipse_rows:ax.scatter(r['PC1_centroid'],r['PC2_centroid'],s=78,c=stagecolors[r['stage']],marker='D',edgecolor='#18222a',lw=1.05,zorder=5)
 # All arrows share one multiplier. Labels may be offset; arrow endpoints are unchanged.
 scale=1.70
 offsets={'Temperature':(-9,-5),'Salinity':(10,20),'pH':(-22,-21),'Eh':(-17,4),'Nitrite':(-25,5),'Nitrate':(22,16),'Ammoniacal N':(28,4),'Phosphate':(31,-16),'Sulfide':(38,-2)}
 vectors=[]
 for v,label in zip(order,labels):
  tip=corr.loc[v,['PC1','PC2']].to_numpy()*scale
  ax.annotate('',xy=tip,xytext=(0,0),arrowprops={'arrowstyle':'-|>','color':'#515b62','lw':.75,'mutation_scale':7},zorder=2)
  dx,dy=offsets[label]
  ax.annotate('Temp.' if label=='Temperature' else label,xy=tip,xytext=(dx,dy),textcoords='offset points',fontsize=7.1,ha='center',va='center',color='#333e45',arrowprops={'arrowstyle':'-','color':'#8d969b','lw':.45},bbox={'facecolor':'white','edgecolor':'none','pad':.8,'alpha':.9},zorder=6)
  vectors.append({'variable':v,'label':label,'PC1_r':corr.loc[v,'PC1'],'PC2_r':corr.loc[v,'PC2'],'common_display_multiplier':scale,'arrow_x':tip[0],'arrow_y':tip[1]})
 ax.axhline(0,color='#e0e5e8',lw=.6,zorder=-1);ax.axvline(0,color='#e0e5e8',lw=.6,zorder=-1)
 ax.set_xlim(-4.05,4.55);ax.set_ylim(-2.45,2.5);ax.set_aspect('equal',adjustable='box',anchor='N');ax.set_xlabel(f'PC1 ({100*variance.fraction.iloc[0]:.1f}%)');ax.set_ylabel(f'PC2 ({100*variance.fraction.iloc[1]:.1f}%)')
 ax.set_title('A  Environmental differences among stages',loc='left',fontweight='bold',fontsize=9.4,pad=28)
 ax.text(0,1.06,'17 profile means after locality adjustment',transform=ax.transAxes,fontsize=8,color='#58666e')
 im=hx.imshow(corr,vmin=-1,vmax=1,cmap='RdBu_r',aspect='auto');hx.set_xticks(range(3),corr.columns,fontsize=8);hx.set_yticks(range(9),labels,fontsize=8)
 for i in range(9):
  for j in range(3):hx.text(j,i,f'{corr.iloc[i,j]:.2f}',ha='center',va='center',fontsize=7.6,color='white' if abs(corr.iloc[i,j])>.65 else '#25343e')
 hx.set_title('B  Variable–axis correlations',loc='left',fontweight='bold',fontsize=9.4,pad=28)
 hx.text(0,1.035,'Same locality-adjusted PCA',transform=hx.transAxes,fontsize=8,color='#58666e')
 cb=fig.colorbar(im,ax=hx,fraction=.045,pad=.03);cb.set_ticks([-1,0,1]);cb.ax.tick_params(labelsize=7);cb.set_label('Correlation',fontsize=8)
 hs=[Line2D([],[],marker='o',linestyle='none',markerfacecolor=stagecolors[k],markeredgecolor='#25343e',markersize=5.2,label=k.replace(' restoration','')) for k in stages]
 fig.legend(handles=hs,loc='lower center',bbox_to_anchor=(.5,.13),ncol=5,frameon=False,fontsize=8,handletextpad=.4,columnspacing=1.4)
 hs=[Line2D([],[],marker=markers[k],linestyle='none',markerfacecolor='#e1e6e8',markeredgecolor='#25343e',markersize=5.2,label=k) for k in markers]
 hs.append(Line2D([],[],marker='D',linestyle='none',markerfacecolor='white',markeredgecolor='#18222a',markersize=6,label='Stage centroid'))
 fig.legend(handles=hs,loc='lower center',bbox_to_anchor=(.5,.065),ncol=4,frameon=False,fontsize=7.7,handletextpad=.4,columnspacing=1.5)
 fig.text(.5,.025,'Ellipses describe 68% normal contours; they are not confidence intervals (3–5 profiles per stage).',ha='center',fontsize=7.2,color='#58666e')
 for ext in ['png','pdf','svg']:fig.savefig(out/f'23_environment_manuscript.{ext}',dpi=450,bbox_inches='tight',facecolor='white')
 plt.close(fig)
 pd.DataFrame(ellipse_rows).to_csv(out/'23_centroids_ellipses.csv',index=False);pd.DataFrame(vectors).to_csv(out/'23_vectors.csv',index=False)
 corr.to_csv(out/'23_matching_axis_correlations.csv')
 provenance={'source':'22_sediment_locality_adjusted_scores.csv','n_profiles':17,'variance_PC1_PC2':float(variance.fraction.iloc[:2].sum()),'ellipses':'mean + covariance(ddof=1); Mahalanobis radius sqrt(chi2_2(0.68)); descriptive fitted normal contour, no mean-confidence correction','centroids':'Arithmetic means of the plotted residualized profile scores; not model marginal means','depth':'All three horizons equally averaged within profile; no depth-size encoding of aggregated points','inputs_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [run/'22_sediment_locality_adjusted_scores.csv',run/'22_sediment_locality_adjusted_loadings.csv',aesthetics]}}
 (out/'23_figure_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n');print('Validated matched PCA geometry, 5 nonsingular covariance ellipses and 9 vectors')
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run',type=Path,required=True);p.add_argument('--aesthetics',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();assert a.out.name.startswith('23_');main(a.run,a.aesthetics,a.out)
