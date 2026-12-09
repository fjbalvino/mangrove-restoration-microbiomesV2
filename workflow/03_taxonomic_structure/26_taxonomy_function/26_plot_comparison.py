#!/usr/bin/env python3
"""Render main paired Figure 2 and companion Hill/PFAM figures from checked outputs."""
from pathlib import Path
import argparse,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse,Patch
from matplotlib.ticker import MaxNLocator,FuncFormatter

def main():
 ap=argparse.ArgumentParser();ap.add_argument('results');ap.add_argument('aesthetics');ap.add_argument('out');a=ap.parse_args()
 r=Path(a.results);out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
 check=json.loads((r/'independent_validation.json').read_text());assert check['passed']
 assert (r/'STATUS.txt').read_text().strip()=='COMPLETED'
 cfg=json.loads(Path(a.aesthetics).read_text());colors=cfg['stage_colors'];stages=list(colors);shapes=cfg['locality_markers_matplotlib'];short=['D','E','I','A','C']
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,'axes.titlesize':11,'axes.titleweight':'bold','axes.linewidth':.65,'xtick.labelsize':8,'ytick.labelsize':8,'svg.fonttype':'none','pdf.fonttype':42,'savefig.facecolor':'white'})
 hm=pd.read_csv(r/'hill_adjusted_means.csv');ht=pd.read_csv(r/'hill_tests.csv');bt=pd.read_csv(r/'composition_tests.csv');vt=pd.read_csv(r/'partition_tests.csv').fillna({'significance':''})
 source=[]
 def style(ax):
  ax.spines[['top','right']].set_visible(False);ax.tick_params(width=.6,length=3);ax.set_axisbelow(True)
 def alpha(ax,layer,metric):
  p=pd.read_csv(r/f'{layer}_hill_profiles.csv');e=hm[(hm.layer==layer)&(hm.response==metric)].set_index('restoration4')
  for i,s in enumerate(stages):
   g=p[p.restoration4==s].sort_values('profile_id');off=np.linspace(-.2,.2,len(g));ax.scatter(i+off,g[metric],s=16,c=colors[s],edgecolor='#555555',linewidth=.4,alpha=.7,zorder=3)
   q=e.loc[s];ax.errorbar(i,q.estimate,yerr=[[q.estimate-q.conf_low],[q.conf_high-q.estimate]],fmt='D',color=colors[s],ecolor='#343434',markeredgecolor='#222222',markersize=5.4,markeredgewidth=.65,capsize=3,elinewidth=1,zorder=5)
   source.append(dict(panel='A',layer=layer,metric=metric,stage=s,value=q.estimate,lower=q.conf_low,upper=q.conf_high))
  test=ht[(ht.layer==layer)&(ht.response==metric)&(ht.role=='primary')].iloc[0];q=test.q_BH_supplementary if layer=='PFAM' else test.q_BH_primary
  ax.text(.98,.98,f'Global stage q = {q:.3f}',transform=ax.transAxes,ha='right',va='top',fontsize=8.3)
  ax.set_xticks(range(5),short);ax.set_xlim(-.6,4.6);ax.margins(y=.22);ax.yaxis.set_major_locator(MaxNLocator(4));ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:,.0f}'));ax.grid(axis='y',color='#e5e5e5',lw=.5)
  # Wrap the long Shannon label so it stays below the panel heading at print size.
  labels={'q0_richness':'Observed richness','q1_exp_shannon':'Exponential Shannon\ndiversity','q2_inverse_simpson':'Inverse Simpson diversity'};ax.set_ylabel(labels[metric]);style(ax)
 def composition(ax,layer):
  d=pd.read_csv(r/f'{layer}_pcoa.csv');eig=pd.read_csv(r/f'{layer}_pcoa_eigenvalues.csv')
  for s in stages:
   g=d[d.restoration4==s];xy=g[['PCoA1','PCoA2']].to_numpy();val,vec=np.linalg.eigh(np.cov(xy.T));o=np.argsort(val)[::-1];val=val[o];vec=vec[:,o]
   angle=np.degrees(np.arctan2(vec[1,0],vec[0,0]));w,h=2*np.sqrt(-2*np.log(.32)*val)
   ax.add_patch(Ellipse(xy.mean(axis=0),w,h,angle=angle,facecolor=colors[s],edgecolor=colors[s],alpha=.12,lw=.9))
   ax.add_patch(Ellipse(xy.mean(axis=0),w,h,angle=angle,fill=False,edgecolor=colors[s] if s!='Intermediate restoration' else '#baa766',lw=.8,alpha=.9))
  for (s,loc),g in d.groupby(['restoration4','locality'],observed=True):
   size=(2.5+2.3*np.sqrt((g.depth_cm.to_numpy()-5)/35))**2*2.6
   ax.scatter(g.PCoA1,g.PCoA2,s=size,c=colors[s],marker=shapes[loc],edgecolor='#303030',linewidth=.45,alpha=.9,zorder=4)
  test=bt[bt.layer==layer].iloc[0];q=test.q_BH_supplementary if layer=='PFAM' else test.q_BH_primary
  ax.text(.02,.98,f'Stage R² = {test.R2_total:.3f}; q = {q:.3f}',transform=ax.transAxes,va='top',fontsize=8.3,bbox=dict(facecolor='white',alpha=.9,edgecolor='none',pad=2))
  ax.set_xlabel(f'PCoA1 ({100*eig.variance_fraction.iloc[0]:.1f}%)');ax.set_ylabel(f'PCoA2 ({100*eig.variance_fraction.iloc[1]:.1f}%)');ax.axhline(0,color='#dddddd',lw=.5,zorder=0);ax.axvline(0,color='#dddddd',lw=.5,zorder=0);ax.margins(.13);style(ax)
 def partition(ax,layer):
  compcols={'restoration4':'#498a76','ECI_PC1':'#c78032','locality':'#2b7189'}
  for i,dep in enumerate([5,20,40]):
   for j,(c,col) in enumerate(compcols.items()):
    row=vt[(vt.layer==layer)&(vt.depth_cm==dep)&(vt.component==c)].iloc[0];v=row.percentage_total_variation;y=i+(j-1)*.22
    ax.barh(y,v,height=.19,color=col,alpha=.94,zorder=3)
    text=f'{v:.1f}{row.significance}';ax.text(v+.55 if v>=0 else .65,y,text,va='center',ha='left',fontsize=8.2,fontweight='bold' if row.significance else 'normal')
    source.append(dict(panel='C',layer=layer,depth_cm=dep,component=c,value=v,p_value=row.p_value,q_value=row.display_q,significance=row.significance))
  ax.axvline(0,color='#555555',lw=.75);ax.set_yticks(range(3),['5 cm','20 cm','40 cm']);ax.set_ylim(2.55,-.65);ax.set_xlim(-5,36);ax.set_xticks([0,10,20,30]);ax.set_xlabel('Unique adjusted variation (%)');ax.grid(axis='x',color='#e5e5e5',lw=.5);style(ax)
 def save(fig,name):
  for ext in ['png','pdf','svg']:fig.savefig(out/f'{name}.{ext}',dpi=450)
  fig.savefig(out/f'{name}_preview.png',dpi=130);plt.close(fig)
 fig=plt.figure(figsize=(8.0,8.5))
 for x,title in [(.285,'Taxonomy · Kaiju species'),(.755,'Function · KEGG orthologues')]:fig.text(x,.975,title,ha='center',fontsize=12,fontweight='bold')
 positions=[(.105,.745,.36,.175),(.575,.745,.36,.175),(.105,.405,.36,.225),(.575,.405,.36,.225),(.105,.075,.36,.215),(.575,.075,.36,.215)]
 axes=[fig.add_axes(p) for p in positions]
 for i,l in enumerate(['Taxonomy','KO']):alpha(axes[i],l,'q1_exp_shannon');composition(axes[2+i],l);partition(axes[4+i],l)
 fig.text(.035,.94,'A',fontsize=15,fontweight='bold');fig.text(.073,.94,'Diversity',fontsize=11,fontweight='bold')
 fig.text(.035,.652,'B',fontsize=15,fontweight='bold');fig.text(.073,.652,'Community composition',fontsize=11,fontweight='bold')
 fig.text(.035,.312,'C',fontsize=15,fontweight='bold');fig.text(.073,.312,'Unique contributions at each depth',fontsize=11,fontweight='bold')
 stage_handles=[Line2D([],[],marker='o',ls='',markerfacecolor=colors[s],markeredgecolor='#555555',markersize=5,label=label) for s,label in zip(stages,['Degraded','Early','Intermediate','Advanced','Conserved'])]
 fig.legend(handles=stage_handles,loc='center',bbox_to_anchor=(.52,.703),ncol=5,frameon=False,fontsize=8.5,handletextpad=.4,columnspacing=1.1)
 fig.text(.52,.68,'D  Degraded     E  Early     I  Intermediate     A  Advanced     C  Conserved',ha='center',fontsize=8,color='#444444')
 loc_handles=[Line2D([],[],marker=mk,ls='',markerfacecolor='#bbbbbb',markeredgecolor='#444444',markersize=5,label={'Carmen':'Ciudad del Carmen','Cozumel':'Cozumel','Tuxpan':'Tuxpan'}[s]) for s,mk in shapes.items()]
 depth_handles=[Line2D([],[],marker='o',ls='',markerfacecolor='#bbbbbb',markeredgecolor='#444444',markersize=ms,label=f'{dep} cm') for dep,ms in [(5,3),(20,4.5),(40,6)]]
 fig.legend(handles=loc_handles+depth_handles,loc='center',bbox_to_anchor=(.52,.348),ncol=6,frameon=False,fontsize=8,handletextpad=.4,columnspacing=1.1)
 fig.legend(handles=[Patch(color=c,label=n) for n,c in [('Restoration stage','#498a76'),('Environment (ECI)','#c78032'),('Locality','#2b7189')]],loc='center',bbox_to_anchor=(.5,.022),ncol=3,frameon=False,fontsize=8.8)
 save(fig,'26_Figure2_taxonomy_function')
 fig,axs=plt.subplots(2,2,figsize=(8,6.3));fig.subplots_adjust(left=.12,right=.97,bottom=.12,top=.9,hspace=.45,wspace=.4)
 for i,metric in enumerate(['q0_richness','q2_inverse_simpson']):
  for j,layer in enumerate(['Taxonomy','KO']):alpha(axs[i,j],layer,metric);axs[i,j].set_title(f'{chr(65+i*2+j)}  {layer}',loc='left')
 fig.suptitle('Companion figure: richness and inverse Simpson',fontsize=12,fontweight='bold');fig.legend(handles=stage_handles,loc='lower center',ncol=5,frameon=False,fontsize=8.5);save(fig,'26_Supplementary_Hill_diversity')
 fig,axs=plt.subplots(2,2,figsize=(8,7));fig.subplots_adjust(left=.12,right=.97,bottom=.12,top=.9,hspace=.48,wspace=.43)
 alpha(axs[0,0],'PFAM','q1_exp_shannon');composition(axs[0,1],'PFAM');partition(axs[1,0],'PFAM');alpha(axs[1,1],'PFAM','q0_richness')
 for ax,title in zip(axs.flat,['A  PFAM diversity','B  PFAM composition','C  PFAM partition','D  PFAM richness']):ax.set_title(title,loc='left')
 fig.suptitle('Companion figure: PFAM annotation-layer sensitivity',fontsize=12,fontweight='bold');fig.legend(handles=stage_handles,loc='lower center',ncol=5,frameon=False,fontsize=8.5);save(fig,'26_Supplementary_PFAM')
 pd.DataFrame(source).to_csv(out/'26_figure_source_data.csv',index=False)
 (out/'26_figure_specification.json').write_text(json.dumps({'primary_layers':['Taxonomy','KO'],'panels':{'A':'Exponential Shannon: profile observations and locality-adjusted means/95% model intervals','B':'Aitchison PCoA; 68% normal sample-distribution ellipses, no inference from overlap','C':'Unique adjusted R2 as percent of total, negatives retained, BH across 18 tests'},'hill_orders_tested':[0,1,2],'aesthetics':cfg},indent=2))
if __name__=='__main__':main()
