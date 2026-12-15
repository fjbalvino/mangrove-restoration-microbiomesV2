import matplotlib.pyplot as p, pandas as pd,numpy as np
import sys
from pathlib import Path
folder,out=map(Path,sys.argv[1:])
profiles=folder/'resultados'
p.rcParams.update({'font.size':10,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#889398','axes.labelcolor':'#253846','text.color':'#172f40'})
f,ax=p.subplots(2,2,figsize=(8.5,6.6)); f.subplots_adjust(left=.11,right=.975,bottom=.10,top=.845,hspace=.64,wspace=.34)
v=pd.read_csv(profiles/'06_detalle.csv'); y=pd.read_csv(profiles/'07_observaciones.csv');d=pd.read_csv(out/'proximidad.csv')
sites=['Carmen','Cozumel','Tuxpan'];colors=['#057972','#bb511d','#5146a3']
for j,k in enumerate(['Sqr','AprAB']):
 a=ax[0,j];a.set_title('AB'[j]+'   '+k+'     '+['P = 0.0070','P = 0.0238'][j],loc='left',weight='bold',size=11)
 for i,(s,c) in enumerate(zip(sites,colors)):
  u=v[(v.panel==k)&(v.localidad==s)]
  for b,g in y[(y.panel==k)&(y.sitio==s)].groupby('perfil'):
   a.plot(g.cm,g.media_geometrica,c=c,lw=.75,alpha=.29)
  a.plot(u.cm,u.nivel,c=c,marker='os^'[i],ms=6,lw=2,label=s)
 a.set(xticks=[5,20,40],xlabel='Depth (cm)',ylabel='Relative representation',ylim=(0,None))
 if not j:f.legend(*a.get_legend_handles_labels(),ncol=3,loc='upper center',frameon=False,bbox_to_anchor=(.5,.99))
for j,k in enumerate(['KO','PFAM']):
 a=ax[1,j];a.axvline(0,color='#78868f',lw=1)
 a.set_title(['C   KEGG orthologues','D   Pfam families'][j],loc='left',weight='bold',size=11)
 for i,(s,c) in enumerate(zip(sites,colors)):
  u=d[(d.capa==k)&(d.sitio==s)&(d.cm==40)].set_index('grupo').reduccion_pct_recentrada
  a.plot([u.todos,u.nucleo],[2-i]*2,color=c,lw=1.4)
  for val,face in [(u.todos,'white'),(u.nucleo,c)]:a.plot(val,2-i,marker='os^'[i],mec=c,mfc=face,mew=1.6,ms=7)
 a.set(xlim=(-45,55),ylim=(-.48,2.48),yticks=[0,1,2],yticklabels=sites[::-1],xlabel='Reduction in distance at 40 cm (%)')
 a.grid(axis='x',alpha=.15)
f.text(.55,.455,'Open symbols   All retained features       •       Filled symbols   Reference core',ha='center',size=9)
f.savefig(out/'Figure_3.png',dpi=320)
f.savefig(out/'Figure_3.pdf')
p.close(f)
f,axes=p.subplots(1,2,figsize=(9,3.75),sharey=True)
for j,db in enumerate(['KO','PFAM']):
    a=axes[j]
    a.axhline(0,color='#768187',lw=1)
    for h,filename in enumerate(['control','sin_localidad']):
        t=pd.read_csv(out/(filename+'.csv'))
        for i,(site,c) in enumerate(zip(sites,colors)):
            u=t[(t.cm==40)&(t.capa==db)&(t.sitio==site)]
            assert len(u)==15
            x=np.arange(5)+(h-.5)*.16
            v=u.pivot(index='umbral_pct',columns='pc',values='reduccion_pct')
            a.vlines(x,v.min(axis=1),v.max(axis=1),color=c,lw=1)
            a.plot(x,v[1],marker='os^'[i],ls='--' if h else '-',mfc='white' if h else c,
                   c=c,ms=5,lw=1,label=None if h else site)
    a.set(xticks=range(5),xticklabels=['Detected','0.005','0.01','0.02','0.05'],xlabel='Minimum share of total RPK (%)')
    a.set_title(['A   KEGG orthologues','B   Pfam families'][j],loc='left',weight='bold')
axes[0].set_ylabel('Reduction in distance at 40 cm (%)')
f.legend(*axes[0].get_legend_handles_labels(),loc='upper center',ncol=3,frameon=False)
f.subplots_adjust(top=.80,bottom=.18,left=.09,right=.97,wspace=.10)
for ext in ('png','pdf'):
    f.savefig(out/('Figure_S6.'+ext),dpi=400)
