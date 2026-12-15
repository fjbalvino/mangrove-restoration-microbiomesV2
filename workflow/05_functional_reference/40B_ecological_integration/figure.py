"""Integrated Figure 3, using outputs of integrate.py."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
import sys
base,out=map(Path,sys.argv[1:])
def read(file):
    return pd.read_csv(base/file,sep='\t' if file.endswith('.tsv') else ',')
colors=['#08776d','#bd571d','#5444a1']
sites=['Carmen','Cozumel','Tuxpan']
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
'axes.edgecolor':'#7d939b','text.color':'#163244','axes.labelcolor':'#183546','pdf.fonttype':42})
fig,axes=plt.subplots(3,2,figsize=(9,9.65),gridspec_kw={'height_ratios':[1.17,1,.8]})
fig.subplots_adjust(left=.134,bottom=.064,top=.949,right=.978,hspace=.72,wspace=.52)
a,b=axes[0]
tests=read('source_data/profundidad_437_sensibilidades.tsv').query("variant=='primary'").set_index('KO')
cat=read('38/01_cobertura_KO.csv').query('elegible').set_index('KO').ciclos.str.split(';').explode()
rng=np.random.default_rng(407)
for j,k in enumerate(['CH4_C1','P','S','N','C']):
    x=tests.loc[cat[cat==k].index]
    y=j+rng.uniform(-.26,.26,len(x))
    for passed in [False,True]:
        mask=(x.p_Holm_437<.05)==passed
        v=x.mediana_log2[mask]
        c=np.where(v<0,colors[0],colors[1])
        a.scatter(v,y[mask],s=15 if passed else 12,facecolors=c if passed else 'none',edgecolors=c,
                  linewidths=.65,alpha=1 if passed else .53)
    a.plot([x.mediana_log2.median()]*2,[j-.32,j+.32],lw=2,color='black')
a.axvline(0,ls=':',color='#415160')
a.set(yticks=range(5),yticklabels=['Methane/C1','Phosphorus','Sulfur','Nitrogen','Carbon'],
      xticks=range(-3,3),xticklabels=['⅛','¼','½','1','2','4'],xlabel='Median 40 / 5 cm ratio',ylim=(-.55,4.55))
a.set_title('A   Vertical shifts in 437 KOs',loc='left',weight='bold',fontsize=12,pad=10)
hab=pd.read_csv(out/'habitat.tsv',sep='\t').groupby('measure').up.sum()
up=[hab.sulfide,hab.phosphate,hab.ammoniacal_N]+[tests.loc[x,'aumentan'] for x in ['K11180','K00937','K00284']]
for i,n in enumerate(map(int,up)):
    b.barh(i,n-17,color=colors[0],height=.63)
    b.barh(i,n,color=colors[1],height=.63)
    b.text((n-17)/2,i,str(17-n),color='white',ha='center',va='center',weight='bold')
    if n:b.text(n/2,i,str(n),color='white',ha='center',va='center',weight='bold')
b.set(yticks=range(6),yticklabels=['Sulfide','Phosphate','Ammoniacal N','DsrA','Ppk','Fd-GOGAT'],
      xticks=[-17,-10,0,10,17],xticklabels=['17','10','0','10','17'],xlim=(-17.5,17.5),xlabel='Lower      Number of profiles      Higher')
b.axhline(2.5,lw=.65,c='#96aeb4')
b.set_title('B   Genes and dissolved pools',loc='left',weight='bold',fontsize=12,pad=10)
samples=read('39/resultados/07_observaciones.csv')
means=read('39/resultados/06_detalle.csv')
proximity=read('40/proximidad.csv')
tests2=read('39/resultados/12_familias.csv').query("analisis=='cambio_40_5'").set_index('panel')
for j,k in enumerate(['Sqr','AprAB']):
    a=axes[1,j]
    a.set_title('CD'[j]+'   '+k+'     P = %.4f'%tests2.loc[k,'p_Holm_34'],loc='left',weight='bold',fontsize=12)
    for i,(s,c) in enumerate(zip(sites,colors)):
        for _,g in samples[(samples.panel==k)&(samples.sitio==s)].groupby('perfil'):
            a.plot(g.cm,g.media_geometrica,c=c,lw=.95,alpha=.29)
        g=means[(means.panel==k)&(means.localidad==s)]
        a.plot(g.cm,g.nivel,c=c,marker='os^'[i],ms=6,lw=2,label=s)
    a.set(xticks=[5,20,40],xlabel='Depth (cm)',ylabel='Relative representation',ylim=(0,None))
    b=axes[2,j]
    b.axvline(0,color='#78868f',lw=1)
    b.set_title(['E   KEGG orthologues','F   Pfam families'][j],loc='left',weight='bold',fontsize=12)
    for i,(s,c) in enumerate(zip(sites,colors)):
        u=proximity.query("cm==40 and sitio==@s and capa==@db",local_dict={'s':s,'db':['KO','PFAM'][j]}).set_index('grupo').reduccion_pct_recentrada
        b.plot([u.todos,u.nucleo],[2-i]*2,color=c,lw=1.5)
        for val,face in [(u.todos,'white'),(u.nucleo,c)]:
            b.plot(val,2-i,marker='os^'[i],mec=c,mfc=face,mew=1.5,ms=7)
    b.set(xlim=(-45,55),ylim=(-.48,2.48),yticks=[0,1,2],yticklabels=sites[::-1],xlabel='Reduction in distance at 40 cm (%)')
    b.grid(axis='x',alpha=.15)
fig.legend(*axes[1,0].get_legend_handles_labels(),ncol=3,loc='center',frameon=False,bbox_to_anchor=(.54,.642))
fig.text(.55,.283,'Open symbols   All retained features            Filled symbols   Reference core',ha='center',fontsize=10)
for ext in ['png','pdf']:fig.savefig(out/('Figure_3.'+ext),dpi=450)
