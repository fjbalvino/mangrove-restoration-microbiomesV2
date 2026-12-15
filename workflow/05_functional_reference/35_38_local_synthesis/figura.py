"""Reúne los contrastes guardados de los análisis 37 y 38. No ajusta modelos."""
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib import font_manager as fm
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--a37', type=Path, required=True)
parser.add_argument('--a38', type=Path, required=True)
parser.add_argument('--out', type=Path, required=True)
args = parser.parse_args()
base = args.out
base.mkdir(parents=True, exist_ok=False)

def tabla(n):
    folder = args.a38 if n == '11' else args.a37
    paths = list(folder.glob(n + '_*.csv'))
    if len(paths) != 1:
        raise ValueError(f'No hay una tabla única para {n} en {folder}')
    return pd.read_csv(paths[0])

for file in Path('/usr/share/fonts/truetype/artifacts/lato').glob('*.ttf'):
    fm.fontManager.addfont(file)
font='Lato' if any(f.name=='Lato' for f in fm.fontManager.ttflist) else 'DejaVu Sans'
mpl.rcParams.update({'font.family':font,'font.size':9,'pdf.fonttype':42,'svg.fonttype':'none','axes.unicode_minus':True})
sites=['Carmen','Cozumel','Tuxpan']
order=[(s,d) for s in sites for d in (5,20,40)]
layers=['Ambiente','Kaiju','MAG','KO','Pfam']
keys=['capa','funcion']
t=tabla('09').merge(tabla('21'),on=keys,validate='one_to_one').merge(tabla('23'),on=keys,validate='one_to_one')
m=tabla('15').set_index(['sitio','cm']).loc[order]
v=tabla('24').query("estadio=='A'").set_index(['sitio','cm'])
p=tabla('11').set_index(['sitio','cm']).loc[order]
assert len(t)==6 and len(m)==len(p)==9 and len(v)==18 and (p.acerca+p.aleja+p.variable==17).all()
assert ((m[['g_'+k for k in layers[1:]]]>0).all(axis=1)).sum()==2
assert sum(m.g_Ambiente>0)==8
ink='#142e3b';muted='#3D5968';light='#d3dfe1';pos='#007567';neg='#b34a18';gray='#dfe5e8';white='#ffffff';navy='#14495D'
W,H=550,448
fig=plt.figure(figsize=(W/72,H/72),facecolor=white)
ax=fig.add_axes([0,0,1,1])
ax.set(xlim=(0,W),ylim=(H,0))
ax.set_axis_off()
def txt(x,y,s,size=9.5,b=False,align='left',col=ink):
    return ax.text(x,y,s,ha=align,va='center',weight='bold' if b else 'normal',fontsize=size,color=col)
def rect(x,y,w,h,c):
    ax.add_patch(Rectangle((x,y),w,h,ec='none',fc=c))
def ln(x,y,u,v,col=light,w=.65,z=1):
    ax.plot([x,u],[y,v],lw=w,c=col,zorder=z,solid_capstyle='round')
def head(x,y,letter,title):
    txt(x,y,letter,13.5,True)
    txt(x+18,y,title,11.2,True)
def num(v,d=3,show=False):return format(v,('+' if show else '')+'.'+str(d)+'f').replace('-','−')
head(4,12,'A','Concordance of distances to the local conserved profile')
txt(5,34,'Comparison',9.1,True,col=muted)
txt(249,34,'Mean Spearman correlation',9.1,True,'center',muted)
txt(428,34,'Mean',9.1,True,'right',muted)
txt(485,34,'Holm P',9.1,True,'right',muted)
txt(546,34,'Positive',9.1,True,'right',muted)
ln(4,43,546,43)
xx=lambda x:250+114*x
for val in [-1,-.5,0,.5,1]:
    x=xx(val);ln(x,45,x,155,'#8ca4ae' if val==0 else '#dfe8e9',.85 if val==0 else .5)
    txt(x,165,str(val).replace('-','−'),8.5,False,'center',muted)
for j,k in enumerate(['Kaiju','MAG','Ambiente']):
    for g,f in enumerate(['KO','Pfam']):
        y=53+18*(2*j+g)+2*j
        r=t[(t.capa==k)&(t.funcion==f)].iloc[0]
        a,b,c=r.rho_media,r.rho_media_total_mediano_conjunto,r.rho_media_sin_ceros_sin_pseudocuenta
        lo=min(a,b,c,r.minimo);hi=max(a,b,c,r.maximo)
        txt(5,y,['Kaiju','MAGs','Chemistry'][j]+' and '+f,9.6)
        ln(xx(lo),y,xx(hi),y,'#8aa4b1',2.25)
        for edge in [lo,hi]:ln(xx(edge),y-3.1,xx(edge),y+3.1,'#6b8999',.95)
        ax.scatter([xx(a)],[y],s=50,c=navy,edgecolors=white,linewidths=.65,zorder=4)
        txt(428,y,num(a),9.5,True,'right');txt(485,y,num(r.p_Holm,4),9.4,False,'right')
        txt(546,y,str(r.positivas)+'/9',9.5,False,'right')
    if j<2:ln(4,y+10,546,y+10,'#dfe8e9',.55)
ax.scatter([9],[181],s=36,c=navy)
txt(19,181,'Primary estimate',8.9,col=muted)
ln(113,181,133,181,'#8aa4b1',2.25)
for x in [113,133]:ln(x,178,x,184,'#6b8999',.95)
txt(141,181,'Sensitivity range',8.9,col=muted)
txt(546,181,'Positive correlations across nine strata',8.9,False,'right',muted)
ln(4,195,546,195,'#92aab2',.8)
head(4,211,'B','Advanced relative to Degraded')
head(377,211,'C','Functional marker sets')
xt=91;cw=53.2
txt(5,234,'Site',9.1,True,col=muted);txt(75,234,'cm',9.1,True,'center',muted)
for i,lab in enumerate(['Chem.','Kaiju','MAGs','KO','Pfam']):
    txt(xt+(i+.5)*cw,234,lab,9.15,True,'center',muted)
txt(460,234,'Number of sets (out of 17)',9.1,True,'center',muted)
ln(4,244,546,244)
start=377;bw=169/17
for j,cell in enumerate(order):
    site,d=cell
    row=m.loc[cell];q=p.loc[cell]
    y=255+j*17.9+4*(j//3)
    if j%3==1:txt(5,y,site,9.45,True)
    txt(75,y,str(d),9.2,False,'center')
    for i,k in enumerate(layers):
        val=row['g_'+k]
        stable=bool(row['signo_estable_'+k])
        if i>0:stable &= all(np.sign(v.loc[[cell],'g_'+k])==np.sign(val))
        fg,bg=('#005849','#d5efe7') if val>0 else ('#963909','#fae5d8')
        x=xt+i*cw
        rect(x+.7,y-8.2,cw-1.4,16.4,bg)
        txt(x+cw/2,y,num(val,1,True)+('' if stable else '*'),9.1,True,'center',fg)
    x=start
    for val,c in zip([q.acerca,q.variable,q.aleja],[pos,gray,neg]):
        if val>0:
            rect(x,y-7.33,bw*val,14.66,c)
            txt(x+bw*val/2,y,str(int(val)),8.6,True,'center',ink if c==gray else white)
            x+=bw*val
    if j%3==2:ln(4,y+10.8,546,y+10.8)
txt(5,434,'B',9.3,True)
txt(18,434,'Distance reduction (%)',9.15,col=muted)
txt(119,434,'* Direction varies across analyses',9.15,col=muted)
txt(329,434,'C',9.3,True)
for x,co,label in [(344,pos,'Closer'),(401,gray,'Variable'),(468,neg,'Farther')]:
    rect(x,430,8,8,co);txt(x+12,434,label,9.15,col=muted)
for ext in ['pdf','png']:
    fig.savefig(base/('Conserved_reference.'+ext),dpi=600)
