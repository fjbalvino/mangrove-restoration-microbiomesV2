"""Draw Figure 5 from the archived V2 summaries and release compact numerical source data."""
import sys,hashlib,json
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap

art,local,ref,out,base,mat=map(Path,sys.argv[1:])
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
if not __debug__:
    raise RuntimeError('Run without -O')
assert sha(art/'habitat.tsv')=='0b0505f504289ac4f43060d192870231c101a99dd0f2c5ed2eca008756e3a787'
for p in [mat/'KO_complete_RPK.tsv',base/'39/resultados/01_diseno.csv']:
    assert sha(p)==json.loads((local/'manifest.json').read_text())['inputs'][p.name]
for p in [local/'catalogue.tsv',ref/'contrasts.tsv']:
    assert sha(p)==json.loads((p.parent/'manifest.json').read_text())['outputs'][p.name]
assert sha(local/'catalogue.tsv')==json.loads((ref/'manifest.json').read_text())['inputs']['catalogue.tsv']
out.mkdir(exist_ok=False,parents=True)
s=['Carmen','Cozumel','Tuxpan']
h=pd.read_csv(art/'habitat.tsv',sep='\t').set_index(['site','measure'])
f=pd.read_csv(local/'catalogue.tsv',sep='\t')
k=f[f.layer=='KO'].set_index('id')
r=pd.read_csv(ref/'contrasts.tsv',sep='\t')
d=r[r.layer=='KO'].set_index(['locality','subset','depth_cm'])
mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'font.size':8})
fig=plt.figure(figsize=(7.35,8.15))
ax=fig.add_axes([0,0,1,1],xlim=(0,100),ylim=(100,0))
ax.axis('off')
ink='#162d43'
colors=['#00796f','#b65013','#64519a']
x=[37,61.5,86]
def box(i,j,w,t,c):
    ax.add_patch(Rectangle((i,j),w,t,fc=c,ec='none'))
def text(i,j,v,size=8,b=False,color=ink,align='center'):
    ax.text(i,j,v,fontsize=size,fontweight='bold' if b else 'normal',ha=align,va='center',color=color)
def section(y,title):
    text(1,y,title,9.5,True,align='left')
def scale(y,l,r):
    text(77,y,l,7.3,align='right')
    for j in range(33):
        box(78+j*.33,y-.55,.35,1.1,cmap(j/32))
    text(90,y,r,7.3,align='left')
cmap=LinearSegmentedColormap.from_list('balance',['#9f4209','#f1c399','#f5f6f6','#94d0c6','#00635f'])
def tile(x,y,w,h,v,shade):
    val=np.clip(shade,-1,1)
    box(x-w/2,y-h/2,w,h,cmap(.5+.5*val))
    text(x,y,v,7.8,color='white' if abs(val)>.74 else ink)
for a,b,c in zip(s,x,colors):
    box(b-11.75,.6,23.5,3.75,c)
    text(b,2.45,a,10,True,'white')
section(6.6,'A   Landscape and sediment chemistry')
for j,(label,key) in enumerate([('Water cover','water_prop_mndwi'),('Vegetation (NDVI)','ndvi_p50'),
       ('Salinity','salinity'),('pH','pH'),('Redox (mV)','redox'),('Sulfide increase','sulfide'),('Ammoniacal N increase','ammoniacal_N')]):
    y=9.5+2.7*j
    if j%2==0:box(.8,y-1.25,97.2,2.5,'#eef3f5')
    text(1.3,y,label,7.6,align='left')
    for a,b in zip(s,x):
        row=h.loc[a,key]
        u,v=row.median_5_or_plot,row.median_40
        value=[f'{100*u:.0f}%',f'{u:.2f}',f'{u:.1f} → {v:.1f}',f'{u:.2f} → {v:.2f}',f'{u:.0f} → {v:.0f}',
               f'{row.up:.0f} of {row.up+row.down:.0f} plots'][min(j,5)]
        text(b,y,value.replace('-','−'))
section(29.2,'B   Selected functions across localities')
scale(29.2,'Lower','Higher')
marks={'K06155':'GntT','K06156':'GntU','K00634':'Ptb','K00929':'Buk','K05846':'OpuBD',
       'K00624':'CRAT','K17735':'CdhA','K15230':'AclA','K15231':'AclB',
       'K17218':'Sqr','K19713':'TsdA','K04561':'NorB','K00404':'CcoN'}
for j,(ident,label) in enumerate(marks.items()):
    y=32.4+2.35*j
    assert k.loc[ident,'q_BH']<=.05
    text(1.3,y,label,7.7,align='left')
    text(22.3,y,ident,7.0,color='#496178',align='right')
    for a,b in zip(s,x):
        val=k.loc[ident,'dCLR2_'+a]
        tile(b,y,23.5,2.2,('0.00' if abs(val)<.005 else f'{val:+.2f}'.replace('-','−')),val/1.5)
section(64,'C   Vertical change in relative representation')
keys=['K17218','K04561','K00404']
for j,(ident,col) in enumerate(zip(keys,['#087c72','#b65013','#64519a'])):
    text(2,68.5+3*j,['●  Sqr','■  NorB','▲  CcoN'][j],8,True,col,'left')
# Compute depth means from the matching raw KO catalogue for the plotted series.

m=pd.read_csv(base/'39/resultados/01_diseno.csv').set_index('sample_id')
raw=pd.read_csv(mat/'KO_complete_RPK.tsv',sep='\t',index_col=0)
z=np.log2(1+raw.loc[k.index,m.index].T)
z=z.sub(z.mean(axis=1),axis=0)[keys].groupby([m.locality,m.depth_cm,m.estadio]).mean().groupby(level=[0,1]).mean()
for a,b in zip(s,x):
    t=z.loc[a]-z.loc[(a,5)]
    np.testing.assert_allclose(t.loc[40],k.loc[keys,'vertical_'+a],atol=1e-8)
    sub=fig.add_axes([(b-11.0)/100,.248,.22,.087])
    for j,ident in enumerate(keys):
        sub.plot([0,1,2],t[ident],color=colors[j],marker=['o','s','^'][j],ms=4,lw=1.25)
    sub.axhline(0,color='#627588',ls=':',lw=.7,zorder=-1)
    sub.set_xticks([0,1,2],['5 cm','20 cm','40 cm'])
    sub.set_xlim(-.18,2.18)
    sub.set_ylim(-1.65,1.65)
    sub.set_yticks([-1,0,1])
    sub.tick_params(length=0,labelsize=7.1,labelcolor=ink,pad=2)
    for spine in sub.spines.values():spine.set_visible(False)
    assert abs(t.values).max()<1.65
section(80,'D   Distance to the local conserved sediment')
scale(80,'Farther','Closer')
for b in x:
    for j,depth in enumerate([5,20,40]):
        text(b+7.9*(j-1),83.2,str(depth)+' cm',7.6,True)
for i,(subset,label) in enumerate([('all','All KOs'),('core','Abundant core'),('III','Local differences¹'),('panel437','Five cycles')]):
    y=86.5+3.38*i
    text(1.3,y,label,7.8,align='left')
    for a,b in zip(s,x):
        for j,depth in enumerate([5,20,40]):
            v=d.loc[(a,subset,depth),'endpoint_pct']
            tile(b+7.9*(j-1),y,7.55,3.15,f'{v:+.0f}%'.replace('-','−'),v/50)
text(1.3,99,'¹ KOs outside the abundant core with locality differences. Positive percentages indicate a shorter distance in Advanced than in Degraded.',6.65,align='left')
fig.savefig(out/'Figure_5.pdf',metadata={'CreationDate':None})
fig.savefig(out/'Figure_5.png',dpi=600)
h.to_csv(out/'A_habitat.tsv',sep='\t')
k.loc[list(marks),['group','q_BH','winning_cells','prevalence']+['dCLR2_'+a for a in s]].to_csv(out/'B_markers.tsv',sep='\t')
z.to_csv(out/'C_depth_means.tsv',sep='\t')
r[(r.layer!='marker') & (r.subset!='other_sites_upper_third')].to_csv(out/'D_distances.tsv',sep='\t',index=False)
f.loc[f.group.isin(['II','III']),['layer','id','group','prevalence','q_BH','top_site','winning_cells','share_pct']].to_csv(out/'locality_differences.tsv',sep='\t',index=False)
(out/'README.txt').write_text('''Supplementary Data 3 | Source data for Figure 5

A. Landscape values are plot medians. For sediment variables, compare medians at 5, 20 and 40 cm and paired increases or decreases. For satellite variables only the first value applies.
B. Selected KO means are centred log2 deviations from the three-locality mean. The screen used BH adjustment within each complete catalogue. These are descriptive ranks.
C. Subtract the 5 cm mean of each locality from each depth for the plotted CLR differences. Stages have equal weight.
D. Each row uses one locality and one depth. Distances D, E, I and A refer to Degraded, Early, Intermediate and Advanced relative to a single local conserved plot. The figure uses 100 times (D minus A) divided by D. Positive grouped_gain means the mean of D and E exceeds the mean of I and A. This sign is reversed relative to Table S7. Positive ordinal_rho indicates shorter distances towards Advanced. Stage order is spatial. Each subset is re-centred separately.
The locality_differences table contains each feature with q at most 0.05 exactly once per catalogue. Group II meets the reference abundance threshold and III falls outside it. I and IV in the distance file are the corresponding features without support. Differentiated combines II and III. Other combines III and IV. Prevalence counts positive samples out of 51. The 15 depth-by-stage cells reuse profiles. The winning_cells field counts where the highest site overall also had the highest mean in the cell. The share_pct field uses the complete layer as denominator. Descriptive comparisons reuse the selected annotations.
''')
(out/'checksums.sha256').write_text(''.join(sha(p)+'  '+p.name+'\n' for p in sorted(out.iterdir())))
