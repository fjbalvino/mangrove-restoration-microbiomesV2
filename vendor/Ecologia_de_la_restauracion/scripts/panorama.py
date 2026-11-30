"""Vista global de composición y pruebas restringidas por el diseño de campo."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib.lines import Line2D


def rss(design, response):
    fit = np.linalg.lstsq(design, response, rcond=None)[0]
    return np.square(response - design @ fit).sum()


def compare(scores, meta, factor, rng, repeats=9999):
    parcel = meta.drop_duplicates('lat_block').set_index('lat_block')
    ids = parcel.index.get_indexer(meta.lat_block)
    assert np.array_equal(ids,np.repeat(np.arange(len(parcel)),3))
    depth = pd.get_dummies(meta.depth_cm).to_numpy(dtype=float)
    if factor == 'depth_cm':
        sites = np.eye(len(parcel))[ids]
        reduced = rss(sites,scores)
        full = rss(np.column_stack([sites,depth]),scores)
        ss = reduced-full
        grouped = scores.reshape(-1,3,scores.shape[1])
        centered = grouped-grouped.mean(axis=1,keepdims=True)
        n = len(parcel)
        np.testing.assert_allclose(ss,n*np.square(centered.mean(axis=0)).sum())
        extreme = 0
        for start in range(0,repeats,100):
            batch = min(100,repeats-start)
            order = rng.random((batch,n,3)).argsort(axis=2)
            simulated = centered[np.arange(n)[None,:,None],order]
            sums = n*np.square(simulated.mean(axis=1)).sum(axis=(1,2))
            extreme += np.sum(sums>=ss-1e-10*reduced)
    else:
        block = 'restoration4' if factor=='locality' else 'locality'
        strata = list(parcel.groupby(block).indices.values())
        condition = pd.get_dummies(meta[block]).to_numpy(dtype=float)
        base = np.column_stack([condition,depth])
        labels = pd.get_dummies(parcel[factor]).to_numpy(dtype=float)
        reduced = rss(base,scores)
        full = rss(np.column_stack([base,labels[ids]]),scores)
        ss = reduced-full
        extreme = 0
        for _ in range(repeats):
            order = np.arange(len(parcel))
            for indices in strata:
                order[indices] = rng.permutation(indices)
            perm = rss(np.column_stack([base,labels[order][ids]]),scores)
            extreme += perm <= full+1e-10*reduced
    return ss/reduced,(extreme+1)/(repeats+1)


def panorama(meta, ordinations, out):
    groups = [
        ('locality','Sitio', {'Carmen':'#00796b','Cozumel':'#ad541e','Tuxpan':'#5557a5'}),
        ('restoration4','Condición',dict(zip(['Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved'],['#E41A1C','#FDAE61','#D5BB45','#74AC72','#2B83BA']))),
        ('depth_cm','Profundidad',{5:'#cf9a32',20:'#218d83',40:'#283d68'})]
    rows=[]
    for matrix,(scores,variance) in ordinations.items():
        for factor,title,palette in groups:
            r,p=compare(scores,meta,factor,np.random.default_rng(20261118))
            rows.append([matrix,title,r,p])
    tab=pd.DataFrame(rows,columns=['matriz','factor','R2_parcial','p'])
    order=tab.p.sort_values().index
    tab.loc[order,'p_Holm']=np.minimum(1,np.maximum.accumulate(tab.loc[order,'p'].values*np.arange(9,0,-1)))
    tab.to_csv(out/'panorama.tsv',sep='\t',index=False)
    fig,axes=plt.subplots(3,3,figsize=(6.25,7.0),sharex='row',sharey='row')
    fig.subplots_adjust(left=.14,right=.985,top=.94,bottom=.20,wspace=.18,hspace=.75)
    translations=dict(zip(groups[1][2],['Degradado','Temprano','Intermedio','Avanzado','Conservado']))
    for i,(name,(scores,variance)) in enumerate(ordinations.items()):
        for j,(factor,title,palette) in enumerate(groups):
            ax=axes[i,j]
            for level,color in palette.items():
                pts=scores[meta[factor].eq(level).values,:2]
                v,U=np.linalg.eigh(np.cov(pts.T))
                ax.add_patch(Ellipse(pts.mean(axis=0),2*np.sqrt(v[1]),2*np.sqrt(v[0]),
                                     angle=np.degrees(np.arctan2(*U[:,1][::-1])),fill=False,edgecolor=color,lw=1))
                ax.scatter(*pts.T,s=10,c=color,edgecolors='.3',linewidths=.25)
            row=tab.iloc[3*i+j]
            ax.set_title(f'{chr(65+3*i+j)}  {title}\nR²={row.R2_parcial:.2f}   p={row.p_Holm:.3g}',loc='left',fontsize=8)
            ax.set_xlabel(f'PCo1 ({variance[0]:.1%})',fontsize=8)
            if j==0: ax.set_ylabel(f'{name}\nPCo2 ({variance[1]:.1%})',fontsize=8)
            ax.tick_params(labelsize=8)
    for j,(factor,title,palette) in enumerate(groups):
        handles=[Line2D([],[],ls='',marker='o',markersize=4,color=c,
                  label=translations.get(k,str(k)+' cm' if factor=='depth_cm' else str(k))) for k,c in palette.items()]
        fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.28+.29*j,.14),frameon=False,
                   fontsize=8,handletextpad=.2,labelspacing=.2)
    fig.savefig(out/'figura_8.png',dpi=600)
    plt.close(fig)
    print(tab.round(5).to_string(index=False))
