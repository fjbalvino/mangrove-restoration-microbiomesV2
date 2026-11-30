"""Comparaciones de composición por localidad con parcelas completas."""
import argparse
from itertools import permutations, product
from pathlib import Path
from zipfile import ZipFile

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse
from panorama import panorama

DEPTH = [5, 20, 40]
COLORS = ['#cf9a32', '#218d83', '#283d68']
SITES = ['Carmen', 'Cozumel', 'Tuxpan']
STAGES = ['Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved']


def align(table, ids):
    if not table.index.is_unique or not table.columns.is_unique or set(table.columns) != set(ids):
        raise ValueError("Identificadores de matriz incompatibles")
    table = table.loc[:, ids]
    if not np.isfinite(table.values).all() or table.min().min() < 0:
        raise ValueError("Abundancias no válidas")
    return table


def coordinates(matrix):
    clr = np.log1p(matrix.T.to_numpy())
    clr -= clr.mean(axis=1, keepdims=True)
    centered = clr - clr.mean(axis=0)
    eig, vec = np.linalg.eigh(centered @ centered.T)
    keep = np.flatnonzero(eig > eig.max()*1e-12)[::-1]
    scores = vec[:,keep]*np.sqrt(eig[keep])
    np.testing.assert_allclose(pdist(scores), pdist(clr), atol=1e-8)
    return scores, eig[keep]/eig[keep].sum()


def test_depth(points):
    """Balanced partial PERMANOVA. Enumerate the full within-parcel label group."""
    n = len(points)
    residual = points - points.mean(axis=1,keepdims=True)
    ss_total = np.square(residual).sum()
    ss_depth = n*np.square(residual.mean(axis=0)).sum()
    if not 0 < ss_total or np.isclose(ss_total,ss_depth):
        raise ValueError("Variación residual insuficiente")
    r2 = ss_depth/ss_total
    f = (ss_depth/2)/((ss_total-ss_depth)/(2*(n-1)))
    choices = np.array(list(permutations(range(3))))
    by_parcel = residual[:,choices]
    extreme = 0
    orders = np.array(list(product(range(6),repeat=n)))
    for batch in np.array_split(orders, max(1,len(orders)//512)):
        means = by_parcel[np.arange(n),batch].mean(axis=1)
        sums = n*np.square(means).sum(axis=(1,2))
        extreme += (sums >= ss_depth - 1e-10*ss_total).sum()
    # Independent verification using least-squares residuals and dummy variables.
    y = points.reshape(3*n,-1)
    parcels = np.repeat(np.eye(n),3,axis=0)
    full = np.column_stack([parcels,np.tile(np.eye(3),(n,1))])
    def rss(design):
        return np.square(y-design@np.linalg.lstsq(design,y,rcond=None)[0]).sum()
    np.testing.assert_allclose(r2,1-rss(full)/rss(parcels),atol=1e-10)
    # Mean distances to depth centroids; descriptive check of dispersion.
    spread = np.linalg.norm(points-points.mean(axis=0),axis=2).mean(axis=0)
    return [n, len(orders), f, r2, extreme/len(orders), *spread]


def run(args):
    out=args.salida
    out.mkdir(exist_ok=True,parents=True)
    meta=pd.read_csv(args.metadata).set_index('sample_id').sort_values(['locality','lat_block','depth_cm'])
    assert meta.index.is_unique and len(meta)==51
    parcels=meta.groupby('lat_block')
    assert len(parcels)==17 and parcels.depth_cm.apply(lambda x: sorted(x)==DEPTH).all()
    assert parcels.locality.nunique().eq(1).all() and parcels.restoration4.nunique().eq(1).all()
    matrices={'Taxonomía':align(pd.read_csv(args.taxonomia,sep='\t',index_col=0),meta.index)}
    with ZipFile(args.funciones) as archive:
        for name,size in [('KO',7802),('PFAM',7190)]:
            def read(kind):
                path=f'matrices/{name}_complete_{kind}.tsv'
                return align(pd.read_csv(archive.open(path),sep='\t',index_col=0),meta.index)
            rpk,counts=read('RPK'),read('counts')
            assert set(counts.index)==set(rpk.index)
            mask=(rpk.gt(0).sum(axis=1)>=26)&(counts.sum(axis=1)>=10)&(rpk.max(axis=1)>rpk.min(axis=1))
            matrices[name]=rpk.loc[mask]
            assert len(matrices[name])==size
    assert len(matrices['Taxonomía'])==12761
    records=[]; tests=[]; ordinations={}
    for name,matrix in matrices.items():
        scores,variance=coordinates(matrix)
        ordinations[name]=(scores,variance)
        dist=squareform(pdist(scores))
        for site in SITES:
            local=meta[meta.locality==site]
            positions=meta.index.get_indexer(local.index)
            tests.append([name,site,*test_depth(scores[positions].reshape(-1,3,scores.shape[1]))])
            reference=local[local.restoration4=='Conserved'].reset_index().set_index('depth_cm').sample_id
            assert reference.index.is_unique and set(reference.index)==set(DEPTH)
            for sample,row in local.iterrows():
                ref=reference[row.depth_cm]
                records.append([name,site,row.lat_block,row.restoration4,row.depth_cm,sample,ref,
                                dist[meta.index.get_loc(sample),meta.index.get_loc(ref)]])
    distances=pd.DataFrame(records,columns=['matriz','sitio','parcela','estadio','cm','muestra','conservado','distancia'])
    stats=pd.DataFrame(tests,columns=['matriz','sitio','parcelas','permutaciones','pseudo_F','R2_parcial','p','disp_5','disp_20','disp_40'])
    order=stats.p.sort_values().index
    stats.loc[order,'p_Holm']=np.minimum(1,np.maximum.accumulate(stats.loc[order,'p'].to_numpy()*np.arange(9,0,-1)))
    if args.archivo_ko:
        with ZipFile(args.archivo_ko) as archive:
            original=pd.read_csv(archive.open('CF_hipotesis/distancias.tsv'),sep='\t').set_index('id')
        computed=distances.query('matriz=="KO"').set_index('muestra').distancia
        assert set(original.index)==set(computed.index)
        np.testing.assert_allclose(computed,original.loc[computed.index,'Aitchison'],rtol=0,atol=1e-8)
    distances.to_csv(out/'distancias.tsv',sep='\t',index=False)
    stats.to_csv(out/'profundidad.tsv',sep='\t',index=False)
    figures(meta,distances,stats,ordinations,out)
    panorama(meta,ordinations,out)
    print(stats.round(5).to_string(index=False))


def figures(meta,distances,stats,ordinations,out):
    plt.rcParams.update({'font.size':8,'axes.titlesize':9,'axes.spines.top':False,'axes.spines.right':False})
    fig6,axes6=plt.subplots(3,3,figsize=(6.25,6.1),sharey='row',layout='constrained')
    fig7,axes7=plt.subplots(3,3,figsize=(6.25,6.6),sharex='row',sharey='row',layout='constrained')
    for i,(name,(scores,variance)) in enumerate(ordinations.items()):
        for j,site in enumerate(SITES):
            a,b=axes6[i,j],axes7[i,j]
            df=distances.query('matriz==@name and sitio==@site and estadio!="Conserved"')
            for k,(depth,color) in enumerate(zip(DEPTH,COLORS)):
                g=df[df.cm==depth].copy()
                x=g.estadio.map(dict(zip(STAGES,range(5)))).astype(float)
                shift=g.groupby('estadio').cumcount()-(g.groupby('estadio').parcela.transform('size')-1)/2
                a.scatter(x+(k-1)*.18+shift*.09,g.distancia,s=18,color=color,edgecolor='.2',lw=.35)
            # Anchor the illustrative slope at the observed degraded mean.
            origin = df.loc[df.estadio == 'Degraded', 'distancia'].mean()
            a.plot(range(5), np.linspace(origin, 0, 5), ':', color='.25', lw=1.4, zorder=0)
            a.set_ylim(bottom=0)
            a.set_xticks(range(5), ['Deg.','Tem.','Int.','Av.','Cons.'], rotation=35, ha='right')
            a.set_title(f'{chr(65+i*3+j)}  {site}',loc='left')
            local=meta[meta.locality==site]
            for depth, color in zip(DEPTH, COLORS):
                group = local[local.depth_cm == depth]
                pts = scores[meta.index.get_indexer(group.index), :2]
                values, vectors = np.linalg.eigh(np.cov(pts.T))
                assert len(pts) == group.lat_block.nunique() and values.min() > 0
                direction = vectors[:, 1]
                angle = np.degrees(np.arctan2(direction[1], direction[0]))
                b.add_patch(Ellipse(pts.mean(axis=0), 2*np.sqrt(values[1]),
                                    2*np.sqrt(values[0]), angle=angle, fill=False,
                                    edgecolor=color, linewidth=1.1))
                b.scatter(*pts.T, color=color, s=13, edgecolor='.25', lw=.3, zorder=2)
            b.autoscale_view()
            result=stats.query('matriz==@name and sitio==@site').iloc[0]
            b.set_title(f'{chr(65+i*3+j)}  {site}\nR²={result.R2_parcial:.2f}   p Holm={result.p_Holm:.3g}',loc='left',fontsize=8)
            b.set_xlabel(f'PCo1 ({variance[0]:.0%})')
            if j==0:
                a.set_ylabel(name+'\nDistancia al conservado')
                b.set_ylabel(name+f'\nPCo2 ({variance[1]:.0%})')
    handles=[Line2D([],[],marker='o',ls='',color=c,label=f'{z} cm') for z,c in zip(DEPTH,COLORS)]
    for fig,num in [(fig6,9),(fig7,10)]:
        legend = list(handles)
        if num == 9:
            legend.append(Line2D([], [], ls=':', color='.25', label='Patrón ideal (hipotético)'))
        fig.legend(handles=legend,loc='upper center',ncol=len(legend),frameon=False)
        fig.get_layout_engine().set(rect=(0,0,1,.95))
        fig.savefig(out/f'figura_{num}.png',dpi=600)
        plt.close(fig)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ['metadata','taxonomia','funciones','salida']:
        parser.add_argument(key,type=Path)
    parser.add_argument('--archivo-ko',type=Path)
    run(parser.parse_args())
