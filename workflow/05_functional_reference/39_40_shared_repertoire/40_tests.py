"""Enumerate restricted stage permutations with conserved samples held fixed."""
import sys
import itertools
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import rankdata


def holm(p):
    order = np.argsort(p)
    adjusted = np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1))
    return np.minimum(1, adjusted[np.argsort(order)])


def standardise(x):
    centred = x - x.mean(axis=0)
    norm = np.linalg.norm(centred, axis=0)
    if (norm == 0).any():
        raise ValueError("Undefined within-block correlation")
    return centred / norm


def evaluate(meta, layers, output):
    tests = {'40cm': [], '40-minus-shallow': [], 'ordinal': []}
    distances = []
    for site, block in meta.groupby('locality'):
        block = block.sort_values(['profile_id', 'depth_cm'])
        y = block[block.estadio != 'C']
        c = block[block.estadio == 'C']
        assert c.depth_cm.tolist() == [5,20,40]
        assert y.depth_cm.tolist() == [5,20,40] * y.profile_id.nunique()
        assert y.groupby('profile_id').estadio.nunique().eq(1).all()
        d = np.stack([
            np.linalg.norm(a[y.index].reshape(-1,3,a.shape[1])-a[c.index], axis=2)
            for a in layers.values()], axis=2)
        distances.append(y.join(pd.DataFrame(d.reshape(-1,len(layers)),
                                             columns=layers.keys(), index=y.index)))
        # Always include the observed assignment once, in the first position.
        lab = tuple('DEIA'.index(i) for i in y.estadio.iloc[::3])
        u = np.array([lab]+sorted(set(itertools.permutations(lab))-{lab}))
        assert len(u) == (24 if site=='Tuxpan' else 60)
        w = sum((u==i)*(1 if i>1 else -1)/lab.count(i)/2 for i in range(4))
        tests['40cm'].append(w @ d[:,2])
        tests['40-minus-shallow'].append(w @ (d[:,2]-d[:,:2].mean(1)))
        # Pearson correlation of midranks, weighting the three depths equally.
        rho = standardise(rankdata(u.T,axis=0)).T @ standardise(rankdata(-d,axis=0)).mean(1)
        tests['ordinal'].append(rho)
    pd.concat(distances).to_csv(output/'distances.csv',index=False)
    frames = []
    for name, (a,b,c) in tests.items():
        perm = ((a[:,None,None]+b[None,:,None]+c[None,None,:])/3).reshape(-1,len(layers))
        assert perm.shape == (86400,6) and np.isfinite(perm).all()
        extreme = (abs(perm)>=abs(perm[0])-1e-10).sum(0)
        p = extreme/len(perm)
        frames.append(pd.DataFrame(dict(test=name,layer=list(layers),estimate=perm[0],
                         extreme=extreme,assignments=len(perm),p=p,p_holm=holm(p))))
    pd.concat(frames).to_csv(output/'tests.csv',index=False)


if __name__ == '__main__':
    root, inputs, output = map(Path,sys.argv[1:])
    m = pd.read_csv(root/'resultados/01_diseno.csv')
    f = pd.read_csv(output/'inventario.csv')
    layers = {}
    for db in ['KO','PFAM']:
        t = pd.read_csv(inputs/(db+'_complete_RPK.tsv'),sep='\t',index_col=0)
        for name, subset in [('all',f),('core',f[f.nucleo]),('other',f[~f.nucleo])]:
            a = np.log1p(t.loc[subset[subset.capa==db].id,m.sample_id].T.to_numpy())
            layers[db+'_'+name] = a-a.mean(1,keepdims=True)
    evaluate(m,layers,output)
