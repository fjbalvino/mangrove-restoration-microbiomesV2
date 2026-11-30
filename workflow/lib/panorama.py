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

