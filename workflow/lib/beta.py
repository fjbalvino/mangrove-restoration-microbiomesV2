"""Comparaciones de composición por localidad con parcelas completas."""
from itertools import permutations, product

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform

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

