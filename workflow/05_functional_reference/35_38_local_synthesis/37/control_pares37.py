#!/usr/bin/env python3
"""Control de sensibilidad del análisis 37 mediante comparaciones por pares.

Uso: python 37/control_pares37.py resultados/37_convergencia_integrada_...
Conserva los filtros funcionales y el escalado ambiental de las 51 muestras.
Para cada sitio y profundidad se calculan distancias entre muestras de E/I/A.
El control no utiliza D ni C como anclas. No trata las distancias como réplicas.
"""
import argparse
from itertools import permutations, product
from pathlib import Path
import runpy

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
core = runpy.run_path(str(HERE / '37_convergencia_integrada.py'))
LAYERS, PAIRS = core['LAYERS'], core['PAIRS']
TOL = 1e-12


def coordinates(inp, out):
    """Reconstruir coordenadas de referencia del análisis base y cotejar la corrida."""
    m, meta = core['check'](inp)
    env, _ = core['env'](m, meta)
    coords = [env['base']]
    for file in ('13_Kaiju_especies_conteos_pares.tsv', '29_MAG_counts_95id_90aln.tsv'):
        _, x = core['matrix'](inp / file, m)
        coords.append(core['clr'](x))
    filters = pd.read_csv(out / '04_filtros.csv.gz')
    for k, expected in [('KO', 7802), ('Pfam', 7190)]:
        ids, x = core['matrix'](inp / (k.upper() + '_complete_RPK.tsv'), m)
        rows = filters.loc[filters.capa == k].set_index('id', verify_integrity=True)
        mask = rows.loc[ids, 'retener'].to_numpy()
        assert mask.dtype == bool and mask.sum() == expected
        coords.append(core['clr'](x[:, mask]))

    # La única comparación con C en este script verifica la consistencia del insumo.
    baseline = pd.read_csv(out / '01_distancias.csv').set_index('muestra', verify_integrity=True)
    assert len(baseline) == len(m) == 51
    c = core['anchor'](m, 'C')
    for name, mat in zip(LAYERS, coords, strict=True):
        np.testing.assert_allclose(core['distance'](mat, c), baseline.loc[m.muestra, name],
                                   atol=1e-9, rtol=1e-10)
    return m, coords


def pair_stats(m, coords):
    """Permutación simultánea de filas y columnas por perfil en las tres profundidades."""
    use = m[m.estadio.isin(list('EIA'))]
    assert len(use) == 33 and use.perfil.nunique() == 11
    local, site_sums = [], []
    for s in core['SITES']:
        site = use[use.sitio == s]
        profiles = sorted(site.perfil.unique())
        n = len(profiles)
        assert n == (3 if s == 'Tuxpan' else 4)
        permutations_site = np.array(list(permutations(range(n))))
        a, b = np.triu_indices(n, 1)
        # Las etiquetas se permutan por perfil, nunca por par de muestras.
        # Cada fila reordena los dos índices del mismo conjunto de pares.
        first, second = permutations_site[:, a], permutations_site[:, b]
        sums = np.zeros((len(permutations_site), len(PAIRS)))
        for h in core['DEPTH']:
            g = site[site.cm == h].sort_values('perfil')
            assert list(g.perfil) == profiles
            dis = np.stack([pdist(mat[g.index], metric='euclidean') for mat in coords])
            z = rankdata(dis, axis=1, method='average')
            z -= z.mean(axis=1, keepdims=True)
            norms = np.linalg.norm(z, axis=1, keepdims=True)
            assert np.all(norms > 0)
            z /= norms
            reordered = np.stack([squareform(row)[first, second] for row in z[:3]], axis=1)
            perm_corr = (reordered @ z[3:].T).reshape(len(permutations_site), len(PAIRS))
            np.testing.assert_allclose(perm_corr[0], (z[:3] @ z[3:].T).ravel(), atol=TOL)
            sums += perm_corr
            for (l, r), rho in zip(PAIRS, perm_corr[0], strict=True):
                local.append(dict(sitio=s, cm=h, perfiles=n, pares_distancias=len(a),
                                  capa=l, funcion=r, rho=0. if abs(rho) < TOL else rho))
        site_sums.append(sums)

    # Cada una de las nueve combinaciones localidad-profundidad tiene peso 1/9.
    null = np.stack([sum(rows) / 9 for rows in product(*site_sums)])
    assert null.shape == (3456, 6)
    np.testing.assert_allclose(null.mean(axis=0), 0., atol=TOL)
    local = pd.DataFrame(local)
    rho = local.rho.to_numpy().reshape(9, 6)
    obs = rho.mean(axis=0)
    np.testing.assert_allclose(null[0], obs, atol=TOL)
    hits = (np.abs(null) >= np.abs(obs) - TOL).sum(axis=0)
    tab = pd.DataFrame(PAIRS, columns=['capa', 'funcion'])
    tab['rho_media'] = obs
    tab['positivas'] = (rho > TOL).sum(axis=0)
    tab['orden_identico'] = np.isclose(rho, 1., atol=TOL).sum(axis=0)
    tab['extremos'] = hits
    tab['permutaciones'] = len(null)
    tab['p'] = hits / len(null)
    # Familia de seis contrastes del control, separada de la prueba principal.
    tab['p_Holm'] = core['holm'](tab.p.to_numpy())
    return tab, local


def main():
    if not __debug__:
        raise RuntimeError('Usar Python sin -O')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('resultados', type=Path)
    ap.add_argument('--insumos', type=Path, default=HERE.parent / 'insumos')
    args = ap.parse_args()
    tab, local = pair_stats(*coordinates(args.insumos, args.resultados))
    core['save'](tab, args.resultados / '17_control_distancias_entre_pares.csv')
    core['save'](local, args.resultados / '18_control_pares_por_sitio_y_profundidad.csv')
    print(tab.round(6).to_string(index=False))


if __name__ == '__main__':
    main()
