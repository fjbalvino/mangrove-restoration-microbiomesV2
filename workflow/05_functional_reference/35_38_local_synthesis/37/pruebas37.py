#!/usr/bin/env python3
"""Auditoría independiente de los productos del análisis 37, en modo de lectura.

Uso: python 37/pruebas37.py resultados/37_convergencia_integrada_...
Solo requiere las tablas de salida, NumPy y pandas. No importa el código del
análisis. La distribución principal se reconstruye desde la tabla 01 por
aritmética entera de rangos sin empates. No reanota ni reprocesa lecturas.
"""
import argparse
import itertools
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd

LAYERS = ['Ambiente', 'Kaiju', 'MAG', 'KO', 'Pfam']
PAIRS = list(itertools.product(LAYERS[:3], LAYERS[3:]))
SITES = ['Carmen', 'Cozumel', 'Tuxpan']
DEPTHS = [5, 20, 40]
CELL = ['sitio', 'cm']


def compare(x, y):
    np.testing.assert_allclose(x, y, atol=2e-9, rtol=1e-10, equal_nan=False)


def holm(counts):
    # Para cada umbral de p, contar las pruebas que aún no se descartan.
    return np.array([min(1., max(int(t) * np.count_nonzero(counts >= t)
                                for t in counts if t <= v) / 3456)
                     for v in counts])


def exact(data):
    """Media de nueve rho, sin matrices de correlación ni rangos normalizados.

    Con n perfiles sin empates, rho = 1 − suma(d²) / [n(n²−1)/6].
    Se conservan enteros hasta la división final. La misma permutación
    reordena los perfiles de las tres profundidades en cada localidad.
    """
    parts, observed = [], []
    den = math.lcm(10, 4)  # denominadores para n = 4 y n = 3
    for site in SITES:
        g = data[data.sitio == site].sort_values(['cm', 'perfil'])
        n = g.perfil.nunique()
        assert n in [2, 3, 4] and len(g) == n * 3
        assert list(g.perfil) == sorted(g.perfil.unique()) * 3
        assert list(g.cm) == np.repeat(DEPTHS, n).tolist()
        x = g[LAYERS].to_numpy().reshape(3, n, 5)
        assert np.isfinite(x).all() and (np.diff(np.sort(x, axis=1), axis=1) > 0).all(), 'Revisar empates'
        ranks = x.argsort(axis=1).argsort(axis=1)
        perm = np.array(list(itertools.permutations(range(n))))
        output = []
        for i, j in itertools.product(range(3), range(3, 5)):
            diff = ranks[:, perm, i] - ranks[:, None, :, j]
            factor = den // (n * (n*n - 1) // 6)
            output.append(den - (diff**2).sum(axis=2) * factor)
        block = np.stack(output, axis=-1)
        observed.extend(block[:, 0, :])
        parts.append(block.sum(axis=0))
    order = np.array(list(itertools.product(*(range(len(v)) for v in parts))))
    null = sum(part[order[:, k]] for k, part in enumerate(parts))
    assert np.all(null.sum(0) == 0)
    hits = (abs(null) >= abs(null[0])).sum(axis=0)
    return np.array(observed) / den, null / (9 * den), hits


def check_summary(table, local, null, hits):
    assert list(zip(table.capa, table.funcion)) == PAIRS
    compare(table.rho_media, null[0])
    compare(table.positivas, (local > 0).sum(axis=0))
    compare(table.orden_identico, (local == 1).sum(axis=0))
    compare(table.extremos, hits)
    assert len(null) == 3456 and (table.permutaciones == 3456).all()
    compare(table.p, hits / 3456)
    compare(table.p_Holm, holm(hits))


def run(out):
    def read(i):
        matches = list(out.glob(f'{i:02d}_*.csv*'))
        assert len(matches) == 1, (i, matches)
        return pd.read_csv(matches[0])

    assert json.loads((out / 'control.json').read_text())['estado'] == 'COMPLETADO'
    q = read(1).set_index('muestra', verify_integrity=True)
    assert len(q) == 51 and q.perfil.nunique() == 17
    assert q.groupby('perfil').cm.apply(lambda x: sorted(x) == DEPTHS).all()
    assert (q.groupby('perfil')[['estadio', 'sitio']].nunique() == 1).all().all()
    gcols = ['g_' + k for k in LAYERS]
    for (site, cm), g in q.groupby(CELL):
        n = 1 if site == 'Tuxpan' else 2
        assert sorted(g.estadio) == sorted('DEAC' + 'I' * n)
        dist = g[LAYERS].to_numpy()
        assert (dist >= 0).all()
        compare(dist[g.estadio == 'C'], 0)
        compare(g[gcols], 100 * (1 - dist / dist[g.estadio == 'D']))
    z = q[q.estadio.isin(list('EIA'))]
    assert len(z) == 33 and z.perfil.nunique() == 11
    local, null, hits = exact(z)
    check_summary(read(9), local, null, hits)
    assert list(hits) == [1789, 504, 2, 1, 140, 11]
    rows = read(10).set_index(CELL).loc[list(itertools.product(SITES, DEPTHS))]
    compare(rows[[a + '_' + b for a, b in PAIRS]], local)
    with np.load(out / '13_permutaciones.npz', allow_pickle=False) as obj:
        assert obj['pares'].tolist() == [list(v) for v in PAIRS]
        compare(obj['rho'], null)
    print('OK · 6 asociaciones, 3456 permutaciones por perfil y 20736 valores nulos. Extremos:', *hits)

    omit = read(11)
    assert set(omit.sin_perfil) == set(z.perfil)
    for profile, table in omit.groupby('sin_perfil'):
        compare(table.rho_media, exact(z[z.perfil != profile])[1][0])
    variants = read(7).pivot(index='muestra', columns=['capa', 'escenario'], values='distancia')
    assert len(variants) == 51 and not variants.isna().any().any()
    for k in LAYERS:
        compare(variants.loc[q.index, (k, 'base')], q[k])
    sensitivity = read(12)
    for (changed, scenario), group in sensitivity.groupby(['cambio', 'escenario']):
        test = z.copy()
        for k in changed.split('+'):
            test[k] = variants[(k, scenario)]
        check_summary(group, *exact(test))
    for r in read(21).itertuples():
        group = sensitivity[(sensitivity.capa == r.capa) & (sensitivity.funcion == r.funcion)]
        a = group[group.cambio.map(lambda item: bool({r.capa, r.funcion} & set(item.split('+'))))]
        compare([r.n, r.minimo, r.maximo, r.p_min, r.p_max, r.p_menor_005],
                [len(a), a.rho_media.min(), a.rho_media.max(), a.p_Holm.min(), a.p_Holm.max(), (a.p_Holm < .05).sum()])
    extra = read(23)
    for scenario, group in read(24).groupby('escenario'):
        # Dentro del estrato, el negativo del porcentaje tiene los mismos rangos que la distancia.
        test = z.copy()
        for k in LAYERS[1:]:
            test[k] = -group.set_index('muestra')['g_' + k]
        _, reference, counts = exact(test)
        compare(extra['rho_media_' + scenario], reference[0])
        compare(extra['p_Holm_' + scenario], holm(counts))
    print('OK · 11 omisiones,', len(sensitivity)//6, 'escenarios de sensibilidad y 2 controles adicionales.')

    control = read(17)
    b = read(18)
    assert len(b) == 54 and (b.pares_distancias == b.perfiles * (b.perfiles - 1) // 2).all()
    pairmeans = b.groupby(['capa', 'funcion']).rho.mean().loc[PAIRS]
    compare(control.rho_media, pairmeans)
    compare(control.extremos, [546, 970, 4, 5, 3, 7])
    compare(control.p, control.extremos / 3456)
    compare(control.p_Holm, holm(control.extremos.to_numpy()))
    print('OK · Control sin anclas, medias locales y Holm separado. Extremos cotejados con la corrida de referencia.')

    geo = read(8).set_index(CELL + ['capa'], verify_integrity=True)
    assert len(geo) == 45
    compare(geo.d_AC**2, geo.d_DA**2 + geo.d_DC**2 - 2 * geo.d_DA * geo.d_DC * geo.coseno)
    env = read(20)
    compare(env.iloc[:, 5:10].sum(axis=1), env.diferencia_cuadratica)
    for r in env.itertuples():
        v = geo.loc[(r.sitio, r.cm, 'Ambiente')]
        compare(r.diferencia_cuadratica, v.d_DC**2 - v.d_AC**2)
    contributions = read(5)
    assert len(contributions) == 9 * (7802 + 7190)
    compare(contributions.aporte_cuadratico, contributions.diferencia_CLR_D**2 - contributions.diferencia_CLR_A**2)
    summed = contributions.groupby(CELL + ['capa']).aporte_cuadratico.sum()
    for r in read(6).itertuples():
        key = (r.sitio, r.cm, r.capa)
        v = geo.loc[key]
        compare([summed.loc[key], r.aporte_ceros + r.aporte_positivos, r.cambio_d2], v.d_DC**2 - v.d_AC**2)
    a = read(15).set_index('muestra', verify_integrity=True)
    assert len(a) == 9 and set(a.index) == set(z.index[z.estadio == 'A'])
    compare(a[gcols], z.loc[a.index, gcols])
    for k in LAYERS:
        compare(a['signo_estable_' + k].astype(int), ((a['min_' + k] > 0) | (a['max_' + k] < 0)).astype(int))
    print('OK · Anclas, geometría, aportes ambientales y funcionales, y 9 contrastes avanzados.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Usar Python sin -O')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('resultados', type=Path)
    run(parser.parse_args().resultados)
