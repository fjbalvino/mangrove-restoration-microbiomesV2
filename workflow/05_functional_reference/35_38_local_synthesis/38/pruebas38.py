#!/usr/bin/env python3
"""Auditoría del análisis 38 a partir de sus resultados, sin modificarlos.

Uso: python 38/pruebas38.py resultados/38_procesos_locales_...
El control se inicia en los valores normalizados de 04 y la taxonomía de 05.
No vuelve a anotar ni a asignar lecturas. La enumeración ordinal se reconstruye
sin importar el script de análisis, por puntuaciones enteras y multiplicidades.
"""
import argparse
import itertools
from pathlib import Path

import numpy as np
import pandas as pd

META = ['muestra', 'perfil', 'sitio', 'cm', 'estadio']
PANEL = ['ciclo', 'panel']
CELL = ['sitio', 'cm']
ROW = META + PANEL
V = ('primary', 'fractional', 'reference56', 'both_mates', 'supported_fractional')
SITES = ('Carmen', 'Cozumel', 'Tuxpan')
DEPTH = (5, 20, 40)
EPS = 1e-12


def near(x, y):
    np.testing.assert_allclose(x, y, rtol=5e-10, atol=5e-11, equal_nan=True)


def compare(actual, expected, key):
    left = actual.set_index(key, verify_integrity=True).sort_index()
    right = expected.set_index(key, verify_integrity=True).sort_index()
    pd.testing.assert_frame_equal(left[right.columns], right, check_dtype=False,
                                  check_exact=False, rtol=5e-10, atol=5e-11)


def reconstruct(read):
    spec = read(2)
    assert len(spec) == 20 and spec.panel.is_unique
    eligible = spec[spec.elegible]
    assert len(eligible) == 17 and eligible[list(V)].all().all()
    assert (eligible.n_ko > 1).sum() == 10
    u = read(4)
    assert not u.duplicated(['muestra', 'panel', 'variante', 'KO']).any()
    assert len(u) == 51 * 5 * eligible.n_ko.sum() and set(u.variante) == set(V)
    design = u[META].drop_duplicates()
    assert len(design) == 51 and design.muestra.is_unique and design.perfil.nunique() == 17
    for _, group in design.groupby('perfil'):
        assert tuple(sorted(group.cm)) == DEPTH
        assert group.sitio.nunique() == group.estadio.nunique() == 1
    for (site, _), group in design.groupby(CELL):
        assert sorted(group.estadio) == sorted('DEIAC' if site == 'Tuxpan' else 'DEIIAC')
    assert (u.valor > 1e-7).all() and np.isfinite(u.valor).all()
    by = CELL + PANEL + ['variante', 'KO']
    for anchor in 'CD':
        ref = u[u.estadio == anchor][by + ['valor']].rename(columns={'valor':anchor})
        u = u.merge(ref, how='left', on=by, validate='m:1')
    ratios = u.valor / u.C
    u['z'] = np.log2(ratios)
    near(u.log2_RC, u.z)
    near(u.ganancia, np.abs(np.log2(u.D / u.C)) - np.abs(u.z))
    # Media geométrica por producto; dispersión por diferencias de pares.
    # La suma de diferencias cuadradas de pares es n² veces la varianza poblacional.
    rows = []
    for r in eligible.itertuples():
        part = u[u.panel == r.panel]
        keys = r.KO.split(';')
        assert set(part.KO) == set(keys) and len(keys) == r.n_ko
        out = {}
        for col in ['valor', 'C', 'D']:
            mat = part.pivot(index=ROW + ['variante'], columns='KO', values=col)
            assert mat.shape == (51*5, r.n_ko) and mat.notna().all().all()
            out[col] = mat[keys].to_numpy()
        df = mat.index.to_frame(index=False)
        n = r.n_ko
        df['n_ko'] = n
        df['media_geometrica'] = np.prod(out['valor'], axis=1)**(1/n)
        df['razon_RC'] = df.media_geometrica / np.prod(out['C'], axis=1)**(1/n)
        df['log2_RC'] = np.log2(df.razon_RC)
        for col, tag in [('valor', ''), ('D', '_D')]:
            z = np.log2(out[col] / out['C'])
            df['max_abs'+tag] = np.max(np.abs(z), axis=1)
            df['dist_total'+tag] = np.linalg.norm(z, axis=1) / np.sqrt(n)
            df['dist_nivel'+tag] = np.abs(np.log2(np.prod(out[col] / out['C'], axis=1))) / n
            if n == 1:
                df['dist_composicion'+tag] = np.nan
            else:
                i, j = np.triu_indices(n, k=1)
                df['dist_composicion'+tag] = np.linalg.norm(z[:,i] - z[:,j], axis=1) / n
            near(df['dist_total'+tag]**2,
                 df['dist_nivel'+tag]**2 + df['dist_composicion'+tag].fillna(0)**2)
        for k in ('nivel','total','composicion'):
            df['ganancia_'+k] = df.pop('dist_'+k+'_D') - df['dist_'+k]
        rows.append(df)
    z = pd.concat(rows, ignore_index=True)
    compare(read(3), z, ROW + ['variante'])
    # Un cambio exclusivo de denominador se cancela dentro de la composición.
    grouped = z.pivot(index=ROW, columns='variante', values='dist_composicion')
    near(grouped.primary, grouped.reference56)
    print('OK · 03–04. Componentes, referencias, niveles y composición en', len(z), 'filas.')
    return z


def classify(z, read):
    tax = read(5)
    assert len(tax) == 33 and tax.muestra.is_unique
    for k in ['Kaiju', 'MAG']:
        assert (tax['min_'+k] <= tax['g_'+k]).all() and (tax['max_'+k] >= tax['g_'+k]).all()
    far = (tax.max_Kaiju < 0) & (tax.max_MAG < 0)
    assert (tax.ambos_lejos_estable == far).all()
    p = z[z.variante == 'primary'].drop(columns='variante')
    d = p[p.estadio == 'D'].set_index(CELL + PANEL)
    p = p[p.estadio.isin(list('EIA'))].merge(tax, on=META, validate='m:1')
    cols = ['muestra','razon_RC','log2_RC','dist_nivel','dist_composicion','dist_total']
    p = p.join(d[cols].add_suffix('_D'), on=CELL + PANEL, validate='m:1')
    p = p.set_index(ROW).sort_index()
    for key in ['ganancia_nivel','ganancia_total','ganancia_composicion','log2_RC','max_abs','max_abs_D']:
        v = z.pivot(index=ROW, columns='variante', values=key).loc[p.index, list(V)].to_numpy()
        p[key+'_min'] = v.min(1)
        p[key+'_max'] = v.max(1)
        if key.startswith('ganancia_'):
            singles = (p.n_ko == 1).to_numpy() & (key == 'ganancia_composicion')
            assert (np.isnan(v) == singles[:,None]).all()
            val = np.full(len(v), 'variable', dtype='object')
            val[(v > EPS).sum(1) == 5] = 'cerca'
            val[(v < -EPS).sum(1) == 5] = 'lejos'
            val[singles] = 'no_aplica'
            p[key.replace('ganancia_', 'direccion_')] = val
    p['ambas_dimensiones'] = (p.direccion_composicion == 'cerca') & (p.direccion_nivel == 'cerca')
    p['cruce_C'] = (p.razon_RC - 1) * (p.razon_RC_D - 1) < 0
    p['max_razon_abs'] = 2**p.max_abs_max
    p['min_razon_nivel'] = 2**p.log2_RC_min
    p['max_razon_nivel'] = 2**p.log2_RC_max
    p['componente_cercano_125'] = p.max_razon_abs <= 1.25
    p['taxones_lejos_componentes_cerca'] = p.componente_cercano_125 & p.ambos_lejos_estable
    p['D_tambien_cercano_125'] = 2**p.max_abs_D_max <= 1.25
    p['D_fuera_125'] = 2**p.max_abs_D_min > 1.25
    p['residual_factor_15'] = 'sin_clasificar'
    p.loc[p.max_razon_nivel <= 1/1.5, 'residual_factor_15'] = 'deficit'
    p.loc[p.min_razon_nivel >= 1.5, 'residual_factor_15'] = 'exceso'
    p = p.reset_index()
    a = p[p.estadio == 'A'].copy()
    assert len(a) == 153 and len(p) == 561
    compare(read(6), p, ROW)
    compare(read(7), a, ROW)
    compare(read(8), p[p.taxones_lejos_componentes_cerca], ROW)
    for r in read(9).itertuples():
        g = {'A':a, 'EIA':p}[r.estadios]
        near_set = g.max_razon_abs <= r.factor
        candidate = near_set & g.ambos_lejos_estable
        near([len(g), near_set.sum(), candidate.sum(),
              (candidate & (2**g.max_abs_D_min > r.factor)).sum(),
              (candidate & (2**g.max_abs_D_max <= r.factor)).sum(),
              (2**g.ganancia_nivel_min > r.factor).sum(), (2**(-g.ganancia_nivel_max) > r.factor).sum(),
              (g.max_razon_nivel <= 1/r.factor).sum(), (g.min_razon_nivel >= r.factor).sum()],
             [r.n,r.cerca_todos_ko,r.cerca_con_taxonomia_lejos,r.D_fuera,r.D_dentro,
              r.menor_brecha,r.mayor_brecha,r.deficit,r.exceso])
    panel = a.assign(n=1, acerca_base=(a.ganancia_nivel > EPS), acerca=(a.direccion_nivel=='cerca'),
                     aleja=(a.direccion_nivel=='lejos'), variable=(a.direccion_nivel=='variable'),
                     nivel_y_composicion=a.ambas_dimensiones, multicomponente=(a.n_ko>1),
                     dentro_125=a.componente_cercano_125, deficit_15=(a.residual_factor_15=='deficit'),
                     exceso_15=(a.residual_factor_15=='exceso'), taxones_lejos_ko_cerca=a.taxones_lejos_componentes_cerca)
    for n, idx in [(10,PANEL),(11,CELL)]:
        t = read(n)
        cols = [k for k in t if k not in idx and k != 'mediana_ganancia']
        sums = panel.groupby(idx)[cols].sum()
        sums['mediana_ganancia'] = panel.groupby(idx).ganancia_nivel.median()
        compare(t, sums.reset_index(), idx)
    print('OK · 05–11. Signos en cinco variantes, márgenes, candidatos y resúmenes.')
    print('Nivel en Avanzado', a.direccion_nivel.value_counts().to_dict(),
          'y acercamiento simultáneo en ambas dimensiones', int(a.ambas_dimensiones.sum()))


def order(z, read):
    fields = PANEL + CELL + ['variante']
    g = z[z.estadio != 'C'].groupby(fields + ['estadio']).dist_nivel
    means = g.mean().unstack()
    means.columns.name = None
    low, high = g.min().unstack().I, g.max().unstack().I
    delta = np.diff(means[list('DEIA')].to_numpy(), axis=1)
    means['orden_media'] = np.all(delta < 0, axis=1)
    means['orden_cada_I'] = (means.D > means.E) & (means.E > high) & (low > means.A)
    means['orden_inverso_cada_I'] = (means.D < means.E) & (means.E < low) & (high < means.A)
    assert len(means) == 17 * 9 * 5
    compare(read(14), means.reset_index(), fields)
    print('OK · 14. Orden por estadio y por cada perfil Intermedio en', len(means), 'comparaciones.')


def rank_score(vals):
    # Doble rango centrado por recuento de pares, empatados si corresponde.
    return np.sign(vals[:, None] - vals[None, :]).sum(axis=1).astype('int64')


def ordinal(z, read):
    # En Carmen y Cozumel se asignan los índices de D, E y A. Los dos restantes
    # son I indistinguibles. En Tuxpan queda un único I. La misma asignación
    # se aplica a los tres horizontes. Se agrupan las puntuaciones repetidas.
    base = z[(z.estadio != 'C') & (z.variante == 'primary')]
    def pick(n):
        r = read(n)
        return r[(r.variante == 'primary') & (r.distancia == 'dist_nivel')].set_index(PANEL,verify_integrity=True)
    tab, loc = pick(12), pick(13)
    assert len(tab) == len(loc) == 17
    hits = []
    for key, result in tab.iterrows():
        t = base[(base.ciclo == key[0]) & (base.panel == key[1])]
        values, weights = np.array([0.]), np.array([1], dtype='int64')
        totals = []
        for site in SITES:
            sub = t[t.sitio == site]
            ids = sub[['perfil','estadio']].drop_duplicates().set_index('perfil',verify_integrity=True)
            ranks = ids.estadio.map({'D':0,'E':1,'I':2,'A':3}).to_numpy()
            n = len(ids)
            scores = np.empty((n, 3), dtype='int64')
            for j,h in enumerate(DEPTH):
                x = sub[sub.cm==h].set_index('perfil').loc[ids.index, 'dist_nivel'].to_numpy()
                assert len(set(x)) == n
                scores[:,j] = rank_score(-x)
            # Como no hay empates en las distancias, la norma no cambia por horizonte.
            stage = rank_score(ranks)
            denom = np.sqrt((stage @ stage) * (scores[:,0] @ scores[:,0]))
            rho = stage @ scores / denom
            near(rho, loc.loc[key, [site+'_'+str(h) for h in DEPTH]].to_numpy(float))
            totals.append(rho.sum())
            # El conjunto de tres posiciones determina una asignación única.
            sums = []
            for pos in itertools.permutations(range(n),3):
                labels = np.full(n, 2)
                labels[list(pos)] = [0,1,3]
                sums.append(rank_score(labels) @ scores.sum(1))
            assert len(sums) == (24 if n==4 else 60)
            v, w = np.unique(sums,return_counts=True)
            values = np.add.outer(values, v/denom).ravel()
            weights = np.multiply.outer(weights, w).ravel()
        assert weights.sum() == 86400 == result.asignaciones
        near(np.average(values, weights=weights), 0)
        obs = sum(totals)/9
        near(obs,result.rho_media)
        for j,s in enumerate(SITES):
            near(np.delete(totals,j).mean()/3, result['sin_'+s])
        hits.append(weights[np.abs(values/9) >= abs(obs)-EPS].sum())
    near(hits,tab.extremos)
    raw = np.array(hits)/86400
    near(raw,tab.p)
    adjusted = [min(1., max(v*(raw >= v).sum() for v in raw if v<=x)) for x in raw]
    near(adjusted,tab.p_Holm)
    print('OK · 12–13. Gradiente de nivel primario en los 17 paneles, 86,400 asignaciones por panel.')
    print('Mínimos P y P ajustada por Holm', float(raw.min()), min(adjusted))


def extra(read):
    t=read(15)
    assert len(t)==102
    near(t.lecturas_987+t.lecturas_171+t.lecturas_382,t.reclutadas)
    for g in ['987','171','382']:
        near(t['pct_filtradas_'+g],t['lecturas_'+g]*100/t.filtradas)
        near(t['pct_reclutadas_'+g],t['lecturas_'+g]*100/t.reclutadas)
    t=t.query('amplitud_minima==0')
    assert np.round(t.pct_filtradas_987.mean(),2)==22.94 and np.round(t.pct_reclutadas_987.mean(),2)==71.22
    f=read(16)
    s=read(17)
    for stage in 'DAC':
        m=f[f.estadio==stage].groupby(CELL+PANEL).fragmentos.min()
        near(s['min_'+stage],m.reindex(pd.MultiIndex.from_frame(s[CELL+PANEL])))
    near(s.min_DAC,s[['min_D','min_A','min_C']].min(axis=1))
    for r in read(18).itertuples():
        b=s[s.min_DAC>=r.minimo-1e-6]
        assert len(b)==r.n and b.taxones_lejos_componentes_cerca.sum()==r.cercanos_con_taxonomia_lejos
        assert [r.acerca,r.aleja,r.variable]==[sum(b.direccion_nivel==k) for k in ['cerca','lejos','variable']]
    print('OK · 15–18. Lecturas por grupo y respaldo mínimo del contraste.')
    x=read(6)
    for r in read(19).itertuples():
        # Permutar la marca taxonómica, en lugar de las funciones.
        v=x.assign(match=x.max_razon_abs<=r.factor).groupby(['sitio','perfil','cm']).agg(n=('match','sum'),flag=('ambos_lejos_estable','first'))
        joint=np.array([0])
        for site in SITES:
            h=v.loc[site]
            n=h.n.unstack().values
            flags=h.flag.unstack().values
            values=np.array([(n*flags[list(order)]).sum(0) for order in itertools.permutations(range(len(n)))])
            local=read(20).query("sitio==@site and factor==@r.factor").sort_values('cm')
            near(values[0],local.observados)
            near(values.mean(0),local.esperados)
            near(values.min(0),local.minimo)
            near(values.max(0),local.maximo)
            joint=np.add.outer(joint,values.sum(1)).ravel()
        assert len(joint)==3456 and joint[0]==r.observados and (joint>=joint[0]).sum()==r.al_menos
        near([joint.mean(),joint.min(),joint.max()],[r.esperados,r.minimo,r.maximo])
    print('OK · 19–20. Reasignación por perfil en los cuatro márgenes.')
    v=read(21); a=read(22)
    assert len(v)==612 and len(a)==153 and (v.minimo<=v.maximo+EPS).all() and (v.minimo_C<=v.maximo_C+EPS).all()
    near(v.razon_inferior,v.minimo/v.maximo_C.where(v.maximo_C>0))
    near(v.razon_superior,v.maximo/v.minimo_C.where(v.minimo_C>0))
    for r in a.itertuples():
        u=v[(v.sitio==r.sitio)&(v.cm==r.cm)&(v.panel==r.panel)]
        for st in ['D','A']:
            h=u[u.estadio==st]
            outcome='indeterminada'
            if (h.razon_inferior>=.8).all() and (h.razon_superior<=1.25).all():outcome='dentro'
            if (h.razon_inferior>1.25).any() or (h.razon_superior<.8).any():outcome='fuera'
            assert len(h)>0 and getattr(r,'cota_'+st)==outcome
    best=a[a.candidato_cotas]
    assert len(best)==3 and set(best.panel)=={'AprAB','DsrAB','PstSCAB'} and set(best.cm)=={5} and set(best.sitio)=={'Tuxpan'}
    assert list(best.loc[best.ambas_dimensiones,'panel'])==['PstSCAB']
    print('OK · 21–22. Cotas de asignación por componente y por panel.')


def main():
    if not __debug__:
        raise RuntimeError('Ejecutar Python sin la opción -O')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('resultados', type=Path)
    args = parser.parse_args()
    def read(n):
        files = list(args.resultados.glob(f'{n:02d}_*.csv'))
        assert len(files) == 1, files
        return pd.read_csv(files[0])
    z = reconstruct(read)
    classify(z, read)
    ordinal(z, read)
    order(z, read)
    extra(read)


if __name__ == '__main__':
    main()
