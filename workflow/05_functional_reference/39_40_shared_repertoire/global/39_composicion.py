#!/usr/bin/env python3
"""Contrastes de localidad en composición funcional para perfiles completos."""
from pathlib import Path
from itertools import permutations, product, combinations
import argparse
import hashlib
import json
import platform
import numpy as np
import pandas as pd

SITES = ['Carmen','Cozumel','Tuxpan']
STAGES = ['Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved']
LAYERS = {'KO':(8416,8402,7802), 'Pfam':(8034,8014,7190)}
HERE = Path(__file__).resolve().parent


def check_inputs(folder):
    for line in (HERE / 'huellas_39.sha256').read_text().splitlines():
        digest, name = line.split()
        with open(folder / name,'rb') as stream:
            if hashlib.file_digest(stream,'sha256').hexdigest() != digest:
                raise ValueError('La huella de entrada difiere de la del análisis 37: ' + name)
    m = pd.read_csv(folder / 'metadata_restauracion_manglares.csv')
    m = m.sort_values(['locality','profile_id','depth_cm']).reset_index(drop=True)
    assert m.sample_id.is_unique and len(m) == 51
    assert m.profile_id.nunique() == 17
    assert m.seq_filtered_read_pairs.gt(0).all()
    for _, g in m.groupby('profile_id'):
        assert list(g.depth_cm) == [5,20,40]
        assert g.locality.nunique() == g.restoration4.nunique() == g.sampling.nunique() == 1
    p = m.iloc[::3].copy().reset_index(drop=True)
    n = pd.crosstab(p.locality,p.restoration4).loc[SITES,STAGES].values
    np.testing.assert_array_equal(n,[[1,1,2,1,1],[1,1,2,1,1],[1,1,1,1,1]])
    return m,p


def get_matrix(folder, layer, samples):
    frames = []
    for kind in ['RPK','counts']:
        raw = pd.read_csv(folder / (layer.upper() + '_complete_' + kind + '.tsv'),
                          sep='\t',index_col=0,keep_default_na=False)
        assert raw.shape[1] == 51 and raw.index.is_unique and set(raw.columns) == set(samples)
        assert all(str(x).strip() for x in raw.index)
        frame = raw.loc[:,samples].T
        assert np.isfinite(frame.values).all() and (frame.values >= 0).all()
        assert frame.sum(axis=1).gt(0).all()
        frames.append(frame)
    assert frames[0].columns.equals(frames[1].columns)
    r,c = [f.to_numpy(dtype=float) for f in frames]
    np.testing.assert_array_equal(r>0,c>0)
    occ = (r>0).sum(0)
    keep = (occ>=26) & (c.sum(0)>=10) & (np.ptp(np.log1p(r),axis=0)>0)
    assert (r.shape[1],(occ>0).sum(),keep.sum()) == LAYERS[layer]
    return r[:,keep],r[:,occ>0]


def transformed(x,all_positive):
    def clr(y,k=1):
        a = np.log(y+k)
        return a-a.mean(1,keepdims=True)
    totals = x.sum(axis=1,keepdims=True)
    yield 'base',clr(x)
    yield 'pc_0.5',clr(x,0.5)
    yield 'pc_2',clr(x,2)
    yield 'total_mediano',clr(x*np.median(totals)/totals)
    yield 'detectados',clr(all_positive)
    yield 'sin_ceros',clr(x[:,(x>0).all(0)],0)
    yield 'Hellinger',np.sqrt(x/totals)


def labels(p):
    return p.restoration4.map(STAGES.index).to_numpy(),p.locality.map(SITES.index).to_numpy()


def all_assignments(stage,site):
    # Keep the site counts in each stage, including 2 + 2 + 1 in Intermediate.
    blocks = [np.flatnonzero(stage == j) for j in np.unique(stage)]
    values = [sorted(set(permutations(site[ii]))) for ii in blocks]
    perm = np.array([[v for row in rows for v in row] for rows in product(*values)],dtype=np.int8)
    perm = perm[:,np.argsort(np.concatenate(blocks))]
    assert len(perm) == 38880 and np.all(perm == site,axis=1).sum() == 1
    assert len(np.unique(perm,axis=0)) == len(perm)
    return perm


def setup(stage,site,perm=None):
    n = len(stage)
    z = np.eye(5)[stage]
    s = np.eye(3)[site,:2]     # Tuxpan = reference, for design coding only
    h0 = z @ np.linalg.pinv(z)
    r = np.eye(n)-h0
    inv = np.linalg.inv(s.T @ r @ s)
    h = r @ s @ inv @ s.T @ r
    d = n-np.linalg.matrix_rank(np.c_[z,s])
    assert np.isclose(np.trace(h),2) and d == n-len(np.unique(stage))-2
    if perm is None:
        return r,h,d
    # Permuting site within stage leaves S'RS unchanged. The rank-two
    # factor avoids projecting thousands of features for every allocation.
    a = np.eye(3)[perm,:2]
    v = (r @ a) @ np.linalg.cholesky(inv)
    np.testing.assert_allclose(v[np.all(perm==site,axis=1)][0] @ v[np.all(perm==site,axis=1)][0].T,h,atol=1e-12)
    return r,h,d,v


def effects(y,basis):
    r,h,d = basis[:3]
    g = y @ y.T
    total = np.trace(g)-g.sum()/len(g)
    residual0 = (r*g).sum()
    gain = (h*g).sum()
    residual = residual0-gain
    assert min(total,residual,gain)>0
    ans = dict(pseudo_F=(gain/2)/(residual/d),R2_marginal=gain/total,R2_parcial=gain/residual0)
    if len(basis)==4:
        v = basis[3]
        vals = np.einsum('nik,nik->n',v,g@v)
        k = int(np.count_nonzero(vals>=gain-1e-10*total))
        assert 0<k<=len(v)
        ans.update(gl_localidad=2,gl_error=int(d),extremos=k,asignaciones=len(v),p=k/len(v))
    return ans


def holm(values):
    v = np.array(values)
    order = np.argsort(v)
    ranked = np.minimum(1,np.maximum.accumulate(v[order]*np.arange(len(v),0,-1)))
    return ranked[np.argsort(order)]


def diagnostics(y,basis,key,p,stage,site):
    r,h,d,_ = basis
    z = np.eye(5)[stage]
    design = np.c_[z,np.eye(3)[site,:2]]
    b = np.linalg.lstsq(design,y,rcond=None)[0]
    residuals = y-design@b
    # Independent check of the marginal pseudo-F via least squares.
    sse = np.sum(residuals**2)
    sse0 = np.sum((y-z@np.linalg.lstsq(z,y,rcond=None)[0])**2)
    np.testing.assert_allclose((sse0-sse)*d/(2*sse),key['pseudo_F'],rtol=1e-10)
    loc = np.c_[np.full((3,5),0.2),np.eye(3)[:,:2]]@b
    distances = [dict(capa=key['capa'],respuesta=key['respuesta'],
                      sitio_a=SITES[i],sitio_b=SITES[j],
                      distancia=np.linalg.norm(loc[i]-loc[j]))
                 for i,j in combinations(range(3),2)]
    # Descriptive dispersion check. Correct each squared residual for leverage.
    dev = np.linalg.norm(residuals,axis=1)/np.sqrt(np.diag(r-h))
    disp = [dict(capa=key['capa'],respuesta=key['respuesta'],sitio=name,
                 n=int((site==i).sum()),media_residuo=dev[site==i].mean(),
                 mediana_residuo=np.median(dev[site==i])) for i,name in enumerate(SITES)]
    leave = []
    for kind,groups in [('perfil',p.profile_id.values),('estadio',p.restoration4.values)]:
        for unit in np.unique(groups):
            ok = groups!=unit
            eff = effects(y[ok],setup(stage[ok],site[ok]))
            leave.append(dict(capa=key['capa'],respuesta=key['respuesta'],omitir=kind,
                              unidad=unit,n=int(ok.sum()),**eff))
    return distances,disp,leave


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inputs',required=True,type=Path)
    ap.add_argument('--out',required=True,type=Path)
    args = ap.parse_args()
    if not __debug__:
        ap.error('Ejecutar sin la opción -O')
    if args.out.exists():
        ap.error('La carpeta de salida debe ser nueva')
    m,p = check_inputs(args.inputs)
    stage,site = labels(p)
    basis = setup(stage,site,all_assignments(stage,site))
    fits,va,ds,di,loo,qc = [],[],[],[],[],[]
    for layer in LAYERS:
        x,all_detected = get_matrix(args.inputs,layer,m.sample_id)
        for name,g in m.groupby('locality'):
            xx = x[g.index]
            qc.append(dict(capa=layer,sitio=name,n_perfiles=g.profile_id.nunique(),
                           n_muestras=len(g),fechas='|'.join(sorted(g.sampling.unique())),
                           n_retenidos=x.shape[1],fraccion_ceros=np.mean(xx==0),
                           mediana_pares=g.seq_filtered_read_pairs.median(),
                           rpk_mediana=np.median(xx.sum(1))))
        for version,a in transformed(x,all_detected):
            block = a.reshape(17,3,-1)
            for response,y in [('media',block.mean(1)),('delta40_5',block[:,2]-block[:,0])]:
                key = dict(capa=layer,respuesta=response,variante=version,n_funciones=y.shape[1],
                           **effects(y,basis))
                va.append(key)
                if version=='base':
                    fits.append(key)
                    distances,disp,leave = diagnostics(y,basis,key,p,stage,site)
                    ds.extend(distances)
                    di.extend(disp)
                    loo.extend(leave)
    primary = pd.DataFrame(fits)
    primary['p_Holm'] = primary.groupby('respuesta').p.transform(holm)
    primary['p_Holm_4'] = holm(primary.p)
    print(primary.to_string(index=False))
    args.out.mkdir(parents=True)
    for data,name in [(primary,'01_global'),(ds,'02_pares'),(di,'03_residuos'),
                      (loo,'04_omitir'),(va,'05_sensibilidad'),(qc,'06_control')]:
        pd.DataFrame(data).to_csv(args.out / (name+'.csv'),index=False,float_format='%.15g')
    (args.out/'versiones.json').write_text(json.dumps(dict(python=platform.python_version(),
        numpy=np.__version__,pandas=pd.__version__,semilla=None),indent=2)+'\n')


if __name__=='__main__':
    main()
