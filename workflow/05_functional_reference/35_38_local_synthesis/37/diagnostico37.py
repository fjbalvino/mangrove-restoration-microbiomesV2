"""Diagnósticos posteriores de referencia, esfuerzo de secuenciación y dirección."""
import argparse
import runpy
from pathlib import Path
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
core=runpy.run_path(str(HERE/'37_convergencia_integrada.py'))
save=core['save']
layers=core['LAYERS']
cell=['sitio','cm']

def closest(v,out):
    a=v[v.estadio.isin(list("DEIA"))].copy()
    tab=[]
    for (s,h,k),g in a.groupby(cell+['capa']):
        rows=g.loc[g.groupby('escenario').distancia.idxmin()]
        base=rows.loc[rows.escenario=='base'].iloc[0]
        isA=g[(g.escenario=='base')&(g.estadio=='A')].distancia.item()
        tab.append(dict(sitio=s,cm=h,capa=k,mas_proximo=base.muestra,estadio=base.estadio,
            d_minima=base.distancia,d_avanzado=isA,orden_A=1+(g[(g.escenario=='base')].distancia<isA).sum(),
            n_perfiles=g.perfil.nunique(),n_variantes=len(rows),
            repite_minimo=(rows.perfil==base.perfil).sum(),A_primero=(rows.estadio=='A').sum()))
    save(pd.DataFrame(tab),out/'19_menor_distancia.csv')
    env=pd.read_csv(out/'02_ambiente_z.csv')
    d=core['anchor'](env,'D');c=core['anchor'](env,'C')
    names=['salinidad','Eh','sulfuro','N_amoniacal','pH']
    X=env[names].values
    df=env[core['BASE']].copy()
    df[names]=(X[d]-X[c])**2-(X-X[c])**2
    df['diferencia_cuadratica']=df[names].sum(1)
    df=df[df.estadio=='A']
    save(df,out/'20_componentes_ambientales.csv')
    t=pd.read_csv(out/'12_sensibilidad_asociaciones.csv')
    t=t[t.apply(lambda r: r.capa in r.cambio.split('+') or r.funcion in r.cambio.split('+'),axis=1)]
    sumt=t.groupby(['capa','funcion'],sort=False).agg(n=('escenario','size'),
        minimo=('rho_media','min'),maximo=('rho_media','max'),p_min=('p_Holm','min'),
        p_max=('p_Holm','max'),p_menor_005=('p_Holm',lambda x:sum(x<.05))).reset_index()
    save(sumt,out/'21_resumen_sensibilidad.csv')

def effort(q,inp,out):
    m,meta=core['check'](inp)
    assert m.muestra.equals(q.muestra)
    c=core['anchor'](q,'C')
    reads=meta.seq_filtered_read_pairs.to_numpy(float)
    lib=np.log(reads)
    # En cada estrato, la discrepancia con el esfuerzo de la referencia puede importar
    # incluso si la tendencia lineal con el esfuerzo de la muestra es débil.
    e=q.estadio.isin(list('EIA')).values
    rows=q.loc[e].reset_index(drop=True)
    _,_,z,_=core['stats'](rows)
    design=pd.get_dummies(rows.sitio+'_'+rows.cm.astype(str),dtype=float).to_numpy()
    absdiff=abs(lib-lib[c])
    stage=pd.get_dummies(rows.estadio+'_'+rows.cm.astype(str),dtype=float).to_numpy()
    ans=pd.DataFrame(core['PAIRS'],columns=['capa','funcion'])
    for k,X in [('r_discrepancia',np.c_[design,absdiff[e]]),
                ('r_discrepancia_y_estadio',np.c_[design,stage,absdiff[e]])]:
        ans[k]=core['residual'](X,z)
    # Mismo total mediano dentro de cada matriz antes de añadir uno y centrar.
    # Eliminar los ceros simultáneamente en ambas matrices de cada par es un
    # contraste más restrictivo que eliminar ceros únicamente de las funciones.
    base={}
    universales={}
    dims=[]
    for k,file in zip(layers[1:],['13_Kaiju_especies_conteos_pares.tsv','29_MAG_counts_95id_90aln.tsv',
                    'KO_complete_RPK.tsv','PFAM_complete_RPK.tsv']):
        ids,x=core['matrix'](inp/file,m)
        if k in ['KO','Pfam']:
            f=pd.read_csv(out/'04_filtros.csv.gz')
            f=f[f.capa==k].set_index('id').loc[ids]
            x=x[:,f.retener.to_numpy()]
        shared=(x>0).all(0)
        base[k]=core['distance'](core['clr'](x*(np.median(x.sum(1))/x.sum(1))[:,None]),c)
        universales[k]=core['distance'](core['clr'](x[:,shared],0),c)
        dims.append(dict(capa=k,n=x.shape[1],n_siempre_detectadas=shared.sum(),total_mediano=np.median(x.sum(1))))
    save(pd.DataFrame(dims),out/'22_paneles_comunes.csv')
    contrasts=[]
    for label,dist in [('total_mediano_conjunto',base),('sin_ceros_sin_pseudocuenta',universales)]:
        t=q.copy()
        for k in layers[1:]:
            t[k]=dist[k]
        b=core['stats'](t[e])[0]
        for a in ['rho_media','p_Holm']:
            ans[a+'_'+label]=b[a]
        d=core['anchor'](q,'D')
        t=t[core['BASE']].copy()
        t['escenario']=label
        for k in layers[1:]:
            t['g_'+k]=core['pct'](dist[k],d)
        contrasts.append(t[t.estadio.isin(list('EIA'))])
    save(ans,out/'23_control_esfuerzo_y_ceros.csv')
    save(pd.concat(contrasts),out/'24_contrastes_adicionales.csv')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('resultados',type=Path)
    ap.add_argument('--insumos',type=Path,default=HERE.parent/'insumos')
    opt=ap.parse_args()
    closest(pd.read_csv(opt.resultados/'07_variantes.csv'),opt.resultados)
    effort(pd.read_csv(opt.resultados/'01_distancias.csv'),opt.insumos,opt.resultados)
