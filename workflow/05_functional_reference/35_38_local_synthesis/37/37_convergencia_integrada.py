#!/usr/bin/env python3
"""Análisis 37. Comparación de distancias en los mismos perfiles, con anclas D y C."""
import argparse, hashlib, json, itertools, platform
from pathlib import Path
from datetime import datetime
from zoneinfo import ZoneInfo
import numpy as np
import pandas as pd
import scipy
from scipy.stats import rankdata

HERE=Path(__file__).resolve().parent
SITES=['Carmen','Cozumel','Tuxpan']
DEPTH=[5,20,40]
LAYERS=['Ambiente','Kaiju','MAG','KO','Pfam']
CELL=['sitio','cm']
PAIRS=list(itertools.product(LAYERS[:3],LAYERS[3:]))
BASE=['muestra','perfil','sitio','cm','estadio']
ET=dict(zip(['Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved'],'DEIAC'))
TOL=1e-12

def save(x,file):
    comp={'method':'gzip','mtime':0,'compresslevel':4} if file.suffix=='.gz' else None
    x.to_csv(file,index=False,float_format='%.15g',compression=comp)

def check(inp):
    for line in (HERE/'huellas.sha256').read_text().splitlines():
        sha,file=line.split()
        with open(inp/file,'rb') as stream:
            assert hashlib.file_digest(stream,'sha256').hexdigest()==sha,file
    m=pd.read_csv(inp/'01_perfiles_ambiente.csv').sort_values(['sitio','perfil','cm']).reset_index(drop=True)
    meta=pd.read_csv(inp/'metadata_restauracion_manglares.csv').set_index('sample_id',verify_integrity=True)
    assert m.shape==(51,12) and m.muestra.is_unique and m.perfil.nunique()==17 and set(m.muestra)==set(meta.index)
    meta=meta.loc[m.muestra].reset_index()
    for k,z in zip(['perfil','sitio','cm','estadio'],[meta.profile_id,meta.locality,meta.depth_cm,meta.restoration4.map(ET)]):
        assert m[k].equals(z)
    for _,g in m.groupby('perfil'):
        assert list(g.cm)==DEPTH and g.sitio.nunique()==g.estadio.nunique()==1
    for (s,h),g in m.groupby(CELL):
        assert list(g.estadio.value_counts().reindex(list('DEIAC')))==[1,1,1 if s=='Tuxpan' else 2,1,1]
    return m,meta

def anchor(m,stage):
    x=m[m.estadio==stage]
    assert len(x)==9 and not x.duplicated(CELL).any()
    return pd.Series(x.index,index=pd.MultiIndex.from_frame(x[CELL])).reindex(pd.MultiIndex.from_frame(m[CELL])).to_numpy(int)

def matrix(file,m):
    t=pd.read_csv(file,sep='\t',index_col=0,keep_default_na=False)
    assert t.index.is_unique and all(str(v).strip() for v in t.index)
    assert set(t.columns)==set(m.muestra) and t.shape[1]==51
    x=t.loc[:,m.muestra].T.to_numpy(float)
    assert np.isfinite(x).all() and (x>=0).all() and (x.sum(1)>0).all()
    return t.index.to_numpy(),x

def clr(x,p=1):
    y=np.log(x+p)
    return y-y.mean(1)[:,None]

def distance(z,ref):
    return np.linalg.norm(z-z[ref],axis=1)

def pct(x,d):
    assert np.all(x[d]>0)
    return 100*(1-x/x[d])

def env(m,meta):
    names=['salinidad','Eh','sulfuro','N_amoniacal','pH','temperatura','nitrito','nitrato','fosfato']
    cols=['salinity_ups','redox_shallow_mv','s_2_umol','n_nh4plus_umol_l','ph','temperature_c',
          'n_no2_umol_l','n_no3_umol_l','p_po4_3_umol_l']
    t=meta[cols].copy()
    t.columns=names
    assert np.isfinite(t.values).all()
    for k in ['sulfuro','N_amoniacal','nitrito','nitrato','fosfato']:
        t[k]/=t.loc[t[k]>0,k].median()
    np.testing.assert_allclose(t[names[:5]],m[names[:5]],rtol=1e-12,atol=1e-12)
    def standard(x):
        return ((x-x.mean())/x.std(ddof=1)).to_numpy()
    lin=standard(t.iloc[:,:5])
    for k in ['sulfuro','N_amoniacal','nitrito','nitrato','fosfato']:
        t[k]=np.arcsinh(t[k])
    z=standard(t)
    scenarios={'base':z[:,:5],'lineal':lin,'nueve':z}
    for j,k in enumerate(names[:5]):
        scenarios['sin_'+k]=np.delete(z[:,:5],j,axis=1)
    return scenarios,pd.concat([m[BASE],pd.DataFrame(z,columns=names)],axis=1)

def build(inp,out):
    m,meta=check(inp)
    c=anchor(m,'C');d=anchor(m,'D')
    q=m[BASE].copy()
    es,est=env(m,meta)
    save(est,out/'02_ambiente_z.csv')
    scenarios={};coords={}
    for lab,z in es.items():
        scenarios['Ambiente',lab]=distance(z,c)
    coords['Ambiente']=es['base']
    variants=pd.read_csv(inp/'05_comunidad_variantes.csv')
    for layer,file in [('Kaiju','13_Kaiju_especies_conteos_pares.tsv'),('MAG','29_MAG_counts_95id_90aln.tsv')]:
        ids,x=matrix(inp/file,m)
        assert len(ids)==(22220 if layer=='Kaiju' else 1540)
        assert (x==np.floor(x)).all()
        coords[layer]=clr(x)
        for lab,g in variants[variants.catalogo==layer].groupby('escenario'):
            g=g.set_index('muestra',verify_integrity=True).loc[m.muestra]
            scenarios[layer,lab]=g.distancia.to_numpy()
        np.testing.assert_allclose(scenarios[layer,'base'],distance(coords[layer],c),atol=1e-10)
        np.testing.assert_allclose(scenarios[layer,'base'],m[layer],atol=1e-10)
        scenarios[layer,'Hellinger']=distance(np.sqrt(x/x.sum(1)[:,None]),c)
    qc=[];filters=[];detail=[];decomp=[]
    for layer,nall,ndet,nkeep in [('KO',8416,8402,7802),('Pfam',8034,8014,7190)]:
        ids,r=matrix(inp/(layer.upper()+'_complete_RPK.tsv'),m)
        cid,b=matrix(inp/(layer.upper()+'_complete_counts.tsv'),m)
        assert np.array_equal(ids,cid) and np.array_equal(r>0,b>0)
        occ=(r>0).sum(0);tot=b.sum(0);vari=np.ptp(np.log1p(r),axis=0)>0
        keep=(occ>=26)&(tot>=10)&vari
        assert (len(ids),sum(occ>0),keep.sum())==(nall,ndet,nkeep)
        filters.append(pd.DataFrame(dict(capa=layer,id=ids,prevalencia=occ,fragmentos=tot,variable=vari,retener=keep)))
        x=r[:,keep]
        qc.append(m[BASE].assign(capa=layer,total_RPK=r.sum(1),total_fragmentos=b.sum(1),
            RPK_panel=x.sum(1),detectados=(r>0).sum(1),ceros_panel=(x==0).sum(1),
            pares_filtrados=meta.seq_filtered_read_pairs,fraccion_RPK=x.sum(1)/r.sum(1)))
        core=x[:,(x>0).all(0)]
        z=clr(x);coords[layer]=z
        variants_f={'base':z,'pc05':clr(x,.5),'pc2':clr(x,2),'detectado':clr(r[:,occ>0]),
                    'total_mediano':clr(x*(np.median(x.sum(1))/x.sum(1))[:,None]),
                    'presente_en_51':clr(core),'Hellinger':np.sqrt(x/x.sum(1)[:,None])}
        for lab,y in variants_f.items():
            scenarios[layer,lab]=distance(y,c)
        for j in m.index[m.estadio=='A']:
            dj=d[j];cj=c[j]
            diff0=z[dj]-z[cj];diff1=z[j]-z[cj]
            pieces=diff0**2-diff1**2
            zeros=(x[[j,dj,cj]]==0).any(0)
            assert np.isclose(pieces.sum(),scenarios[layer,'base'][dj]**2-scenarios[layer,'base'][j]**2)
            key=dict(capa=layer,sitio=m.sitio[j],cm=m.cm[j])
            detail.append(pd.DataFrame(dict(**key,id=ids[keep],RPK_D=x[dj],RPK_A=x[j],RPK_C=x[cj],
               diferencia_CLR_D=diff0,diferencia_CLR_A=diff1,aporte_cuadratico=pieces,algun_cero=zeros)))
            decomp.append(dict(**key,n_total=nkeep,n_sin_ceros_51=core.shape[1],
                n_con_cero_DAC=zeros.sum(),n_mas_cerca=(pieces>0).sum(),
                cambio_d2=pieces.sum(),aporte_ceros=pieces[zeros].sum(),aporte_positivos=pieces[~zeros].sum(),
                fraccion_absoluta_ceros=abs(pieces[zeros]).sum()/abs(pieces).sum()))
    save(pd.concat(qc),out/'03_auditoria_muestras.csv')
    save(pd.concat(filters),out/'04_filtros.csv.gz')
    save(pd.concat(detail),out/'05_aportes_CLR.csv.gz')
    save(pd.DataFrame(decomp),out/'06_descomposicion.csv')
    var=[]
    for (layer,label),x in scenarios.items():
        assert np.isfinite(x).all() and (x>=0).all() and (x[c]==0).all()
        var.append(m[BASE].assign(capa=layer,escenario=label,distancia=x,ganancia_pct=pct(x,d)))
        if label=='base':
            q[layer]=x
            q['g_'+layer]=pct(x,d)
    assert len(q.columns)==15
    save(q,out/'01_distancias.csv')
    save(pd.concat(var),out/'07_variantes.csv')
    a=q[q.estadio=='A'].copy()
    geom=[]
    for j in a.index:
        for layer,y in coords.items():
            base=y[c[j]]-y[d[j]]
            vec=y[j]-y[d[j]]
            move=np.linalg.norm(vec)
            norm=np.linalg.norm(base)
            cos=float((base@vec)/(move*norm))
            assert np.isclose(np.linalg.norm(base-vec),q.loc[j,layer])
            geom.append(dict(sitio=q.sitio[j],cm=q.cm[j],capa=layer,d_DC=norm,d_AC=q.loc[j,layer],
                d_DA=move,ganancia_pct=q.loc[j,'g_'+layer],coseno=cos,
                proyeccion_relativa=float(base@vec)/(norm**2),
                desplazamiento_perpendicular_relativo=np.sqrt(max(0,1-cos**2))*move/norm))
    save(pd.DataFrame(geom),out/'08_geometria_DAC.csv')
    return q,pd.concat(var,ignore_index=True)

def ranks(x):
    a=rankdata(x,axis=0,method='average')
    a-=a.mean(axis=0)
    assert np.min(np.linalg.norm(a,axis=0))>0
    return a/np.linalg.norm(a,axis=0)

def holm(p):
    j=np.argsort(p)
    adj=np.empty_like(p)
    adj[j]=np.minimum(1,np.maximum.accumulate(p[j]*np.arange(len(p),0,-1)))
    return adj

def stats(q,full=True):
    local=[];perm=[];stack=[]
    for s in SITES:
        site=q[q.sitio==s].sort_values(['perfil','cm'])
        n=site.perfil.nunique()
        assert list(site.cm)==DEPTH*n
        blocks=[]
        for h in DEPTH:
            g=site[site.cm==h]
            a=ranks(g[LAYERS].to_numpy())
            blocks.append(a)
            local.append((a[:,:3].T@a[:,3:]).ravel())
        if full:
            block=np.stack(blocks,axis=1)
            stack.append(block.reshape(-1,5))
            order=np.array(list(itertools.permutations(range(n))))
            perm.append(np.einsum('phdi,hdj->pij',block[order,:,:3],block[:,:,3:]).reshape(len(order),6))
    local=np.array(local)
    obs=local.mean(axis=0)
    if not full:
        return obs,local
    a,b,c=perm
    null=(a[:,None,None]+b[None,:,None]+c[None,None,:]).reshape(-1,6)/9
    assert len(null)==3456
    np.testing.assert_allclose(null[0],obs,atol=1e-12)
    np.testing.assert_allclose(null.mean(0),0,atol=1e-12)
    hits=(abs(null)>=abs(obs)-TOL).sum(0)
    p=hits/len(null)
    tab=pd.DataFrame(PAIRS,columns=['capa','funcion'])
    tab['rho_media']=obs
    tab['positivas']=(local>TOL).sum(0)
    tab['orden_identico']=np.isclose(local,1).sum(0)
    tab['extremos']=hits
    tab['permutaciones']=len(null)
    tab['p']=p
    tab['p_Holm']=holm(p)
    return tab,local,np.vstack(stack),null

def residual(x,y):
    z=y-x@np.linalg.lstsq(x,y,rcond=None)[0]
    return np.corrcoef(z.T)[:3,3:].ravel()

def associations(q,variants,inp,out):
    z=q[q.estadio.isin(list('EIA'))].sort_values(['sitio','perfil','cm']).reset_index(drop=True)
    assert len(z)==33 and z.perfil.nunique()==11
    tab,local,rank,null=stats(z)
    np.savez_compressed(out/'13_permutaciones.npz',rho=null,pares=np.array(PAIRS))
    cells=pd.DataFrame(list(itertools.product(SITES,DEPTH)),columns=CELL)
    for i,(l,r) in enumerate(PAIRS):
        cells[l+'_'+r]=local[:,i]
    save(cells,out/'10_correlaciones_locales.csv')
    meta=pd.read_csv(inp/'metadata_restauracion_manglares.csv').set_index('sample_id').loc[z.muestra]
    design=pd.get_dummies(z.sitio+'_'+z.cm.astype(str),dtype=float).to_numpy()
    st=pd.get_dummies(z.estadio+'_'+z.cm.astype(str),dtype=float).to_numpy()
    lib=np.log(meta.seq_filtered_read_pairs.to_numpy())[:,None]
    assert np.linalg.matrix_rank(np.c_[design,st])==15
    tab['r_resid_estadio']=residual(np.c_[design,st],rank)
    tab['r_resid_esfuerzo']=residual(np.c_[design,lib],rank)
    tab['r_resid_ambiente']=residual(np.c_[design,rank[:,0]],rank)
    tab.loc[tab.capa=='Ambiente','r_resid_ambiente']=np.nan
    check=[]
    for c in ['sitio','cm']:
        for v in cells[c].unique():
            t=local[(cells[c]!=v).to_numpy()].mean(0)
            tab['sin_'+str(v)]=t
    for pr in z.perfil.unique():
        v,_=stats(z[z.perfil!=pr],False)
        a=tab[['capa','funcion']].copy()
        a['sin_perfil']=pr;a['rho_media']=v
        check.append(a)
    save(pd.concat(check),out/'11_omitir_perfil.csv')
    tab['min_sin_perfil']=np.min([b.rho_media for b in check],0)
    tab['max_sin_perfil']=np.max([b.rho_media for b in check],0)
    save(tab,out/'09_asociaciones.csv')
    scenarios=[]
    # Change one layer at a time or both annotation systems in parallel.
    for layers in [['Ambiente'],['Kaiju'],['MAG'],['KO','Pfam'],['Kaiju','MAG','KO','Pfam']]:
        labels=set.intersection(*[set(variants[variants.capa==k].escenario) for k in layers])-{'base'}
        if len(layers)==4:
            labels={'Hellinger'}
        for lab in sorted(labels):
            w=z.copy()
            for k in layers:
                v=variants[(variants.capa==k)&(variants.escenario==lab)]
                w[k]=w.muestra.map(v.set_index('muestra').distancia)
            alt=stats(w)[0]
            alt['cambio']='+'.join(layers)
            alt['escenario']=lab
            scenarios.append(alt)
    save(pd.concat(scenarios),out/'12_sensibilidad_asociaciones.csv')
    return tab

def summary(q,v,out):
    z=q[q.estadio.isin(['E','I','A'])].copy()
    for key,cols in [('taxonomia',['Kaiju','MAG']),('funcion',['KO','Pfam'])]:
        plus=z[['g_'+name for name in cols]].gt(0).sum(1)
        z[key]=plus.map({0:'Ambas se alejan',1:'Discrepan',2:'Ambas se acercan'})
    z['ambiente_mas_cerca']=z.g_Ambiente.gt(0)
    z['convergencia_funcional_con_divergencia_taxonomica']=(z.taxonomia=='Ambas se alejan')&(z.funcion=='Ambas se acercan')
    for name in LAYERS:
        t=v[v.capa==name].pivot(index='muestra',columns='escenario',values='ganancia_pct').loc[z.muestra]
        z['min_'+name]=t.min(axis=1).values
        z['max_'+name]=t.max(axis=1).values
        z['signo_estable_'+name]=((t.min(1)>0)|(t.max(1)<0)).values
    save(z.sort_values(CELL+['perfil']),out/'14_contrastes_restaurados.csv')
    save(z[z.estadio=='A'].sort_values(CELL),out/'15_avanzado.csv')
    summary=[]
    for (s,h),g in q.groupby(CELL):
        for k in LAYERS:
            groups=[g.loc[g.estadio==t,k].values for t in 'DEIA']
            means=[group.mean() for group in groups]
            decrease=lambda v: bool(np.all(np.diff(v)<=TOL) and v[0]-v[-1]>TOL)
            increase=lambda v: decrease(v[::-1])
            alt=[[means[0],means[1],x,means[3]] for x in groups[2]]
            summary.append(dict(sitio=s,cm=h,capa=k,**dict(zip('DEIA',means)),
                    I1=groups[2][0],I2=groups[2][1] if len(groups[2])>1 else np.nan,
                    convergencia_ordenada=decrease(means),divergencia_ordenada=increase(means),
                    converge_cada_I=all(map(decrease,alt)),diverge_cada_I=all(map(increase,alt))))
    save(pd.DataFrame(summary),out/'16_orden_estadios.csv')

def main():
    if not __debug__:
        raise RuntimeError('Usar Python sin -O')
    ap=argparse.ArgumentParser()
    ap.add_argument('--insumos',type=Path,default=HERE.parent/'insumos')
    ap.add_argument('--raiz',type=Path,default=HERE.parent/'resultados')
    opt=ap.parse_args()
    stamp=datetime.now(ZoneInfo('America/Mexico_City')).strftime('%Y%m%d_%H%M%S')
    out=opt.raiz/('37_convergencia_integrada_'+stamp)
    out.mkdir(parents=True,exist_ok=False)
    print(out,flush=True)
    q,v=build(opt.insumos,out)
    tab=associations(q,v,opt.insumos,out)
    summary(q,v,out)
    print(tab.round(5).to_string(index=False))
    log=dict(estado='COMPLETADO',python=platform.python_version(),numpy=np.__version__,
             pandas=pd.__version__,scipy=scipy.__version__,perfiles=17,restaurados=11,
             pruebas=6,permutaciones=3456,fecha_cdmx=stamp)
    (out/'control.json').write_text(json.dumps(log,indent=2)+'\n')
if __name__=='__main__':
    main()
