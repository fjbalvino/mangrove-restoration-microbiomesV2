#!/usr/bin/env python3
"""Acoplamiento entre distancias ambientales y taxonómicas respecto a referencias locales."""
import argparse
from datetime import datetime
from zoneinfo import ZoneInfo
from pathlib import Path
from itertools import permutations
import hashlib
import platform
import json
import shutil
import numpy as np
import pandas as pd
import scipy
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parent
CAMPOS = {'salinity_ups':'salinidad', 'redox_shallow_mv':'Eh','s_2_umol':'sulfuro',
          'n_nh4plus_umol_l':'N_amoniacal', 'ph':'pH'}
ENV = list(CAMPOS.values())
SOL = ['sulfuro','N_amoniacal']
RESP = ['Kaiju','MAG','convergencia','sobrepaso','cruce_descendente']
ETAPAS = dict(zip(['Degraded','Early restoration','Intermediate restoration',
                  'Advanced restoration','Conserved'],'DEIAC'))
SITES = ['Carmen','Cozumel','Tuxpan']
DEP = [5,20,40]
CELL = ['sitio','cm']
KEY = ['catalogo','sitio','cm','id']
TOL=1e-12

def save(df,p):
    kwargs={'method':'gzip','mtime':0,'compresslevel':4} if p.suffix=='.gz' else None
    df.to_csv(p,index=False,float_format='%.15g',compression=kwargs)

def validated(inp):
    for row in (ROOT/'huellas.sha256').read_text().splitlines():
        sha,name=row.split()
        with (inp/name).open('rb') as stream:
            if hashlib.file_digest(stream,'sha256').hexdigest()!=sha:
                raise ValueError('Archivo cambiado: '+name)
    raw=pd.read_csv(inp/'metadata_restauracion_manglares.csv')
    assert raw.shape==(51,81) and raw.sample_id.is_unique and raw.profile_id.nunique()==17
    m=raw[['sample_id','profile_id','locality','depth_cm','restoration4']+list(CAMPOS)].copy()
    m.columns=['muestra','perfil','sitio','cm','estadio']+ENV
    m.estadio=m.estadio.map(ETAPAS)
    m=m.sort_values(['sitio','perfil','cm']).reset_index(drop=True)
    assert not m.isna().any().any() and np.isfinite(m[ENV].values).all()
    assert list(m.sitio.unique()) == SITES
    assert m.salinidad.ge(0).all()
    for _,g in m.groupby('perfil'):
        assert list(g.cm)==DEP and g.estadio.nunique()==g.sitio.nunique()==1
    for (s,_),g in m.groupby(CELL):
        assert list(g.estadio.value_counts().reindex(list('DEIAC')))==[1,1,1 if s=='Tuxpan' else 2,1,1]
    med={k:m.loc[m[k]>0,k].median() for k in SOL}
    for k in SOL:
        m[k]=m[k]/med[k]
    return m,med

def data(inp,m,cat):
    mag=cat=='MAG'
    def read(name):
        z=pd.read_csv(inp/name,sep='\t',index_col=0)
        assert z.index.is_unique and z.columns.is_unique
        z.index=z.index.astype(str)
        return z
    cnt=read('29_MAG_counts_95id_90aln.tsv' if mag else '13_Kaiju_especies_conteos_pares.tsv')
    assert set(cnt.columns)==set(m.muestra)
    ids=cnt.index
    x=cnt.loc[:,m.muestra].to_numpy(float).T
    assert x.shape==(51,1540 if mag else 22220)
    assert np.isfinite(x).all() and (x>=0).all() and (x==np.floor(x)).all() and (x.sum(1)>0).all()
    prop=x/x.sum(1)[:,None]
    def aux(fn):
        z=read(fn)
        assert set(z.index)==set(ids) and set(z.columns)==set(m.muestra)|{'cluster_id'}
        a=z.loc[ids,m.muestra].to_numpy(float).T
        assert np.isfinite(a).all() and (a>=0).all()
        return a
    variants={'base':(x,1),'pc05':(x,.5),'pc5':(x,5)}
    if mag:
        breadth=aux('06_MAG_covered_fraction_95id_90aln.tsv')
        assert (breadth<=1).all()
        ok=breadth>=.5
        b50=aux('06_MAG_conteos_95id_90aln_breadth50.tsv')
        assert np.array_equal(b50,x*ok)
        variants['breadth50']=(b50,1)
        variants['aln75']=(aux('95id_75aln_05_MAG_count.tsv'),1)
        a=aux('06_MAG_relative_abundance_pct_95id_90aln.tsv')
        v=a/a.sum(1)[:,None]
    else:
        ok=x>=100
        variants['prevalencia']=(x[:,((x>0).sum(0)>=26)&(x.sum(0)>=10)],1)
        v=prop
    for p in [1e-7,1e-6,1e-5]:
        variants[('cobertura_' if mag else 'proporcion_')+str(p)]=(v,p)
    return ids,x,prop,ok,variants

def aitchison(y,ref,p=1.):
    z=np.log(y+p)
    z-=z.mean(1)[:,None]
    return np.linalg.norm(z-z[ref],axis=1)

def anchor(m,stage):
    z=m[m.estadio==stage]
    assert not z.duplicated(CELL).any() and len(z)==9
    return pd.Series(z.index,index=pd.MultiIndex.from_frame(z[CELL])).reindex(
        pd.MultiIndex.from_frame(m[CELL])).to_numpy(dtype=int)

def panel_stats(start,now,margin=1.0):
    # Conditional crossing fractions use distinct at-risk denominators.
    t=np.log2(margin)
    deficit=start < -TOL if t==0 else start<=-t
    excess=start > TOL if t==0 else start>=t
    above=now > TOL if t==0 else now>=t
    below=now < -TOL if t==0 else now<=-t
    net=np.abs(start)-np.abs(now)
    n=len(start)
    def fraction(mask,den):
        return mask.sum()/den if den else np.nan
    return dict(n=n,n_menor_D=deficit.sum(),n_mayor_D=excess.sum(),
        n_convergen=(net>TOL).sum(),n_divergen=(net < -TOL).sum(),n_empate=(abs(net)<=TOL).sum(),
        n_sobrepasan=(deficit&above).sum(),n_descendentes=(excess&below).sum(),
        convergencia=fraction(net>TOL,n),divergencia=fraction(net< -TOL,n),
        sobrepaso=fraction(deficit&above,deficit.sum()),cruce_descendente=fraction(excess&below,excess.sum()))

def prepare(inp,out):
    m,med=validated(inp)
    c=anchor(m,'C');d=anchor(m,'D')
    pats=pd.read_csv(inp/'04_patrones.csv',dtype={'id':str})
    samples=pd.read_csv(inp/'10_perfiles.csv.gz',dtype={'id':str})
    assert len(pats)==2320 and len(samples)==13375 and not pats.duplicated(KEY).any()
    assert list(pats.groupby('catalogo').apoyo_completo.sum())==[189,13]
    match_cols=['muestra','perfil','estadio','sitio','cm']
    assert len(samples.merge(m[match_cols],on=match_cols,validate='many_to_one'))==len(samples)
    panels=[]; alternatives=[]; members=[]
    for cat in ['Kaiju','MAG']:
        ids,x,prop,ok,variants=data(inp,m,cat)
        for label,(xx,p) in variants.items():
            arr=xx if label=='base' else xx[:,xx.sum(0)>0]
            dist=aitchison(arr,c,p)
            if label=='base':
                m[cat]=dist
            alternatives.append(m[['muestra','sitio','cm','estadio','perfil']].assign(
                catalogo=cat,escenario=label,distancia=dist,ganancia=dist[d]-dist))
        y=np.log2((x+1)/(x.sum(1)[:,None]+x.shape[1]))
        y-=y[c].copy()
        prev=samples[samples.catalogo==cat]
        rr=pd.Index(m.muestra).get_indexer(prev.muestra);cc=ids.get_indexer(prev.id)
        assert min(rr)>=0 and min(cc)>=0 and np.array_equal(x[rr,cc],prev.conteo)
        np.testing.assert_allclose(y[rr,cc],prev.log2_relativo,atol=1e-11,rtol=0)
        for (site,depth),g in m.groupby(CELL):
            j=g.index[g.estadio=='D'][0]
            k=g.index[g.estadio!='C']
            abundant=(prop[k]>=.0001).sum(0)>=2
            keep=ok[g.index].all(0)&abundant
            members.append(pd.DataFrame(dict(sitio=site,cm=depth,catalogo=cat,id=ids[keep],
                           log2_D=y[j,keep],n_perfiles_abundantes=(prop[k][:,keep]>=.0001).sum(0))))
            prev_cell=pats[(pats.catalogo==cat)&(pats.sitio==site)&(pats.cm==depth)]
            for lab,use in [('sin_orden_exigido',keep),('abundancia',abundant),
                            ('tamiz35',ids.isin(prev_cell.id)),
                            ('completo35',ids.isin(prev_cell[prev_cell.apoyo_completo==1].id))]:
                for idx in g.index[g.estadio.isin(['E','I','A'])]:
                    for margin in ([1.,1.25,2.] if lab=='sin_orden_exigido' else [1.]):
                        res=panel_stats(y[j,use],y[idx,use],margin)
                        if lab in ['tamiz35','completo35'] and m.estadio[idx]=='A':
                            pr=prev_cell if lab=='tamiz35' else prev_cell[prev_cell.apoyo_completo==1]
                            assert res['n']==len(pr) and res['n_convergen']==pr.balance.eq('Converge').sum()
                            assert res['n_sobrepasan']==pr.cruce.eq('Ascendente').sum()
                            assert res['n_descendentes']==pr.cruce.eq('Descendente').sum()
                        panels.append(dict(catalogo=cat,seleccion=lab,margen=margin,
                            **m.loc[idx,match_cols].to_dict(),**res))
    panels=pd.DataFrame(panels)
    alt=pd.concat(alternatives,ignore_index=True)
    save(m,out/'01_perfiles_ambiente.csv')
    save(panels,out/'02_paneles_por_perfil.csv')
    save(pd.concat(members),out/'03_integrantes_sin_orden.csv.gz')
    save(alt,out/'05_comunidad_variantes.csv')
    for old in ['04_patrones.csv','10_perfiles.csv.gz']:
        shutil.copyfile(inp/old,out/old)
    return m,med,panels,alt,pats,samples

def gains(m,asinh=True):
    # The same D and C are held fixed within each cell.
    c=anchor(m,'C'); d=anchor(m,'D')
    z=m[ENV+RESP[:2]].copy()
    if asinh:
        z[SOL]=np.arcsinh(z[SOL])
    dist=np.abs(z.values-z.values[c])
    out=m[['muestra','perfil','sitio','cm','estadio']].copy()
    out[z.columns]=dist[d]-dist
    return out[out.estadio.isin(list('EIA'))].reset_index(drop=True)

def combine(m,panels,sel='sin_orden_exigido',margin=1.,asinh=True):
    h=panels[(panels.catalogo=='Kaiju')&(panels.seleccion==sel)&(panels.margen==margin)]
    z=gains(m,asinh)
    z=z.merge(h[['muestra']+RESP[2:]],on='muestra',validate='one_to_one')
    assert len(z)==33 and z.perfil.nunique()==11
    return z

def unit_rank(x):
    # Round distances at much finer precision than that of the field campaigns.
    a=rankdata(np.round(x,12),axis=0,method='average',nan_policy='propagate')
    a-=a.mean(0)
    with np.errstate(divide='ignore',invalid='ignore'):
        return a/np.linalg.norm(a,axis=0)

def cell_stats(z):
    parts=[];ranks=[]
    for (s,h),g in z.sort_values(['sitio','cm','perfil']).groupby(CELL):
        u=unit_rank(g[ENV+RESP].to_numpy())
        a=u[:,:5];b=u[:,5:]
        parts.append(((s,h),a.T@b))
        ranks.append(pd.concat([g[['muestra','perfil','sitio','cm','estadio']].reset_index(drop=True),
                                pd.DataFrame(u,columns=ENV+RESP)],axis=1))
    return parts,pd.concat(ranks,ignore_index=True)

def avg(parts):
    x=np.stack([v for k,v in parts])
    n=np.isfinite(x).sum(axis=0)
    with np.errstate(invalid='ignore',divide='ignore'):
        return np.nansum(x,axis=0)/n,n

def holm(p):
    j=np.argsort(p,kind='stable')
    q=np.empty_like(p,dtype=float)
    q[j]=np.minimum(1,np.maximum.accumulate(p[j]*np.arange(len(p),0,-1)))
    return q

def pack(a,**kw):
    return pd.DataFrame([dict(**kw,variable=e,respuesta=r,valor=a[i,j])
        for i,e in enumerate(ENV) for j,r in enumerate(RESP)])

def exact(z):
    parts,ranks=cell_stats(z);obs,n=avg(parts)
    assert (n==9).all()
    contributions=[]
    for s in SITES:
        block=ranks[ranks.sitio==s].sort_values(['perfil','cm'])
        k=block.perfil.nunique()
        assert list(block.cm)==DEP*k
        x=block[ENV].to_numpy().reshape(k,3,5)
        y=block[RESP].to_numpy().reshape(k,3,5)
        perm=np.array(list(permutations(range(k))))
        # All depths of a single biological profile move together.
        contributions.append(np.einsum('pihv,ihw->pvw',x[perm],y))
    a,b,c=contributions
    vals=(a[:,None,None]+b[None,:,None]+c[None,None,:]).reshape(-1,5,5)/9
    assert vals.shape==(3456,5,5)
    np.testing.assert_allclose(vals[0],obs,atol=1.e-12)
    np.testing.assert_allclose(vals.mean(axis=0),0,atol=1.e-12)
    extreme=(abs(vals)>=abs(obs)-TOL).sum(0)
    p=extreme/len(vals)
    tab=pack(obs).rename(columns={'valor':'rho_media'})
    tab['tan_extremos']=extreme.ravel(); tab['permutaciones']=len(vals)
    tab['p_bilateral']=p.ravel();tab['p_holm']=holm(p.ravel())
    tab['celdas_positivas']=(np.stack([v for k,v in parts])>TOL).sum(0).ravel()
    tab['celdas_negativas']=(np.stack([v for k,v in parts])< -TOL).sum(0).ravel()
    return tab,parts,ranks,vals

def stage_check(ranks):
    # Residualize both rank matrices after site x depth ranking.
    # This is a descriptive correlation of residuals, not a conditional test.
    design=pd.get_dummies(ranks.sitio+'-'+ranks.cm.astype(str),dtype=float)
    stage=pd.get_dummies(ranks.estadio+'-'+ranks.cm.astype(str),dtype=float)
    X=pd.concat([design,stage],axis=1).to_numpy()
    Z=ranks[ENV+RESP].to_numpy()
    R=Z-X@np.linalg.lstsq(X,Z,rcond=None)[0]
    assert np.linalg.matrix_rank(X)==15
    return np.corrcoef(R.T)[:5,5:]

def sensitivity(z,m,panels,alt,parts,ranks,tab):
    out=[]
    def add(tag,gg,what='rho_media'):
        value,n=avg(gg)
        d=pack(value,escenario=tag,estadistico=what)
        d['celdas_validas']=n.ravel()
        out.append(d)
        return value.ravel()
    for s in SITES:
        tab['sin_'+s]=add('sin_'+s,[(k,v) for k,v in parts if k[0]!=s])
    for h in DEP:
        tab['sin_'+str(h)+'cm']=add('sin_'+str(h)+'cm',[(k,v) for k,v in parts if k[1]!=h])
    for p in z.perfil.unique():
        add('sin_perfil_'+p,cell_stats(z[z.perfil!=p])[0])
    tab['solutos_lineales']=add('solutos_lineales',cell_stats(combine(m,panels,asinh=False))[0])
    tab['r_residual_estadio_profundidad']=stage_check(ranks).ravel()
    for sel,margin in [('tamiz35',1.),('completo35',1.),('sin_orden_exigido',1.25),('sin_orden_exigido',2.)]:
        lab=sel if margin==1 else 'margen_'+str(margin)
        add(lab,cell_stats(combine(m,panels,sel=sel,margin=margin))[0])
    for (cat,lab),g in alt[alt.escenario.ne('base')].groupby(['catalogo','escenario']):
        z2=z.copy()
        z2[cat]=z2.muestra.map(g.set_index('muestra').ganancia)
        add(cat+'_'+lab,cell_stats(z2)[0])
        out[-1]=out[-1][out[-1].respuesta.eq(cat)].copy()
    return pd.concat(out,ignore_index=True)

def contrasts(m,pats,alt,panels):
    rows=[]
    for (s,h),g in m.groupby(CELL):
        block=g.loc[g.estadio!='I'].set_index('estadio',verify_integrity=True)
        row=dict(sitio=s,cm=h)
        for k in ENV+RESP[:2]:
            d,e,a,c=[block.at[t,k] for t in 'DEAC']
            for stage,value in zip('DEAC',[d,e,a,c]):
                row[f'{k}_{stage}']=value
            row[k+'_delta']=abs(d-c)-abs(a-c)
            row[k+'_lado_D']=d-c
            row[k+'_lado_A']=a-c
            row[k+'_cruce']=('ascendente' if d<c<a else 'descendente' if a<c<d else 'sin cruce')
        row['variables_mas_cerca']=sum(row[k+'_delta']>TOL for k in ENV)
        for cat in ['Kaiju','MAG']:
            u=alt[(alt.catalogo==cat)&(alt.sitio==s)&(alt.cm==h)&(alt.estadio=='A')&alt.escenario.ne('base')]
            row[cat+'_alternativas']=len(u)
            row[cat+'_concuerdan']=(np.sign(u.ganancia)==np.sign(row[cat+'_delta'])).sum()
            sub=pats[(pats.catalogo==cat)&(pats.sitio==s)&(pats.cm==h)]
            for k,b in [('tamiz',sub),('completo',sub[sub.apoyo_completo==1])]:
                label=cat+'_'+k+'_'
                row.update({label+'total':len(b),label+'convergen':sum(b.balance=='Converge'),
                            label+'divergen':sum(b.balance=='Diverge'),label+'asc':sum(b.cruce=='Ascendente'),
                            label+'desc':sum(b.cruce=='Descendente'),
                            label+'asc_divergen':sum((b.cruce=='Ascendente')&(b.balance=='Diverge')),
                            label+'desc_divergen':sum((b.cruce=='Descendente')&(b.balance=='Diverge')),
                            label+'margen2':b.cruce_margen_2x.sum()})
        rows.append(row)
    c=pd.DataFrame(rows)
    assert len(c)==9 and all(c.salinidad_delta>0)
    assert all((np.sign(c.Eh_delta)==np.sign(c.N_amoniacal_delta)))
    return c

def run(inp,out):
    out.mkdir(parents=True,exist_ok=False)
    m,med,panels,alt,pats,samp=prepare(inp,out)
    cont=contrasts(m,pats,alt,panels)
    save(cont,out/'06_contrastes_D_A.csv')
    z=combine(m,panels)
    assert np.all(panels.query("catalogo=='Kaiju' and seleccion=='sin_orden_exigido'").n_empate==0)
    save(z,out/'07_variables_asociacion.csv')
    tab,parts,ranks,vals=exact(z)
    sen=sensitivity(z,m,panels,alt,parts,ranks,tab)
    save(tab,out/'08_pruebas_25.csv')
    save(pd.concat([pack(v,sitio=s,cm=h) for (s,h),v in parts]),out/'09_rho_locales.csv')
    save(sen,out/'11_sensibilidad.csv')
    save(ranks,out/'12_rangos_estandarizados.csv')
    np.savez_compressed(out/'13_distribucion_nula.npz',rho=vals,variables=ENV,respuestas=RESP)
    compact=samp.merge(pats[KEY+['nombre','balance','cruce','candidato','apoyo_completo','distancia_ganada']],on=KEY,
                       validate='many_to_one').merge(m,on=['muestra','perfil','sitio','cm','estadio'],validate='many_to_one')
    assert len(compact)==len(samp)
    save(compact,out/'14_ambiente_y_taxones35.csv.gz')
    selected=pats[pats.apoyo_completo==1].copy()
    keep=KEY+['nombre','candidato','balance','cruce','razon_D','razon_A','cruce_margen_2x','q_BH','balance_pp']
    focus=selected[keep].merge(cont[CELL+[field+'_'+suffix for field in ENV+['Kaiju','MAG']
                     for suffix in ['D','A','C','delta']]],on=CELL,validate='many_to_one')
    for name in SOL:
        for stage in ['D','A']:
            focus[name+'_'+stage+'_sobre_C']=focus[name+'_'+stage]/focus[name+'_C']
    assert len(focus)==202
    save(focus,out/'16_candidatos_y_ambiente.csv')
    grad=pd.concat([m[ENV].corr(method='spearman').reset_index(names='variable').assign(escala='original_51'),
                    pd.DataFrame(ranks[ENV].values.T@ranks[ENV].values/9,columns=ENV,index=ENV).reset_index(names='variable').assign(escala='ganancias_locales')])
    save(grad,out/'15_covariacion_ambiental.csv')
    checks={'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,
            'medianas':med,'horizontes':len(m),'perfiles':m.perfil.nunique(),'perfiles_restaurados':z.perfil.nunique(),
            'muestras_restauradas':len(z),'permutaciones':len(vals),'pruebas':len(tab),'estado':'TERMINADO'}
    (out/'control.json').write_text(json.dumps(checks,indent=2)+'\n')
    print(tab.nsmallest(8,'p_bilateral').round(4).to_string(index=False))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Ejecutar sin -O para conservar las verificaciones')
    parser=argparse.ArgumentParser()
    parser.add_argument('--insumos',type=Path,default=ROOT.parent/'insumos')
    parser.add_argument('--raiz',type=Path,default=ROOT.parent/'resultados')
    args=parser.parse_args()
    stamp=datetime.now(ZoneInfo('America/Mexico_City')).strftime('%Y%m%d_%H%M%S')
    folder=args.raiz/('36_ambiente_respuestas_'+stamp)
    print(folder,flush=True)
    run(args.insumos,folder)
