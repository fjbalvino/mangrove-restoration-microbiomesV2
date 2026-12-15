#!/usr/bin/env python3
"""Análisis 35. Entradas de 31/32 verificadas, sin acceso a red ni al servidor."""
import argparse, hashlib, io, itertools, json, platform, sys, zipfile
from pathlib import Path
from datetime import datetime
from zoneinfo import ZoneInfo
import numpy as np
import pandas as pd
import scipy
from scipy.stats import false_discovery_control

BASE = Path(__file__).resolve().parent
H = json.loads((BASE/'huellas.json').read_text())
ET = ['Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved']
SITIOS = ['Carmen','Cozumel','Tuxpan']
TOL = 1e-12
KEY = ['catalogo','sitio','cm','id']
def csv(t,p):
    t.to_csv(p, index=False, float_format='%.15g', compression={'method':'gzip','compresslevel':4,'mtime':0} if str(p).endswith('.gz') else None)

def readfile(src, suffix):
    if src.is_dir():
        paths=[p for p in src.rglob(Path(suffix).name) if p.as_posix().endswith(suffix)]
        assert len(paths)==1, (str(src),suffix)
        return paths[0].read_bytes()
    with zipfile.ZipFile(src) as z:
        nm=[p for p in z.namelist() if p.endswith(suffix)]
        assert len(nm)==1, (str(src),suffix)
        return z.read(nm[0])

def inputs(src,cat):
    records={}
    files={**H['MAG' if cat=='MAG' else 'species'],H['meta']['canonical_filename']:H['meta']['sha256']}
    for fn,sha in files.items():
        b=readfile(src,fn)
        if hashlib.sha256(b).hexdigest()!=sha:
            raise ValueError('El archivo difiere del original verificado en V2. '+fn)
        is_meta=fn.endswith('.csv')
        records[fn]=pd.read_csv(io.BytesIO(b),sep=',' if is_meta else '\t',index_col=None if is_meta else 0)
    meta=records.pop(H['meta']['canonical_filename']).sort_values(['locality','profile_id','depth_cm']).reset_index(drop=True)
    assert meta.shape==(51,81) and meta.sample_id.is_unique and meta.profile_id.nunique()==17
    assert set(meta.locality)==set(SITIOS)
    for _,z in meta.groupby('profile_id'):
        assert list(z.depth_cm)==[5,20,40] and z.locality.nunique()==z.restoration4.nunique()==1
    for (s,d),g in meta.groupby(['locality','depth_cm']):
        assert list(g.restoration4.value_counts().reindex(ET))==[1,1,1 if s=='Tuxpan' else 2,1,1]
    mag=cat=='MAG'
    counts=records['29_MAG_counts_95id_90aln.tsv' if mag else '13_Kaiju_especies_conteos_pares.tsv']
    tx=records['29_MAG_taxonomy.tsv' if mag else '13_taxonomia_especies.tsv']
    assert tx.index.is_unique and counts.index.is_unique and set(tx.index)==set(counts.index)
    assert counts.columns.is_unique and set(counts.columns)==set(meta.sample_id)
    tx=tx.loc[counts.index].copy()
    assert set(tx.domain_name)=={'Bacteria','Archaea'}
    x=counts.loc[:,meta.sample_id].to_numpy(float).T
    assert x.shape==(51,1540 if mag else 22220)
    assert np.isfinite(x).all() and (x>=0).all() and (x==np.floor(x)).all() and (x.sum(1)>0).all()
    prop=x/x.sum(axis=1,keepdims=True)
    variants=[('pc0.5',x,.5),('pc5',x,5)]
    if mag:
        def aux(fn):
            z=records[fn]
            assert z.index.is_unique and set(z.index)==set(tx.index) and set(z.columns)==set(meta.sample_id)|{'cluster_id'}
            out=z.loc[tx.index,meta.sample_id].to_numpy(float).T
            assert np.isfinite(out).all() and (out>=0).all()
            return out
        sup=aux('06_MAG_covered_fraction_95id_90aln.tsv')
        mask=aux('06_MAG_conteos_95id_90aln_breadth50.tsv')
        assert (sup<=1).all() and np.array_equal(mask,np.where(sup>=.5,x,0))
        cov=aux('06_MAG_relative_abundance_pct_95id_90aln.tsv')
        cov=cov/cov.sum(axis=1,keepdims=True)
        variants.extend([('alineacion75',aux('95id_75aln_05_MAG_count.tsv'),1),('cobertura50',mask,1)])
        tx['nombre']=tx.mag_label.str.split(' | ',regex=False).str[-1]
    else:
        assert (x.sum(0)>0).all() and set(tx['rank'])=={'species'} and 0 not in tx.index
        sup=x
        cov=prop
        filt=((x>0).sum(0)>=26)&(x.sum(0)>=10)
        variants.append(('prevalencia26',x*filt,1))
        tx['nombre']=tx.taxon_name
    variants.extend([(('abundancia' if mag else 'proporcion')+f'_{pc:g}',cov,pc) for pc in (1e-7,1e-6,1e-5)])
    return meta,tx,x,prop,sup,variants

def smoothed(x,p):
    return np.log2((x+p)/(x.sum(1,keepdims=True)+p*x.shape[1]))

def sign(x):
    return (x>TOL).astype(int)-(x< -TOL).astype(int)

def monotone(a):
    diff=np.diff(a,axis=0)
    return ((diff>=-TOL).all(0)&(a[-1]-a[0]>TOL)).astype(int)-((diff<=TOL).all(0)&(a[0]-a[-1]>TOL)).astype(int)

def describe(means):
    d,e,i,a=means
    direc=monotone(means)
    gap=np.abs(d)-np.abs(a)
    cross=np.where((sign(d)<0)&(sign(a)>0),1,np.where((sign(d)>0)&(sign(a)<0),-1,0))
    role=np.select([(direc<0)&(d>TOL),(direc>0)&(a>TOL)],['Degradación','Restauración'],'Sin asignar')
    return dict(direccion=np.select([direc>0,direc<0],['Aumenta','Disminuye'],'Sin orden'),
       balance=np.select([gap>TOL,gap< -TOL],['Converge','Diverge'],'Empate'),
       cruce=np.select([cross>0,cross<0],['Ascendente','Descendente'],'Sin cruce'),
       candidato=role,distancia_ganada=gap,cambio_log2=a-d,
       recuperacion_desde_deficit=((direc>0)&(d< -TOL)&(gap>TOL)).astype(int),
       acercamiento_continuo=(monotone(np.abs(means))<0).astype(int),
       alejamiento_continuo=(monotone(np.abs(means))>0).astype(int),
       supera_C_en_A=(a>TOL).astype(int),
       cruce_margen_2x=((cross!=0)&(np.minimum(abs(d),abs(a))>=1)).astype(int))

def exact(y,groups,detected):
    # All possible allocations of stage labels to individual profiles within this cell.
    pairs=np.array(list(itertools.combinations(range(len(groups)),2)))
    null=np.array(sorted(set(itertools.permutations(groups))))
    assert len(null)==(60 if len(groups)==5 else 24)
    i,j=pairs.T
    sign_y=np.sign(y[j]-y[i]).astype(np.int16)
    U=np.sign(null[:,j]-null[:,i])@sign_y
    obs=np.sign(groups[j]-groups[i])@sign_y
    p=(abs(U)>=abs(obs)).mean(0)
    p[~detected]=1.
    return p,false_discovery_control(p,method='bh')

def scenario(x,p):
    keep=x.sum(0)>0
    logs=np.full_like(x,np.nan)
    logs[:,keep]=smoothed(x[:,keep],p)
    return logs,x

def levels(y,ix):
    return np.vstack([y[k].mean(0)-y[ix[-1][0]] for k in ix[:4]])

def agrees(m,v):
    return ((monotone(v)==monotone(m)) & (sign(v[0])==sign(m[0])) & (sign(v[3])==sign(m[3])) &
      (sign(abs(v[0])-abs(v[3]))==sign(abs(m[0])-abs(m[3]))) & np.isfinite(v).all(0))

def analyze(cat,src):
    m,tx,x,prop,sup,variants=inputs(src,cat)
    y=smoothed(x,1)
    vv={name:scenario(z,e) for name,z,e in variants}
    cutoff=100 if cat=='Kaiju' else .5
    n=x.shape[1]
    allrows=[]; summaries=[]; sensitivity=[]; obs=[]
    for site in SITIOS:
        for cm in [5,20,40]:
            block=m[(m.locality==site)&(m.depth_cm==cm)]
            ix=[block.index[block.restoration4==s].to_numpy() for s in ET]
            ii=np.concatenate(ix[:4]);c=ix[4][0]
            mns=levels(y,ix)
            direction=monotone(mns)
            eligible=x[ii].sum(0)>0
            ordered=(direction!=0)&eligible
            raw=np.vstack([prop[k].mean(0) for k in ix])
            rich=(raw[:4]>=.0001).sum(0)
            selected=ordered&(rich>=2)
            groups=np.repeat(np.arange(4),[len(k) for k in ix[:4]])
            p,q=exact(y[ii]-y[c],groups,eligible)
            stageok=np.vstack([(sup[k]>=cutoff).all(0) for k in ix])
            ns=stageok[:4].sum(0)
            evidence=(ns>=2)&stageok[4]
            bothends=stageok[[0,3,4]].all(0)
            I=y[ix[2]]-y[c]
            ialt=np.ones(n,bool)
            for one in I:
                tmp=mns.copy(); tmp[2]=one
                ialt&=monotone(tmp)==direction
            # Reference support, measurement sensitivity, and the I check are independent.
            agree=np.zeros(n,int); sameorder=np.zeros(n,int)
            for name,(alt,xx) in vv.items():
                v=levels(alt,ix)
                available=(xx[ii].sum(0)>0)&np.isfinite(v).all(0)
                ok=agrees(mns,v)&available
                shapeok=(monotone(v)==direction)&available
                agree+=ok; sameorder+=shapeok
                sensitivity.append(pd.DataFrame(dict(catalogo=cat,sitio=site,cm=cm,id=tx.index[selected].astype(str),escenario=name,
                    disponible=available[selected].astype(int),conserva_orden=shapeok[selected].astype(int),
                    conserva_clase=ok[selected].astype(int),log2_D=v[0,selected],log2_E=v[1,selected],log2_I=v[2,selected],log2_A=v[3,selected])))
            stable=agree==len(vv)
            dr=describe(mns)
            robust=selected&evidence&ialt&stable
            priority=robust&(abs(dr['cambio_log2'])>=1)
            result=pd.DataFrame(dict(catalogo=cat,sitio=site,cm=cm,id=tx.index.astype(str),nombre=tx.nombre.to_numpy(),
                dominio=tx.domain_name.to_numpy(),filo=tx.phylum_name.to_numpy(),**dr,
                **{'log2_'+t:mns[j] for j,t in enumerate('DEIA')},I1=I[0],I2=I[1] if len(I)==2 else np.nan,
                razon_D=2**mns[0],razon_A=2**mns[3],p_orden=p,q_BH=q,
                apoyo_C=stageok[4].astype(int),apoyo_valor_C=sup[c],conteo_C=x[c],proporcion_C_pct=100*prop[c],
                n_estadios_apoyo=ns,apoyo_DAC=bothends.astype(int),todos_apoyados=stageok.all(0).astype(int),
                orden_I=ialt.astype(int),estable=stable.astype(int),alternativas=len(vv),coinciden=agree,coinciden_orden=sameorder,
                prioritario=priority.astype(int),robusto_sin_magnitud=robust.astype(int),detectado=eligible.astype(int),
                n_estadios_abundantes=rich,monotono=ordered.astype(int),seleccionado=selected.astype(int),
                **{'pct_'+t:100*raw[j] for j,t in enumerate('DEIA')}))
            result.loc[~eligible,['direccion','balance','cruce']]='Sin detección'
            result.loc[~selected,'candidato']='Sin asignar'
            result.loc[~eligible,['log2_D','log2_E','log2_I','log2_A','I1','I2','razon_D','razon_A','distancia_ganada','cambio_log2']]=np.nan
            result.loc[~eligible,['recuperacion_desde_deficit','acercamiento_continuo','alejamiento_continuo','supera_C_en_A','cruce_margen_2x','estable','orden_I']]=0
            allrows.append(result)
            for j in np.concatenate(ix):
                obs.append(pd.DataFrame(dict(catalogo=cat,sitio=site,cm=cm,id=tx.index[selected].astype(str),perfil=m.profile_id[j],
                  muestra=m.sample_id[j],estadio='DEIAC'[ET.index(m.restoration4[j])],conteo=x[j,selected],total_catalogo=x[j].sum(),
                  porcentaje=100*prop[j,selected],apoyo_valor=sup[j,selected],log2_relativo=y[j,selected]-y[c,selected])))
            summaries.append(dict(catalogo=cat,sitio=site,cm=cm,universo=n,detectados=eligible.sum(),monotonos=ordered.sum(),
                seleccionados=selected.sum(),q_min=q.min(),n_q_menor_005=(q<.05).sum(),n_perfiles_gradiente=len(ii)))
    df=pd.concat(allrows,ignore_index=True)
    assert not df.duplicated(KEY).any()
    a=df[df.seleccionado.eq(1)]
    assert (len(df),df.monotono.sum(),len(a))==((199980,19860,1497) if cat=='Kaiju' else (13860,1976,823))
    if cat=='Kaiju': assert sum(a.coinciden_orden==6)==1488
    else: assert sum(a.n_estadios_apoyo>=2)==327
    assert df.q_BH.min()>.05
    # Concordance against every archived screened row and every primary log-ratio.
    prior=readfile(src,'results/reference_four_groups/'+('species' if cat=='Kaiju' else 'MAG')+'_local_ranking.csv.gz')
    arch=pd.read_csv(io.BytesIO(prior),compression='gzip',dtype={'feature_id':str}).rename(columns={'feature_id':'id','locality':'sitio','depth_cm':'cm'})
    z=a.merge(arch,on=['sitio','cm','id'],validate='one_to_one')
    assert len(z)==len(arch)==len(a)
    for left,right in [('log2_'+t,'mean_'+t) for t in 'DEIA']+[('p_orden','p_exact'),('q_BH','q_BH_local')]:
        np.testing.assert_allclose(z[left],z[right],rtol=0,atol=1e-11)
    return df,pd.DataFrame(summaries),pd.concat(sensitivity),pd.concat(obs),m

def enrich(df):
    # A log-distance and a proportion-point distance need not agree after a cross.
    g=(df.pct_D-df.proporcion_C_pct).abs()-(df.pct_A-df.proporcion_C_pct).abs()
    df['ganancia_pp']=g
    df['balance_pp']=np.select([df.detectado.eq(0),g>TOL,g< -TOL],['Sin detección','Converge','Diverge'],'Empate')
    df['coincide_pp']=(df.balance.eq(df.balance_pp)&df.detectado.eq(1)).astype(int)
    df['apoyo_completo']=(df.prioritario.eq(1)&df.todos_apoyados.eq(1)).astype(int)
    df['exceso_log2_C']=np.select([df.candidato.eq('Degradación'),df.candidato.eq('Restauración')],[df.log2_D,df.log2_A],np.nan)
    df['exceso_2x_C']=df.exceso_log2_C.ge(1).astype(int)
    # Distance of each observation to C, averaged within each stage as an extra check.
    d_abs=np.stack([abs(df.log2_D),abs(df.log2_E),(abs(df.I1)+abs(df.I2.fillna(df.I1)))/2,abs(df.log2_A)])
    df['acercamiento_abs_perfil']=(monotone(d_abs)==-1).astype(int)
    df['senal_vertical']=np.where(df.seleccionado.eq(1),df.direccion+' / '+df.balance+' / '+df.cruce,
                            np.where(df.detectado.eq(0),'Sin detección',np.where(df.monotono.eq(0),'Sin orden','Baja abundancia')))
    # Additional technical stress test. At least 100 pairs or 50% breadth throughout.
    df['verificar_primero']=(df.apoyo_completo.eq(1)&df.exceso_2x_C.eq(1)&df.coincide_pp.eq(1)).astype(int)
    return df

def summary(df):
    return dict(n=len(df),identificadores=df.id.nunique(),aumentan=df.direccion.eq('Aumenta').sum(),
        disminuyen=df.direccion.eq('Disminuye').sum(),degradacion=df.candidato.eq('Degradación').sum(),
        avanzado=df.candidato.eq('Restauración').sum(),sin_asignar=df.candidato.eq('Sin asignar').sum(),
        convergen=df.balance.eq('Converge').sum(),divergen=df.balance.eq('Diverge').sum(),
        empatan=df.balance.eq('Empate').sum(),ascendentes=df.cruce.eq('Ascendente').sum(),
        descendentes=df.cruce.eq('Descendente').sum(),cruzan_y_convergen=(df.cruce.ne('Sin cruce')&df.balance.eq('Converge')).sum(),
        cruzan_y_divergen=(df.cruce.ne('Sin cruce')&df.balance.eq('Diverge')).sum(),
        amplitud_cruce_2x=df.cruce_margen_2x.sum(),acercamiento_continuo=df.acercamiento_continuo.sum(),
        acercamiento_abs_perfil=df.acercamiento_abs_perfil.sum(),alejamiento_continuo=df.alejamiento_continuo.sum(),
        coincide_pp=df.coincide_pp.sum(),aumento_desde_deficit_convergente=df.recuperacion_desde_deficit.sum(),
        referencia_apoyada=df.apoyo_C.sum(),estables=df.estable.sum(),orden_I=df.orden_I.sum(),
        referencia_2x=df.exceso_2x_C.sum(),verificar_primero=df.verificar_primero.sum())

def vertical(df,a):
    key=['catalogo','sitio','id','nombre']
    all_depths=df.merge(a[key].drop_duplicates(),on=key,validate='many_to_one')
    fields=['senal_vertical','log2_D','log2_A','distancia_ganada','q_BH','apoyo_C','seleccionado','apoyo_completo']
    out=all_depths.pivot(index=key,columns='cm',values=fields)
    out.columns=[f'{v}_{int(d)}cm' for v,d in out.columns]
    out=out.reset_index()
    assert len(all_depths)==len(out)*3
    for lab,sub in [('tamiz',a),('completo',a[a.apoyo_completo.eq(1)])]:
        u=sub.groupby(key).agg(n=('cm','size'),cambia_balance=('balance','nunique'),cambia_direccion=('direccion','nunique'),cambia_cruce=('cruce','nunique'))
        u.iloc[:,1:]=(u.iloc[:,1:]>1).astype(int)
        u.columns=[lab+'_'+s for s in u.columns]
        out=out.merge(u.reset_index(),on=key,how='left',validate='one_to_one')
        out[u.columns]=out[u.columns].fillna(0).astype(int)
    return out

def main():
    if not __debug__: raise RuntimeError('Se requiere Python sin -O')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--kaiju',type=Path,required=True,help='ZIP 32 o su directorio raíz ya extraído')
    ap.add_argument('--mags',type=Path,required=True,help='ZIP 31 o su directorio raíz ya extraído')
    ap.add_argument('--raiz',type=Path,default=Path('resultados'))
    opt=ap.parse_args()
    stamp=datetime.now(ZoneInfo('America/Mexico_City')).strftime('%Y%m%d_%H%M%S')
    out=opt.raiz/('35_respuestas_locales_'+stamp)
    out.mkdir(parents=True,exist_ok=False)
    print(out,flush=True)
    ka=analyze('Kaiju',opt.kaiju); ma=analyze('MAG',opt.mags)
    pd.testing.assert_frame_equal(ka[4],ma[4])
    df=enrich(pd.concat((ka[0],ma[0]),ignore_index=True))
    info=pd.concat((ka[1],ma[1]),ignore_index=True)
    a=df[df.seleccionado.eq(1)].copy()
    ss=pd.concat((ka[2],ma[2]),ignore_index=True)
    oo=pd.concat((ka[3],ma[3]),ignore_index=True)
    assert len(ss)==a.alternativas.sum() and not ss.duplicated(KEY+['escenario']).any()
    assert len(oo)==sum(6 if s!='Tuxpan' else 5 for s in a.sitio) and not oo.duplicated(KEY+['muestra']).any()
    assert a.balance.ne('Empate').all()
    assert (a.acercamiento_continuo<=a.balance.eq('Converge')).all()
    assert (a.cruce.eq('Sin cruce')==(a.log2_D*a.log2_A>0)).all()
    assert (a.candidato.eq('Degradación')==(a.direccion.eq('Disminuye') & a.log2_D.gt(0))).all()
    assert (a.candidato.eq('Restauración')==(a.direccion.eq('Aumenta') & a.log2_A.gt(0))).all()
    vv=vertical(df,a)
    totals=[]; local=[]; thresholds=[]
    for cat,g in a.groupby('catalogo'):
        for lab,test in [('Tamiz',g.seleccionado==1),('Referencia apoyada',g.apoyo_C==1),('Prioridad',g.prioritario==1),('Apoyo completo',g.apoyo_completo==1)]:
            t=g[test]
            totals.append(dict(catalogo=cat,conjunto=lab,**summary(t)))
            for s in SITIOS:
                for dep in [5,20,40]:
                    z=t[(t.sitio==s)&(t.cm==dep)]
                    local.append(dict(catalogo=cat,conjunto=lab,sitio=s,cm=dep,**summary(z)))
        for fold in [1,1.5,2,4]:
            use=g[(g.robusto_sin_magnitud==1)&(g.cambio_log2.abs()>=np.log2(fold))]
            for support in ['referencia_y_dos','todos']:
                z=use if support=='referencia_y_dos' else use[use.todos_apoyados==1]
                thresholds.append(dict(catalogo=cat,factor_minimo=fold,apoyo=support,**summary(z)))
    totals=pd.DataFrame(totals);local=pd.DataFrame(local)
    for row in totals.itertuples():
        assert row.n==row.convergen+row.divergen+row.empatan==row.degradacion+row.avanzado+row.sin_asignar
        assert row.ascendentes+row.descendentes==row.cruzan_y_convergen+row.cruzan_y_divergen
    csv(info,out/'01_universo.csv')
    csv(totals,out/'02_resumen.csv')
    csv(local,out/'03_localidad_profundidad.csv')
    csv(a,out/'04_patrones.csv')
    csv(a[a.prioritario==1],out/'05_prioridad.csv')
    csv(a[a.apoyo_completo==1],out/'06_apoyo_completo.csv')
    csv(vv,out/'07_comparacion_vertical.csv')
    csv(pd.DataFrame(thresholds),out/'08_sensibilidad_umbral.csv')
    csv(ss,out/'09_transformaciones.csv.gz')
    csv(oo,out/'10_perfiles.csv.gz')
    csv(df,out/'11_universo_completo.csv.gz')
    csv(ka[4][['sample_id','profile_id','locality','restoration4','depth_cm','year_res']],out/'12_diseno.csv')
    csv(a[a.verificar_primero==1],out/'13_verificacion_preferente.csv')
    from familia35 import familia
    familia(out,opt.kaiju,opt.mags,sys.modules[__name__])
    checks={'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,
        'n_pruebas':len(df),'n_seleccionados':len(a),'n_sensibilidad':len(ss),'n_observaciones':len(oo),
        'controles':['huellas SHA-256','uniones por ID','17 perfiles y 51 muestras','coincidencia con las 2320 filas archivadas en 31 y 32 para los cuatro logaritmos, p y q dentro de 1e-11','particiones de las clases y controles de signo'],
        'fecha_cdmx':stamp,'aleatoriedad':False,'estado':'COMPLETADO'}
    (out/'control.json').write_text(json.dumps(checks,indent=2,ensure_ascii=False)+'\n')
    print(totals.to_string(index=False))
if __name__=='__main__':
    main()
