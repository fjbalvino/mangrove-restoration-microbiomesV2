#!/usr/bin/env python3
"""Paneles funcionales de V2 en el gradiente local de 37. Python 3.12."""
from pathlib import Path
from datetime import datetime
from zoneinfo import ZoneInfo
import argparse,hashlib,platform,json,itertools,re
import pandas as pd
import numpy as np
import scipy
from scipy.stats import rankdata

HERE=Path(__file__).resolve().parent
CELL=['sitio','cm']
KEY=['muestra','perfil','sitio','cm','estadio']
P=['ciclo','panel']
SITES=['Carmen','Cozumel','Tuxpan']
TOL=1e-12
VAR=['primary','fractional','reference56','both_mates','supported_fractional']
def save(t,name):
    t.to_csv(name,index=False,float_format='%.15g')
def verify(inp):
    for f in [HERE/'huellas.sha256',inp/'checksums.sha256']:
        n=0
        for line in f.read_text().splitlines():
            code,stem=line.split(maxsplit=1)
            path=inp/Path(stem).name
            if f.parent==inp and not stem.startswith(('cycles/', 'functional/')):continue
            if f.parent==inp and not path.exists():continue
            with path.open('rb') as src:
                assert hashlib.file_digest(src,'sha256').hexdigest()==code,path
            n+=1
        if f.parent==inp:assert n==12,n
    m=pd.read_csv(inp/'01_distancias.csv').sort_values(['sitio','perfil','cm']).reset_index(drop=True)
    meta=pd.read_csv(inp/'metadata_restauracion_manglares.csv').set_index('sample_id',verify_integrity=True)
    assert len(m)==51 and set(meta.index)==set(m.muestra) and m.muestra.is_unique
    st=dict(zip(['Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved'],'DEIAC'))
    meta=meta.loc[m.muestra].reset_index()
    assert m.perfil.nunique()==17
    for k,u in zip(KEY[1:],[meta.profile_id,meta.locality,meta.depth_cm,meta.restoration4.map(st)]):
        assert m[k].equals(u),k
    for pr,b in m.groupby('perfil'):
        assert list(b.cm)==[5,20,40] and b.sitio.nunique()==b.estadio.nunique()==1
    for (s,h),b in m.groupby(CELL):
        assert list(b.estadio.value_counts().reindex(list('DEIAC')))==[1,1,1 if s=='Tuxpan' else 2,1,1]
    return m

def norm(inp,m,out):
    # Port of V2 normalize_panel.R. Retain historical scope and annotation policy.
    proc=pd.read_csv(inp/'curated_processes.tsv',sep='\t').set_index('id')
    rules=pd.read_csv(inp/'operational_rules.tsv',sep='\t')
    maps=dict(map01200='C',map00710='C',map00720='C',map00680='CH4_C1',map00910='N',map00920='S',map00440='P')
    catalog=set()
    for line in (inp/'kegg_KO_pathway_links.tsv').read_text().splitlines():
        ko,link=line.strip().split('\t')
        key=link.removeprefix('path:')
        if key in maps:catalog.add((maps[key],ko.removeprefix('ko:')))
    for row in rules.itertuples():
        cy=proc.at[row.process_id,'cycle']
        if cy in set(maps.values()):
            catalog.update((cy,k) for k in re.findall('K[0-9]{5}',row.expression))
    all_ko=sorted(set(k for cy,k in catalog))
    def mat(file):
        t=pd.read_csv(inp/file,sep='\t',index_col=0,keep_default_na=False)
        assert t.index.is_unique and set(t.columns)==set(m.muestra) and len(t.columns)==51
        t=t.loc[:,m.muestra].astype(float)
        assert np.isfinite(t.to_numpy()).all() and t.min().min()>=0
        return t
    r=mat('KO_complete_RPK.tsv')
    counts=mat('KO_complete_counts.tsv')
    assert counts.index.equals(r.index) and (counts.gt(0)==r.gt(0)).all().all()
    ref=(inp/'uscg_76_kegg_min_2313.lst').read_text().split()
    assert len(set(ref))==len(ref)==76
    avail=sorted(set(all_ko)&set(r.index))
    keys=sorted(set(avail)|set(ref))
    sizes={k:set() for k in keys}
    for e in json.loads((inp/'annotation_patterns.json').read_text())['KO']:
        if e['status']=='complete_consensus' and len(e['labels'])>1:
            for k in e['labels']:
                if k in sizes:sizes[k].add(len(e['labels']))
    def bounds(fr,full,names):
        a=fr.loc[names].values;b=full.loc[names].values
        assert np.all(b>=a-1e-6)
        diff=np.maximum(0,b-a)
        lo=a.copy();hi=a.copy()
        for i,k in enumerate(names):
            if not sizes[k]:continue
            lo[i]=np.maximum(0,b[i]-diff[i]/(1-1/min(sizes[k])))
            hi[i]=np.maximum(0,b[i]-diff[i]/(1-1/max(sizes[k])))
        return [pd.DataFrame(x,index=names,columns=fr.columns) for x in (lo,hi)]
    low,high=bounds(r,mat('KO_complete_full_terms_RPK.tsv'),keys)
    exact=(abs(low-high)<=1e-7+1e-8*abs(high)).all(axis=1)
    strict=[k for k in ref if exact.loc[k] and low.loc[k].min()>0]
    assert len(strict)==56,len(strict)
    obs=[k for k in avail if exact.loc[k]]
    num=r.loc[avail].copy();num.loc[obs]=low.loc[obs]
    eligible=num.index[num.gt(1e-7).all(axis=1)]
    assert len(eligible)==437,len(eligible)
    den=r.loc[ref].median()
    rb=mat('KO_complete_both_RPK.tsv')
    l2,h2=bounds(rb,mat('KO_complete_full_terms_both_RPK.tsv'),avail)
    nb=rb.loc[avail].copy();nb.loc[obs]=l2.loc[obs]
    rs=mat('KO_supported_RPK.tsv')
    d56=low.loc[strict].median();db=rb.loc[ref].median();ds=rs.loc[ref].median()
    assert min(x.min() for x in (den,d56,db,ds))>0
    variants=dict(zip(VAR,[num/den,r.loc[avail]/den,num/d56,nb/db,rs.loc[avail]/ds]))
    reg=[]
    for k in all_ko:
        reg.append(dict(KO=k,ciclos=';'.join(sorted(cy for cy,q in catalog if q==k)),
            presente=k in avail,modo=('sin_fila' if k not in avail else 'single_KO' if k in obs else 'fractional_provisional'),
            n_positivas=int((num.loc[k]>1e-7).sum()) if k in avail else np.nan,elegible=k in eligible))
    reg=pd.DataFrame(reg).set_index('KO')
    save(reg.reset_index(),out/'01_cobertura_KO.csv')
    save(pd.DataFrame(dict(muestra=m.muestra,mediana76=den.to_numpy(),mediana56=d56.to_numpy(),
        mediana_ambos=db.to_numpy(),mediana_amplia=ds.to_numpy())),out/'01b_denominadores.csv')
    save(pd.DataFrame(dict(KO=ref,estricto=[k in strict for k in ref])),out/'01c_referencia.csv')
    panel=pd.read_csv(inp/'paneles_V2.tsv',sep='\t')
    assert len(panel)==panel.panel.nunique()==20
    valid={}
    info=[]
    for row in panel.itertuples():
        ids=row.KO.split(';')
        assert set(ids)<=set(all_ko)
        cols=dict(ciclo=row.ciclo,panel=row.panel,KO=row.KO,n_ko=len(ids),elegible=set(ids)<=set(eligible),
            sin_fila=';'.join(k for k in ids if k not in avail),
            n_positivas=';'.join(str(int(reg.at[k,'n_positivas'])) if k in avail else 'NA' for k in ids),
            provisional=';'.join(k for k in ids if k in avail and k not in obs))
        for label,x in variants.items():
            cols[label]=cols['elegible'] and bool((x.loc[ids]>1e-7).all().all())
        if cols['primary']:valid[row.ciclo,row.panel]=ids
        info.append(cols)
    save(pd.DataFrame(info),out/'02_elegibilidad_paneles.csv')
    print(pd.DataFrame(info).to_string(index=False),flush=True)
    # Counts are diagnostic only. Retain the main allocation policy.
    cl,ch=bounds(counts,mat('KO_complete_full_terms_counts.tsv'),avail)
    c=counts.loc[avail].copy()
    c.loc[obs]=cl.loc[obs]
    det=[]
    for k in sorted(set(itertools.chain.from_iterable(valid.values()))):
        det.append(pd.DataFrame(dict(muestra=m.muestra,KO=k,fragmentos=c.loc[k].values,
             minimo_univoco=cl.loc[k].values,maximo_univoco=ch.loc[k].values,
             fraccionarios=counts.loc[k].values,modo=reg.at[k,'modo'])))
    save(pd.concat(det),out/'01d_respaldo_KO.csv')
    return valid,variants,low,high,den

def anchor(m,s):
    z=m[m.estadio==s]
    assert len(z)==9 and not z.duplicated(CELL).any()
    return pd.Series(z.index,index=pd.MultiIndex.from_frame(z[CELL])).reindex(pd.MultiIndex.from_frame(m[CELL])).to_numpy(int)

def gaps(inp,m,out,valid,variants):
    d=anchor(m,'D');c=anchor(m,'C')
    parts=[];pieces=[]
    for (cy,panel),ids in valid.items():
        for vn,x in variants.items():
            mat=x.loc[ids].values.T
            if mat.min()<=1e-7:continue
            a=np.log2(mat);ratio=a-a[c]
            mean=ratio.mean(1);level=abs(mean);comp=ratio.std(axis=1)
            total=np.sqrt((ratio**2).mean(1))
            np.testing.assert_allclose(total**2,level**2+comp**2,atol=1e-12)
            parts.append(m[KEY].assign(ciclo=cy,panel=panel,variante=vn,n_ko=len(ids),log2_RC=mean,
                dist_nivel=level,dist_composicion=comp if len(ids)>1 else np.nan,dist_total=total,
                max_abs=abs(ratio).max(1),ganancia_nivel=level[d]-level,ganancia_total=total[d]-total,
                g_Kaiju=m.g_Kaiju,g_MAG=m.g_MAG,ganancia_composicion=comp[d]-comp if len(ids)>1 else np.nan,
                razon_RC=2**mean,media_geometrica=2**a.mean(axis=1),max_abs_D=abs(ratio[d]).max(1)))
            for j,k in enumerate(ids):
                pieces.append(m[KEY].assign(ciclo=cy,panel=panel,variante=vn,KO=k,
                   valor=mat[:,j],log2_RC=ratio[:,j],ganancia=abs(ratio[d,j])-abs(ratio[:,j])))
    g=pd.concat(parts,ignore_index=True);b=pd.concat(pieces,ignore_index=True)
    save(g,out/'03_perfiles.csv');save(b,out/'04_componentes.csv')
    assert len(g)==51*len(valid)*5
    return g,b

def taxon(inp,m,out):
    v=pd.read_csv(inp/'07_variantes.csv')
    u=pd.read_csv(inp/'24_contrastes_adicionales.csv')
    t=m.loc[m.estadio.isin(list('EIA')),KEY+['g_Kaiju','g_MAG','g_Ambiente','g_KO','g_Pfam']].copy()
    for k in ('Kaiju','MAG'):
        z=v[v.capa==k].pivot(index='muestra',columns='escenario',values='ganancia_pct').loc[t.muestra]
        z=z.join(u.pivot(index='muestra',columns='escenario',values='g_'+k))
        assert not z.isna().any().any()
        np.testing.assert_allclose(z.base,t['g_'+k])
        t['min_'+k]=z.min(1).values;t['max_'+k]=z.max(1).values
    t['ambos_lejos']=(t.g_Kaiju<0)&(t.g_MAG<0)
    t['ambos_lejos_estable']=(t.max_Kaiju<0)&(t.max_MAG<0)
    t['ambos_cerca_estable']=(t.min_Kaiju>0)&(t.min_MAG>0)
    save(t,out/'05_taxonomia.csv')
    return t

def compare(g,b,t,out):
    # One row per restored horizon and process, retain extrema across quantifications.
    w=g[g.estadio.isin(list('EIA'))]
    x=w[w.variante=='primary'].merge(t.drop(columns=['g_Kaiju','g_MAG']),on=KEY,validate='many_to_one')
    x=x.drop(columns='variante')
    cols=['ganancia_nivel','ganancia_composicion','ganancia_total','log2_RC','max_abs','max_abs_D']
    r=w.groupby(['muestra','panel'])[cols].agg(['min','max'])
    r.columns=[k+'_'+s for k,s in r.columns]
    x=x.join(r,on=['muestra','panel'],validate='one_to_one')
    d=g[(g.estadio=='D')&(g.variante=='primary')].set_index(CELL+P)
    x=x.join(d[['muestra','razon_RC','log2_RC','dist_nivel','dist_total','dist_composicion']].add_suffix('_D'),on=CELL+P,validate='many_to_one')
    for k in ('nivel','composicion','total'):
        s='ganancia_'+k
        x['direccion_'+k]=np.select([x[s+'_min']>TOL,x[s+'_max']<-TOL,x[s].isna()],
                            ['cerca','lejos','no_aplica'],'variable')
    x['ambas_dimensiones']=(x.direccion_nivel=='cerca')&(x.direccion_composicion=='cerca')
    x['cruce_C']=x.log2_RC*x.log2_RC_D<0
    x['max_razon_abs']=np.exp2(x.max_abs_max)
    x['min_razon_nivel']=np.exp2(x.log2_RC_min);x['max_razon_nivel']=np.exp2(x.log2_RC_max)
    x['componente_cercano_125']=x.max_abs_max<=np.log2(1.25)
    x['taxones_lejos_componentes_cerca']=x.ambos_lejos_estable&x.componente_cercano_125
    x['D_tambien_cercano_125']=x.max_abs_D_max<=np.log2(1.25)
    x['D_fuera_125']=x.max_abs_D_min>np.log2(1.25)
    x['residual_factor_15']=np.select([x.log2_RC_min>=np.log2(1.5),x.log2_RC_max<=-np.log2(1.5)],['exceso','deficit'],'sin_clasificar')
    x=x.sort_values(CELL+['perfil','panel'])
    a=x[x.estadio=='A'].copy()
    assert len(x)==561 and len(a)==153
    save(x,out/'06_restaurados.csv');save(a,out/'07_avanzado.csv')
    save(x[x.taxones_lejos_componentes_cerca],out/'08_candidatos.csv')
    sensitivity=[]
    for est,y in [('A',a),('EIA',x)]:
        for f in [1.10,1.25,1.5,2.0]:
            thr=np.log2(f)
            close=y.max_abs_max<=thr
            sensitivity.append(dict(estadios=est,factor=f,n=len(y),cerca_todos_ko=close.sum(),
              cerca_con_taxonomia_lejos=(close&y.ambos_lejos_estable).sum(),
              D_fuera=(close&y.ambos_lejos_estable&(y.max_abs_D_min>thr)).sum(),
              D_dentro=(close&y.ambos_lejos_estable&(y.max_abs_D_max<=thr)).sum(),
              menor_brecha=(y.ganancia_nivel_min>thr).sum(),mayor_brecha=(y.ganancia_nivel_max<-thr).sum(),
              deficit=(y.log2_RC_max<=-thr).sum(),exceso=(y.log2_RC_min>=thr).sum()))
    save(pd.DataFrame(sensitivity),out/'09_margenes.csv')
    for by,label in [(P,'10_por_panel'),(CELL,'11_por_estrato')]:
        rows=[]
        for key,y in a.groupby(by,sort=False):
            rows.append(dict(**dict(zip(by,key)),n=len(y),acerca_base=sum(y.ganancia_nivel>TOL),
                acerca=sum(y.direccion_nivel=='cerca'),aleja=sum(y.direccion_nivel=='lejos'),
                variable=sum(y.direccion_nivel=='variable'),mediana_ganancia=y.ganancia_nivel.median(),
                nivel_y_composicion=sum(y.ambas_dimensiones),multicomponente=sum(y.n_ko>1),
                dentro_125=sum(y.componente_cercano_125),deficit_15=sum(y.residual_factor_15=='deficit'),
                exceso_15=sum(y.residual_factor_15=='exceso'),taxones_lejos_ko_cerca=sum(y.taxones_lejos_componentes_cerca)))
        save(pd.DataFrame(rows),out/(label+'.csv'))
    return x

def holm(p):
    j=np.argsort(p);r=np.empty_like(p)
    r[j]=np.minimum(1,np.maximum.accumulate(p[j]*np.arange(len(p),0,-1)))
    return r

def ranked(x):
    y=rankdata(x,axis=0,method='average')
    y-=y.mean(0)
    scale=np.linalg.norm(y,axis=0)
    assert np.all(scale>0)
    return y/scale

def ordinal(g,which,metric):
    # Nine equal-weight Spearman correlations with closeness (= minus gap).
    # Unique assignments of stage labels to whole profiles, within sites.
    q=g[(g.variante==which)&(g.estadio!='C')&g[metric].notna()].copy()
    names=q[P].drop_duplicates().reset_index(drop=True)
    local=names.copy()
    blocks=[];sampled=[]
    for s in SITES:
        u=q[q.sitio==s]
        traits=u[['perfil','estadio']].drop_duplicates().sort_values('perfil')
        obs=traits.estadio.map(dict(D=0,E=1,I=2,A=3)).values
        options=np.array(sorted(set(itertools.permutations(obs))))
        assert len(options)==(24 if s=='Tuxpan' else 60)
        a=ranked(options.T).T
        b=ranked(obs)
        values=[]
        for h in [5,20,40]:
            d=u[u.cm==h].pivot(index='perfil',columns='panel',values=metric).loc[traits.perfil,names.panel]
            z=ranked(-d.values)
            local[s+'_'+str(h)]=b@z
            values.append(z)
        blocks.append(a@sum(values));sampled.append(b@sum(values))
    obs=sum(sampled)/9
    a,b,c=blocks
    null=(a[:,None,None,:]+b[None,:,None,:]+c[None,None,:,:]).reshape(-1,len(names))/9
    assert len(null)==86400
    np.testing.assert_allclose(null.mean(0),0,atol=1e-12)
    hit=(abs(null)>=abs(obs)-TOL).sum(0)
    assert hit.min()>0
    p=hit/len(null)
    tab=names.assign(variante=which,distancia=metric,rho_media=obs,extremos=hit,asignaciones=len(null),p=p,p_Holm=holm(p))
    for j,s in enumerate(SITES):tab['sin_'+s]=(sum(sampled)-sampled[j])/6
    local['variante']=which;local['distancia']=metric
    return tab,local

def trends(g,out):
    tabs=[];loc=[]
    for metric in ['dist_nivel','dist_composicion','dist_total']:
        for vn in VAR:
            y,r=ordinal(g,vn,metric);tabs.append(y);loc.append(r)
    z=pd.concat(tabs,ignore_index=True)
    save(z,out/'12_gradiente.csv');save(pd.concat(loc),out/'13_rho_locales.csv')
    # Secondary check: does the full ranking of the four stages hold at each stratum?
    rows=[]
    for key,t in g[g.estadio!='C'].groupby(P+CELL+['variante']):
        u=t.groupby('estadio').dist_nivel.mean()
        v=t[t.estadio=='I'].dist_nivel.values
        rows.append(dict(**dict(zip(P+CELL+['variante'],key)),**u.to_dict(),
               orden_media=u.D>u.E>u.I>u.A,orden_cada_I=all(u.D>u.E>j>u.A for j in v),
               orden_inverso_cada_I=all(u.D<u.E<j<u.A for j in v)))
    save(pd.DataFrame(rows),out/'14_orden_por_estadio.csv')
    print(z.query("variante=='primary' and distancia=='dist_nivel'").sort_values('p').round(5).to_string(index=False))

def limits(out,m,valid,low,high,den):
    # Partial identification of single-KO signal, without changing the 76-KO denominator.
    # Independent bounds give a conservative outer interval, not a confidence interval.
    pieces=[]
    for (cy,panel),ids in valid.items():
        for s in SITES:
            for h in [5,20,40]:
                u=m[(m.sitio==s)&(m.cm==h)].set_index('estadio').muestra.loc[['D','A','C']].tolist()
                for k in ids:
                    lo=low.loc[k,u].values/den.loc[u].values
                    hi=high.loc[k,u].values/den.loc[u].values
                    assert (hi>=lo-1e-9).all() and (lo>=0).all()
                    for j,stage in enumerate('DA'):
                        left=lo[j]/hi[2] if hi[2]>0 else np.nan
                        right=hi[j]/lo[2] if lo[2]>0 else np.nan
                        inside=bool(left>=.8 and right<=1.25)
                        outside=bool(left>1.25 or right<.8)
                        pieces.append(dict(ciclo=cy,panel=panel,sitio=s,cm=h,estadio=stage,muestra=u[j],
                            referencia=u[2],KO=k,minimo=lo[j],maximo=hi[j],minimo_C=lo[2],maximo_C=hi[2],
                            razon_inferior=left,razon_superior=right,dentro=inside,fuera=outside))
    tab=pd.DataFrame(pieces)
    assert len(tab)==612
    save(tab,out/'21_cotas_univocas_KO.csv')
    a=pd.read_csv(out/'07_avanzado.csv')
    cols=P+CELL
    z=a[cols+['muestra','ambas_dimensiones','taxones_lejos_componentes_cerca','D_fuera_125','D_tambien_cercano_125']].copy()
    for stage in 'DA':
        y=tab[tab.estadio==stage].groupby(cols).agg(dentro=('dentro','all'),fuera=('fuera','any'))
        y['cota_'+stage]=np.select([y.dentro,y.fuera],['dentro','fuera'],'indeterminada')
        z=z.join(y[['cota_'+stage]],on=cols,validate='one_to_one')
    z['candidato_cotas']=z.taxones_lejos_componentes_cerca&z.D_fuera_125&(z.cota_D=='fuera')&(z.cota_A=='dentro')
    assert set(z[z.candidato_cotas].panel)=={'PstSCAB','DsrAB','AprAB'} and z.candidato_cotas.sum()==3
    save(z,out/'22_cotas_univocas_panel.csv')

def controls(inp,m,x,out):
    # Reconcile genomic representation. Fractions concern reads, not functions.
    groups=pd.read_csv(inp/'cobertura_documental_1540.tsv',sep='\t').set_index('MAG_ID',verify_integrity=True).grupo
    assert sorted(groups.value_counts())==[171,382,987]
    meta=pd.read_csv(inp/'metadata_restauracion_manglares.csv').set_index('sample_id')
    both=[]
    for file,cut in [('29_MAG_counts_95id_90aln.tsv',0),('06_MAG_conteos_95id_90aln_breadth50.tsv',.5)]:
        mat=pd.read_csv(inp/file,sep='\t').set_index('mag_id',verify_integrity=True)
        assert set(mat.index)==set(groups.index)
        z=mat.loc[groups.index,m.muestra]
        if not cut:orig=z.copy()
        else:assert ((z==orig)|(z==0)).all().all()
        rr=z.groupby(groups).sum().T
        assert np.array_equal(rr.sum(1),z.sum(0))
        res=m[KEY].copy()
        res['amplitud_minima']=cut
        res['filtradas']=meta.loc[m.muestra,'seq_filtered_reads'].values
        res['reclutadas']=rr.sum(1).values
        res['pct_catalogo']=100*res.reclutadas/res.filtradas
        for k in rr:
            key=k.split('_')[-1]
            res['lecturas_'+key]=rr[k].values
            res['pct_filtradas_'+key]=100*rr[k].values/res.filtradas
            res['pct_reclutadas_'+key]=100*rr[k].values/res.reclutadas
        assert (res.pct_catalogo<100).all()
        np.testing.assert_allclose(res.filter(regex='^pct_reclutadas_').sum(1),100)
        both.append(res)
    save(pd.concat(both),out/'15_representacion_MAG.csv')
    b=pd.read_csv(out/'04_componentes.csv').query("variante=='primary'").copy()
    f=pd.read_csv(out/'01d_respaldo_KO.csv').set_index(['KO','muestra'])
    b=b.join(f,on=['KO','muestra'],validate='many_to_one')
    assert b.fragmentos.notna().all()
    save(b,out/'16_respaldo_componentes.csv')
    summary=b.groupby(P+CELL+['estadio','muestra']).fragmentos.min().reset_index()
    a=x[x.estadio=='A'].copy()
    for s in 'DAC':
        a=a.join(summary[summary.estadio==s].set_index(P+CELL).fragmentos.rename('min_'+s),on=P+CELL,validate='one_to_one')
    a['min_DAC']=a[['min_D','min_A','min_C']].min(axis=1)
    save(a[P+CELL+['muestra','min_D','min_A','min_C','min_DAC','direccion_nivel','razon_RC_D','razon_RC','residual_factor_15','taxones_lejos_componentes_cerca']],out/'17_respaldo_DAC.csv')
    rows=[]
    for cut in [0,10,25,50,100]:
        q=a[a.min_DAC>=cut-1e-6]
        rows.append(dict(minimo=cut,n=len(q),acerca=(q.direccion_nivel=='cerca').sum(),
               aleja=(q.direccion_nivel=='lejos').sum(),variable=(q.direccion_nivel=='variable').sum(),
               cercanos_con_taxonomia_lejos=q.taxones_lejos_componentes_cerca.sum(),
               deficit=(q.residual_factor_15=='deficit').sum(),exceso=(q.residual_factor_15=='exceso').sum()))
    save(pd.DataFrame(rows),out/'18_sensibilidad_fragmentos.csv')
    # Descriptive overlap under randomized pairing of whole restored profiles.
    margin=[];local=[]
    for factor in (1.10,1.25,1.5,2.):
        q=x.assign(dentro=x.max_abs_max<=np.log2(factor))
        row=q.groupby(KEY).agg(n=('dentro','sum'),lejos=('ambos_lejos_estable','first')).reset_index()
        blocks=[];observed=int(row.loc[row.lejos,'n'].sum())
        for s in SITES:
            gg=row[row.sitio==s]
            y=gg.pivot(index='perfil',columns='cm',values='n')
            flag=gg.pivot(index='perfil',columns='cm',values='lejos').loc[y.index,y.columns].values
            perms=np.array(list(itertools.permutations(range(len(y)))))
            res=(y.values[perms]*flag).sum(1)
            blocks.append(res.sum(1))
            for j,h in enumerate(y.columns):
                local.append(dict(factor=factor,sitio=s,cm=h,perfiles=len(y),lejos=flag[:,j].sum(),
                    observados=res[0,j],minimo=res[:,j].min(),maximo=res[:,j].max(),esperados=res[:,j].mean()))
        null=np.array([sum(item) for item in itertools.product(*blocks)])
        assert len(null)==3456 and null[0]==observed
        margin.append(dict(factor=factor,n_distantes=int(row.lejos.sum()),observados=observed,esperados=null.mean(),
                minimo=null.min(),maximo=null.max(),asignaciones=len(null),al_menos=int((null>=observed).sum()),
                fraccion_al_menos=(null>=observed).mean()))
    save(pd.DataFrame(margin),out/'19_coincidencias_reasignadas.csv')
    save(pd.DataFrame(local),out/'20_coincidencias_locales.csv')

def main():
    if not __debug__:raise RuntimeError('Ejecutar sin -O')
    ap=argparse.ArgumentParser()
    ap.add_argument('--insumos',type=Path,default=HERE.parent/'insumos')
    ap.add_argument('--raiz',type=Path,default=HERE.parent/'resultados')
    args=ap.parse_args()
    stamp=datetime.now(ZoneInfo('America/Mexico_City')).strftime('%Y%m%d_%H%M%S')
    out=args.raiz/('38_procesos_locales_'+stamp)
    out.mkdir(parents=True,exist_ok=False)
    print(out,flush=True)
    m=verify(args.insumos)
    valid,variants,low,high,den=norm(args.insumos,m,out)
    g,b=gaps(args.insumos,m,out,valid,variants)
    x=compare(g,b,taxon(args.insumos,m,out),out)
    trends(g,out)
    controls(args.insumos,m,x,out)
    limits(out,m,valid,low,high,den)
    report=dict(estado='COMPLETADO',fecha_cdmx=stamp,python=platform.python_version(),numpy=np.__version__,
        pandas=pd.__version__,scipy=scipy.__version__,muestras=51,perfiles=17,paneles=len(valid),variantes=VAR,
        asignaciones_unicas=86400)
    (out/'control.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
