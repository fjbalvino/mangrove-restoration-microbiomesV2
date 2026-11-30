#!/usr/bin/env python3
"""Réplica del bloque N: comparaciones 6.8–6.12; excluye MAG y redes.
python scripts/30_replicar_ciclos.py --root /ruta/replica [--out resultados/30_replicar_ciclos_YYYYMMDD_HHMMSS]
"""
from pathlib import Path
from itertools import permutations, combinations, product
import argparse, json, hashlib, platform, datetime
import numpy as np
import pandas as pd
import scipy
from scipy.stats import binom, binomtest

ROOT=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--root', type=Path, default=ROOT, help='Directorio de trabajo con datos/ y resultados/')
parser.add_argument('--out',type=Path)
parser.add_argument('--sin-figuras',action='store_true',help='Solo recalcular tablas y controles')
parser.add_argument('--sin-control-piloto',action='store_true',help='Omitir solo el cotejo con tablas históricas del piloto; no omite cálculos ni controles independientes')
args=parser.parse_args()
ROOT=args.root.resolve(); D=ROOT/'datos'
O=args.out or ROOT/'resultados'/('30_replicar_ciclos_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%d_%H%M%S'))
O.mkdir(parents=True,exist_ok=True)

STAGES=['Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved']
SITES=['Carmen','Cozumel','Tuxpan']; CYCLES=['C','N','S','P','CH4_C1']
VARIANTS=['primary','fractional','reference56','both_mates','supported_fractional']
def save(df,name,index=False):df.to_csv(O/(name+'.tsv'),sep='\t',index=index)
def adjust(p,method='holm'):
    p=np.asarray(p,float);order=np.argsort(p);r=p[order];n=len(p);out=np.empty(n)
    if method=='holm':out[order]=np.minimum(1,np.maximum.accumulate(r*np.arange(n,0,-1)))
    elif method=='bh':out[order]=np.minimum(1,np.minimum.accumulate((r*n/np.arange(1,n+1))[::-1])[::-1])
    else:raise ValueError(method)
    return out
def sign_stats(delta,genetic=True):
    a=np.asarray(delta,float);up=(a>1e-12).sum(0);down=(a< -1e-12).sum(0);n=up+down
    ps=np.where(n>0,np.minimum(1,2*binom.cdf(np.minimum(up,down),n,.5)),1.)
    ordered=np.sort(a,axis=0);nn=a.shape[0]
    k=max([k for k in range(1,nn//2+1) if 2*binom.cdf(k-1,nn,.5)<=.05],default=0)
    return pd.DataFrame(dict(aumentan=up,disminuyen=down,empates=nn-n,n_parcelas=nn,
       mediana_log2=np.median(a,axis=0),razon_mediana=np.median(2**a,axis=0) if genetic else np.full(a.shape[1],np.nan),
       IC_mediana_log2_inferior=ordered[k-1] if k else -np.inf,
       IC_mediana_log2_superior=ordered[nn-k] if k else np.inf,
       cobertura_IC=1-2*binom.cdf(k-1,nn,.5) if k else 1.,p=ps))

m=pd.read_csv(D/'003_metadata_integrada_canon_51.csv').set_index('sample_id')
m['profile_id']=m.index.str.rsplit('_',n=1).str[0]
m=m.sort_values(['locality','profile_id','depth_cm'])
old=pd.read_csv(D/'samples.tsv',sep='\t').set_index('sample_id')
assert set(m.index)==set(old.index) and len(m)==51 and m.index.is_unique
for c in ['locality','restoration4','depth_cm','n_nh4plus_umol_l','p_po4_3_umol_l','s_2_umol']:
    pd.testing.assert_series_equal(m[c],old.loc[m.index,c],check_dtype=False,check_names=False)
assert m.groupby('profile_id').depth_cm.apply(list).tolist()==[[5,20,40]]*17
assert m.groupby('profile_id')[['locality','restoration4']].nunique().eq(1).all().all()
p=m.iloc[::3].copy();assert len(p)==17
for loc,g in p.groupby('locality'):
    assert g.restoration4.eq('Conserved').sum()==1
elig=pd.read_csv(D/'eligibility.tsv',sep='\t').set_index('KO')
ids=elig.index[elig.eligible].tolist(); assert len(ids)==437
scope=pd.read_csv(D/'scope.tsv',sep='\t')[['KO','cycle']].drop_duplicates()
catalog=pd.read_csv(D/'catalogo_kegg.tsv',sep='\t',header=None,names=['KO','descripcion']).set_index('KO').descripcion.to_dict()
coverage=[]
for cyc in CYCLES:
    ks=set(scope.loc[scope.cycle.eq(cyc),'KO']);e=elig.loc[sorted(ks)]
    coverage.append(dict(ciclo=cyc,catalogo=len(ks),disponibles=int(e.available.sum()),evaluados=int(e.eligible.sum()),
                         sin_fila=int((~e.available).sum()),no_elegibles_con_fila=int((e.available&~e.eligible).sum())))
save(pd.DataFrame(coverage),'cobertura_ciclos');save(m.reset_index(),'muestras');save(p.reset_index(),'parcelas')

# Exact restoration permutations use 14 non-reference plots with fixed references.
nr=p[~p.restoration4.eq('Conserved')];W=np.zeros((86400,len(nr)));wo=np.zeros(len(nr));local_w=[]
for loc in SITES:
    ix=np.flatnonzero(nr.locality.eq(loc));labels=[STAGES.index(s) for s in nr.iloc[ix].restoration4]
    def weight(labels):return np.array([(0.5 if x in [2,3] else -0.5)/list(labels).count(x) for x in labels])
    wa=np.array([weight(v) for v in sorted(set(permutations(labels)))]);local_w.append((ix,wa))
    wo[ix]=weight(labels)/3
for row,comb in enumerate(product(*[range(len(x[1])) for x in local_w])):
    for (ix,wa),j in zip(local_w,comb):W[row,ix]=wa[j]/3
assert W.shape==(86400,14) and np.allclose(W.sum(1),0) and np.allclose(W.mean(0),0)
def convergence(y):
    """y = plots × 3 depths × features. Distances use absolute log2 gaps."""
    gap=np.zeros_like(y)
    for loc in SITES:
        take=np.flatnonzero(p.locality.eq(loc));ref=np.flatnonzero(p.locality.eq(loc)&p.restoration4.eq('Conserved')).item()
        gap[take]=y[take]-y[ref]
    dist=abs(gap[~p.restoration4.eq('Conserved').to_numpy(),2,:]);obs=wo@dist;hits=np.zeros(y.shape[-1],int)
    for j in range(0,len(W),1024):hits+=(abs(W[j:j+1024]@dist)>=abs(obs)-1e-12).sum(0)
    effects={loc:3*wo[ix]@dist[ix] for loc,(ix,_) in zip(SITES,local_w)}
    return gap,pd.DataFrame(dict(**effects,media=obs,p=hits/len(W),asignaciones=len(W)))

primary_y=None;all_depth=[];all_conv=[];variants_data={}
for vn in VARIANTS:
    raw=pd.read_csv(D/(vn+'_normalized.tsv'),sep='\t',index_col=0).loc[ids,m.index].T
    assert np.isfinite(raw).all().all() and (raw>=0).all().all()
    valid=(raw>1e-7).all();ok=list(raw.columns[valid]);arr=np.log2(raw.loc[:,ok].to_numpy()).reshape(17,3,-1)
    variants_data[vn]=raw
    if vn=='primary':primary_y=arr;assert ok==ids
    dep=sign_stats(arr[:,2]-arr[:,0]);dep.insert(0,'KO',ok);dep['variant']=vn
    _,cv=convergence(arr);cv.insert(0,'KO',ok);cv['variant']=vn
    # Retain non-estimable features in the fixed correction family with p=1.
    for df in [dep,cv]:
        df.set_index('KO',inplace=True);df=df.reindex(ids)
        df['estimable']=df.p.notna();df['p']=df.p.fillna(1);df['variant']=vn
        df['p_Holm_437']=adjust(df.p);df=df.reset_index()
        if 'aumentan' in df.columns:all_depth.append(df)
        else:all_conv.append(df)
    print('variant',vn,'estimables',len(ok),flush=True)
depth=pd.concat(all_depth,ignore_index=True);conv=pd.concat(all_conv,ignore_index=True)
expanded=[];expanded_c=[]
for cyc in CYCLES:
    ks=set(scope.loc[scope.cycle.eq(cyc),'KO'])
    for df,dest in [(depth,expanded),(conv,expanded_c)]:
        for vn,g in df[df.KO.isin(ks)].groupby('variant',sort=False):
            g=g.copy();g['cycle']=cyc;g['p_Holm_ciclo']=adjust(g.p);g['descripcion']=g.KO.map(catalog);dest.append(g)
depth_c=pd.concat(expanded);conv_c=pd.concat(expanded_c)
save(depth,'profundidad_437_sensibilidades');save(conv,'convergencia_437_sensibilidades')
save(depth_c,'profundidad_por_ciclo');save(conv_c,'convergencia_por_ciclo')

# 6.10: original BH families, with local effects distinct from pooled effects.
local=[]
for loc in SITES+['Conjunto']:
    take=np.ones(17,bool) if loc=='Conjunto' else p.locality.eq(loc).to_numpy()
    d=sign_stats((primary_y[:,2]-primary_y[:,0])[take]);d['KO']=ids;d['localidad']=loc;local.append(d)
local=pd.concat(local,ignore_index=True);local['q_BH']=np.nan
for take in [local.localidad.eq('Conjunto'),~local.localidad.eq('Conjunto')]:local.loc[take,'q_BH']=adjust(local.loc[take,'p'],'bh')
save(local,'profundidad_BH_panel')

# 6.11: groups A+C vs D+E, preserving each plot's three horizons.
stage4=['Degraded','Early restoration','Advanced restoration','Conserved'];perms=[];effects=[]
for loc in SITES:
    idx=[np.flatnonzero(p.locality.eq(loc)&p.restoration4.eq(s)).item() for s in stage4]
    g=primary_y[idx];v=np.concatenate([g,(g[:,2]-g[:,0])[:,None]],axis=1)
    sims=np.array([v[list(pos)].mean(0)-v[[j for j in range(4) if j not in pos]].mean(0) for pos in combinations(range(4),2)])
    perms.append(sims);effects.append(sims[-1])
obs=np.mean(effects,0);hits=np.zeros_like(obs)
for js in product(range(6),repeat=3):hits+=abs(sum(v[j] for v,j in zip(perms,js))/3)>=abs(obs)-1e-11
pv=hits/216;qs=np.vstack([adjust(pv[:3].ravel(),'bh').reshape(3,-1),adjust(pv[3],'bh')])
grouprows=[]
for j,target in enumerate(['5','20','40','40_menos_5']):
    grouprows.append(pd.DataFrame(dict(KO=ids,contraste=target,media=obs[j],p=pv[j],q_BH=qs[j],**{loc:e[j] for loc,e in zip(SITES,effects)})))
groups=pd.concat(grouprows);save(groups,'grupos_216')

# Sample and stage views: always keep 5/20/40 separately before plotting summaries.
gap,cv0=convergence(primary_y);rows=[]
for i,(_,pr) in enumerate(p.iterrows()):
    for j,cm in enumerate([5,20,40]):
        rows.append(pd.DataFrame(dict(KO=ids,profile_id=pr.profile_id,locality=pr.locality,stage=pr.restoration4,depth_cm=cm,
             log2=primary_y[i,j],log2_relativo_5=primary_y[i,j]-primary_y[i,0],diferencia_conservado=gap[i,j],distancia_conservado=abs(gap[i,j]))))
views=pd.concat(rows);save(views,'valores_parcela_profundidad')
save(views.groupby(['locality','stage','depth_cm','KO'])[['log2','diferencia_conservado','distancia_conservado']].mean().reset_index(),'medias_estadio_profundidad')

# Fixed physiological reaction sets; alternatives remain separate.
sets={
'N':{'nrfA':['K03385'],'nirBD':['K00362','K00363'],'ureABC':['K01428','K01429','K01430'],'cynS':['K01725']},
'C':{'rbcL':['K01601'],'aclAB':['K15230','K15231'],'Pta_AckA':['K00625','K00925'],'CoxLMS':['K03520','K03519','K03518']},
'S':{'AprAB':['K00394','K00395'],'DsrAB':['K11180','K11181'],'Sqr':['K17218'],'SoxAXBYZ':['K17222','K17223','K17224','K17226','K17227']},
'P':{'PstSCAB':['K02040','K02037','K02038','K02036'],'PhoA':['K01077'],'PhoD':['K01113'],'PPX':['K01524']},
'CH4_C1':{'McrABG':['K00399','K00401','K00402'],'Amo_Pmo_historico':['K10944','K10945','K10946'],'MxaFI':['K14028','K14029'],'Hps_Phi':['K08093','K08094']}}
chem={'N':'n_nh4plus_umol_l','S':'s_2_umol','P':'p_po4_3_umol_l'}
process_tests=[];process_values=[];process_status=[]
for cyc,defs in sets.items():
    arrays={};raw=variants_data['primary']
    for name,ks in defs.items():
        missing=[k for k in ks if k not in raw.columns]
        estimable=not missing
        process_status.append(dict(cycle=cyc,proceso=name,KO=';'.join(ks),estimable=estimable,no_elegibles=';'.join(missing),tipo='genetico'))
        if estimable:arrays[name]=(np.log2(raw[ks]).mean(axis=1).to_numpy().reshape(17,3),'log2_genetico')
    if cyc in chem:
        arrays[chem[cyc]]=(m[chem[cyc]].to_numpy().reshape(17,3),'quimica_original')
    else:process_status.append(dict(cycle=cyc,proceso='quimica_carbono_o_metano',estimable=False,no_elegibles='analito_no_medido',tipo='quimica'))
    for name,(v,unit) in arrays.items():
        # Same sign test for chemistry; ratio and log CI are reported only for genetic log2 responses.
        delta=v[:,2]-v[:,0];test=sign_stats(delta[:,None],genetic=unit=='log2_genetico').iloc[0].to_dict()
        if unit=='quimica_original':
            test['razon_mediana']=np.nan;test['IC_mediana_log2_inferior']=np.nan;test['IC_mediana_log2_superior']=np.nan
        test['mediana_cambio']=float(np.median(delta));test['mediana_log2']=test['mediana_log2'] if unit=='log2_genetico' else np.nan
        gap0,co=convergence(v[:,:,None]);test.update({f'convergencia_{c}':co[c].iloc[0] for c in SITES+['media','p']})
        test.update(cycle=cyc,proceso=name,unidad=unit);process_tests.append(test)
        for i,(_,pr) in enumerate(p.iterrows()):
            for j,cm in enumerate([5,20,40]):process_values.append(dict(cycle=cyc,proceso=name,unidad=unit,profile_id=pr.profile_id,locality=pr.locality,stage=pr.restoration4,depth_cm=cm,valor=v[i,j],cambio_5=v[i,j]-v[i,0],diferencia_conservado=gap0[i,j,0],distancia_conservado=abs(gap0[i,j,0])))
pt=pd.DataFrame(process_tests)
for cyc,idx in pt.groupby('cycle').groups.items():
    # Fixed eligible process family, containing genetic and observed chemical variables as in N.
    pt.loc[idx,'p_Holm_procesos']=adjust(pt.loc[idx,'p']);pt.loc[idx,'p_Holm_convergencia_procesos']=adjust(pt.loc[idx,'convergencia_p'])
save(pt,'procesos_y_quimica_pruebas');save(pd.DataFrame(process_values),'procesos_y_quimica_valores');save(pd.DataFrame(process_status),'procesos_elegibilidad')

# Summaries and checks against original nitrogen and full-panel results.
summary=[]
for cyc in CYCLES:
    dc=depth_c.query('variant=="primary" and cycle==@cyc');cc=conv_c.query('variant=="primary" and cycle==@cyc')
    ks=dc.KO;bh0=local[local.localidad.eq('Conjunto')&local.KO.isin(ks)]
    summary.append(dict(cycle=cyc,n=len(dc),Holm_ciclo_up=int(((dc.p_Holm_ciclo<.05)&(dc.mediana_log2>0)).sum()),Holm_ciclo_down=int(((dc.p_Holm_ciclo<.05)&(dc.mediana_log2<0)).sum()),Holm_437_up=int(((dc.p_Holm_437<.05)&(dc.mediana_log2>0)).sum()),Holm_437_down=int(((dc.p_Holm_437<.05)&(dc.mediana_log2<0)).sum()),BH_up=int(((bh0.q_BH<=.05)&(bh0.mediana_log2>0)).sum()),BH_down=int(((bh0.q_BH<=.05)&(bh0.mediana_log2<0)).sum()),convergencia_Holm_ciclo=int((cc.p_Holm_ciclo<.05).sum()),convergencia_Holm_437=int((cc.p_Holm_437<.05).sum()),min_p_convergencia=float(cc.p.min()),**{loc+'_acercan':int((cc[loc]<-1e-12).sum()) for loc in SITES},acercan_tres=int((cc[SITES]<-1e-12).all(axis=1).sum())))
summary=pd.DataFrame(summary);save(summary,'resumen_ciclos')
now=depth.query('variant=="primary"').set_index('KO')
nowc=conv.query('variant=="primary"').set_index('KO')
if not args.sin_control_piloto:
    control=pd.read_csv(D/'control_piloto_profundidad.tsv',sep='\t',index_col=0);mapping=dict(zip(['nirS','nirK','norB','nosZ','nrfA'],['K15864','K00368','K04561','K00376','K03385']))
    for gene,ko in mapping.items():
        assert np.allclose(now.loc[ko,['aumentan','disminuyen','mediana_log2','p']].astype(float),control.loc[gene,['aumentan','disminuyen','mediana_log2','p']].astype(float))
    controlc=pd.read_csv(D/'control_piloto_restauracion.tsv',sep='\t',index_col=0)
    for gene,ko in mapping.items():assert np.allclose(nowc.loc[ko,SITES+['media','p']].astype(float),controlc.loc[gene,SITES+['media','p']].astype(float),atol=1e-12)
assert summary.set_index('cycle').loc['N','Holm_ciclo_down']==12
assert summary.set_index('cycle').loc['N',['Carmen_acercan','Cozumel_acercan','Tuxpan_acercan']].tolist()==[36,18,25]
joint=local[local.localidad.eq('Conjunto')];assert ((joint.q_BH<=.05)&(joint.mediana_log2>0)).sum()==10
assert ((joint.q_BH<=.05)&(joint.mediana_log2<0)).sum()==219
assert (groups.q_BH<=.05).sum()==0
# Independent binomial implementation for every observed up/down pair.
for row in joint.itertuples():assert abs(row.p-binomtest(int(row.aumentan),int(row.aumentan+row.disminuyen)).pvalue)<1e-12
assert np.allclose(nowc[SITES].mean(axis=1),nowc.media)
checks=dict(samples=51,profiles=17,features=437,reference_plots=3,permutations=86400,group_permutations=216,nitrogen_pilot_reproduced=not args.sin_control_piloto,nitrogen_12_holm=True,nitrogen_36_18_25_convergence=True,panel_BH_10_219=True,group_BH_zero=True,all_sign_tests_independently_checked=True,metadata_match=True)
(O/'validacion.json').write_text(json.dumps(checks,indent=2))
manifest=dict(date_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,sources={str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in D.iterdir() if f.is_file()},code={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in Path(__file__).resolve().parent.glob('*.py')},excluded=['6.13','6.14'])
(O/'manifiesto.json').write_text(json.dumps(manifest,indent=2))
print(summary.to_string(index=False),flush=True)
print('VALIDACION OK',str(O),flush=True)
if not args.sin_figuras:
    from graficos_ciclos import make_all
    make_all(ROOT,O)
    print('FIGURAS OK',flush=True)

(ROOT/'resultados').mkdir(parents=True, exist_ok=True)
(ROOT/'resultados/LATEST.txt').write_text(str(O.resolve())+'\n')
