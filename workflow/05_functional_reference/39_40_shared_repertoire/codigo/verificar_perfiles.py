"""Recalcula los contrastes de 17 marcadores de forma independiente y documenta la comparación ambiental."""
import argparse,itertools,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
p=argparse.ArgumentParser(description=__doc__)
for key in ['inputs','a38','out']:p.add_argument('--'+key,required=True,type=Path)
a=p.parse_args()
out=a.out
def save(x,n):x.to_csv(out/n,index=False,float_format='%.12g')
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
s=json.loads((Path(__file__).parent/'huellas.json').read_text())
for k,h in s.items():assert sha((a.inputs if (a.inputs/k).exists() else a.a38)/k)==h
assert s==json.loads((out/'huellas.json').read_text())
m=pd.read_csv(a.inputs/'metadata_restauracion_manglares.csv').set_index('sample_id')
q=pd.read_csv(a.a38/'03_perfiles.csv')
idx=['sitio','estadio','perfil','variante']
pvt=q.pivot(index=idx,columns=['panel','cm'],values='media_geometrica')
mean=np.log2(pvt).T.groupby(level=0).mean().T
change=np.log2(pvt.xs(40,level=1,axis=1)/pvt.xs(5,level=1,axis=1))
pdv=mean.stack().rename('media_log2').to_frame().join(change.stack().rename('delta_log2')).reset_index()
pdv['media']=2**pdv.media_log2;pdv['razon40_5']=2**pdv.delta_log2
save(pdv,'11_medias_perfil.csv')
sites=['Carmen','Cozumel','Tuxpan']
r=pd.read_csv(out/'03_pruebas.csv')
def holm(p):
    ordered=p.sort_values()
    return ((len(p)-np.arange(len(p)))*ordered).cummax().clip(upper=1).reindex(p.index)
r['p_Holm_34']=holm(r.p)
save(r[['analisis','panel','p_Holm','p_Holm_34']],'12_familias.csv')
# Enumerate every permutation of profile identities, including repetitions of site labels.
for typ,t in [('nivel',mean),('cambio_40_5',change)]:
    data=t.xs('primary',level='variante')
    obs=data.groupby(['estadio','sitio']).mean().groupby('sitio').mean().loc[sites]
    ref=r[r.analisis==typ].set_index('panel').loc[data.columns]
    np.testing.assert_allclose(np.exp2(obs.T),ref[sites],rtol=1e-9)
    score=np.square(obs-obs.mean()).sum()
    np.testing.assert_allclose(score,ref.estadistico,rtol=1e-9)
    tall=np.zeros((1,3,len(data.columns)))
    for stage,b in data.groupby(level='estadio'):
        rows=np.array(list(itertools.permutations(range(len(b)))))
        z=b.to_numpy()[rows]
        perms=np.stack([z[:,b.index.get_level_values('sitio')==s,:].mean(1) for s in sites],axis=1)
        tall=(tall[:,None]+perms[None,:]).reshape(-1,3,len(data.columns))
    assert len(tall)==155520
    alt=np.square((tall-tall.mean(1,keepdims=True))/5).sum(1)
    n=(alt>=score.values-1e-10).sum(0)
    np.testing.assert_array_equal(n,ref.extremos.values*4)
    np.testing.assert_allclose(holm(ref.p),ref.p_Holm,rtol=1e-9)
# Matched chemistry, with the original measurement scale rather than a transformed variable.
d=m.reset_index().set_index(['profile_id','depth_cm'])[['s_2_umol','redox_shallow_mv','ph','salinity_ups','n_nh4plus_umol_l']].unstack()
e=d.xs(40,axis=1,level=1)-d.xs(5,axis=1,level=1)
e.columns=['delta_'+k for k in e.columns]
k=pdv[pdv.panel=='Sqr'].join(e,on='perfil')
k['signos_opuestos_sulfuro']=k.delta_log2*k.delta_s_2_umol<0
save(k,'13_Sqr_ambiente.csv')
# Selected pairs for the ecological discussion. The selection is post hoc.
sel={'K00634':'ptb','K00929':'buk','K15230':'aclA','K15231':'aclB','K17218':'sqr','K19713':'tsdA'}
raw=pd.read_csv(a.inputs/'KO_complete_RPK.tsv',sep='\t',index_col=0).loc[list(sel)].T
counts=pd.read_csv(a.inputs/'KO_complete_counts.tsv',sep='\t',index_col=0).loc[list(sel)]
den=pd.read_csv(a.a38/'01b_denominadores.csv').set_index('muestra').mediana76
assert (raw>0).all().all()
tab=np.log2(raw.div(den,axis=0)).join(m[['locality','restoration4','depth_cm']])
z=tab.groupby(['locality','restoration4']).mean().groupby('locality').mean()[list(sel)]
t=pd.read_csv(out/'09_KO_exploracion.csv').set_index('id').loc[list(sel)].copy()
t.insert(0,'simbolo',pd.Series(sel))
t['min_fragmentos_fraccionales']=counts.min(1)
for l in sites:t['fraccional_76_'+l]=2**z.loc[l]
save(t.reset_index(),'14_ejemplos_KO.csv')
for db in ['KO','PFAM']:
    y=pd.read_csv(out/f'09_{db}_exploracion.csv')
    assert np.array_equal(np.rint(y.p*38880).astype(int),y.extremos)
    np.testing.assert_allclose(y.q_BH,np.minimum.accumulate((y.p.values*len(y)/np.arange(1,len(y)+1))[::-1])[::-1].clip(0,1),atol=1e-9)
    assert np.allclose(y.filter(regex='^dCLR2').sum(1),0)
low=k.query("sitio=='Tuxpan'").groupby('variante').media.min()
high=k.query("sitio!='Tuxpan'").groupby('variante').media.max()
print('Sqr, mínimo Tuxpan y máximo de otras localidades',pd.concat([low,high],axis=1))
print(k.groupby(['variante','sitio']).signos_opuestos_sulfuro.sum().unstack())
print('Verificados los 34 contrastes, tres profundidades, familias y tablas de exploración.')
