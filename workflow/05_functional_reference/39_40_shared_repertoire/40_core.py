"""Python 3.12, pandas 2.2, numpy 2.3. Intersection of the locality screen with conserved cores and marker panels."""
from pathlib import Path
import pandas as pd,numpy as np,sys
root,inputs,stage38,out=map(Path,sys.argv[1:])
r=root/'resultados';m=pd.read_csv(r/'01_diseno.csv').set_index('sample_id')
panel=pd.read_csv(stage38/'01_cobertura_KO.csv').query('elegible').KO
a=[];b=[];c=[];checks=[];l=[]
for db in ['KO','PFAM']:
 x=pd.read_csv(inputs/(db+'_complete_RPK.tsv'),sep='\t',index_col=0,keep_default_na=False)
 t=pd.read_csv(r/('09_'+db+'_exploracion.csv'),keep_default_na=False).set_index('id')
 assert set(x)==set(m.index) and t.index.is_unique and x.index.is_unique
 y=x.div(x.sum());co=m.query("estadio=='C'").index
 assert len(co)==9
 for threshold in [0,.00005,.0001,.0002,.0005]:
  detected=y>=threshold if threshold else y>0
  core=detected[co].all(axis=1)
  ix=core[core].index;ids=t.index.intersection(ix)
  hit=t.loc[ids].q_BH<=.05
  a.append([db,threshold*100,len(ix),len(ids),sum(hit),100*hit.mean(),100*detected.loc[ix,m.query("estadio=='D'").index].mean().median()])
  for pc in [.5,1,2]:
   zz=np.log(x.loc[ids]+pc);zz-=zz.mean()
   for (s,d),cell in m.groupby(['locality','depth_cm']):
    cols=cell.reset_index().set_index('estadio').sample_id
    ud=np.linalg.norm(zz[cols.D]-zz[cols.C]);va=np.linalg.norm(zz[cols.A]-zz[cols.C])
    checks.append([db,threshold*100,pc,s,d,ud,va,100*(1-va/ud)])
  for site in m.locality.unique():
   other=m.query("estadio=='C' and locality!=@site").index
   assert len(other)==6
   u=t.index.intersection(x.index[detected[other].all(axis=1)])
   for pc in [.5,1,2]:
    zz=np.log(x.loc[u]+pc);zz-=zz.mean()
    for d,cell in m[m.locality==site].groupby("depth_cm"):
     cols=cell.reset_index().set_index("estadio").sample_id
     ud=np.linalg.norm(zz[cols.D]-zz[cols.C]);va=np.linalg.norm(zz[cols.A]-zz[cols.C])
     l.append([db,threshold*100,pc,site,d,len(u),ud,va,100*(1-va/ud)])
  if threshold==.0001:
   assert len(ids)==len(ix)==(1647 if db=='KO' else 1620)
   p=t.copy();p['nucleo']=p.index.isin(ids);p['panel437']=p.index.isin(panel) if db=='KO' else None
   p['capa']=db;c.append(p.reset_index())
   groups={'todos':t.index,'nucleo':ids,'fuera_nucleo':t.index.difference(ids)}
   if db=='KO':groups['panel437']=panel
   z=np.log1p(x.loc[t.index]);z-=z.mean()
   for (s,d),cell in m.groupby(['locality','depth_cm']):
    cols=cell.reset_index().set_index('estadio').sample_id
    for name,subset in groups.items():
     h=z.loc[subset]
     u=h[cols.D]-h[cols.C];v=h[cols.A]-h[cols.C]
     q=(u*u-v*v).sum()
     b.append([db,s,d,name,len(h),q,100*(1-np.linalg.norm(v)/np.linalg.norm(u)),100*(1-np.linalg.norm(v-v.mean())/np.linalg.norm(u-u.mean()))])
pd.DataFrame(a,columns=['capa','umbral_pct','nucleo','evaluados','q_BH_005','pct_q005','mediana_degradado_pct']).to_csv(out/'nucleo.csv',index=False)
pd.DataFrame(b,columns=['capa','sitio','cm','grupo','n','aporte_d2','reduccion_pct_coordenadas','reduccion_pct_recentrada']).to_csv(out/'proximidad.csv',index=False)
pd.concat(c).to_csv(out/'inventario.csv',index=False)

pd.DataFrame(checks,columns=["capa","umbral_pct","pc","sitio","cm","d_DC","d_AC","reduccion_pct"]).to_csv(out/"control.csv",index=False)

pd.DataFrame(l,columns=["capa","umbral_pct","pc","sitio","cm","n","d_DC","d_AC","reduccion_pct"]).to_csv(out/"sin_localidad.csv",index=False)
