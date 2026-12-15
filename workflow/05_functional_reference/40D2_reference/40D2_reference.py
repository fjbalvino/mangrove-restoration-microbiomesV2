"""Descriptive local comparisons. Never treat the selected masks as independent tests."""
from pathlib import Path
import sys, json, hashlib, platform
import pandas as pd
import numpy as np
import scipy
from scipy.stats import spearmanr

if not __debug__:
    raise RuntimeError('Do not use -O')
base,mat,local,out=map(Path,sys.argv[1:])
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
files=[base/'39/resultados/01_diseno.csv',base/'38/03_perfiles.csv',base/'40/proximidad.csv',
       base/'40/distances.csv',base/'38/12_gradiente.csv',mat/'KO_complete_RPK.tsv',mat/'PFAM_complete_RPK.tsv']
hashes={p.name:sha(p) for p in files}
assert hashes==json.loads(Path(__file__).with_name('inputs.json').read_text())
hashes['catalogue.tsv']=sha(local/'catalogue.tsv')
assert hashes['catalogue.tsv']==json.loads((local/'manifest.json').read_text())['outputs']['catalogue.tsv']
m=pd.read_csv(files[0]).set_index('sample_id')
panel=pd.read_csv(files[1]).query("variante=='primary'").pivot(index='muestra',columns='panel',values='dist_nivel').loc[m.index]
assert panel.shape==(51,17) and panel.notna().all().all()
assert (panel[m.estadio=='C'].abs()<1e-10).all().all()
f=pd.read_csv(local/'catalogue.tsv',sep='\t',keep_default_na=False)
assert not f.duplicated(['layer','id']).any()
raw,contrasts,masks=[],[],[]
def compare(block,db,label,n,dist):
    y=block[block.estadio!='C']
    assert len(y) in (4,5) and set(y.estadio)==set('DEIA') and len(y)==y.profile_id.nunique()
    assert dist.index.equals(block.index) and dist[block.estadio=='C'].abs().max()<1e-9
    vals=dist.loc[y.index]
    site,depth=block.locality.iloc[0],block.depth_cm.iloc[0]
    for sample,x in vals.items():
        raw.append([db,label,site,depth,sample,y.loc[sample,'estadio'],x])
    d,e,i,a=vals.groupby(y.estadio).mean().loc[list('DEIA')]
    rho=spearmanr(y.estadio.map('DEIA'.index),-vals).statistic
    contrasts.append([db,label,site,depth,n,d,e,i,a,d-a,100*(1-a/d) if d>1e-12 else np.nan,
                      (d+e-i-a)/2,rho,d>e>i>a])

for db,path in zip(['KO','PFAM'],files[-2:]):
    t=f[f.layer==db].set_index('id').sort_index()
    x=pd.read_csv(path,sep='\t',index_col=0,keep_default_na=False)
    assert set(m.index)==set(x.columns) and x.index.is_unique
    rel=x.loc[t.index,m.index].T/x.sum().loc[m.index].values[:,None]
    z=np.log1p(x.loc[t.index,m.index].T)
    clr=z.sub(z.mean(axis=1),axis=0)
    fixed={'all':np.ones(len(t),bool),'core':t.nucleo,'other':~t.nucleo,
           'differentiated':t.group.isin(['II','III'])}
    for group in ['I','II','III','IV']:
        fixed[group]=t.group.eq(group)
    if db=='KO':
        fixed['panel437']=t.cycle.ne('')
        assert fixed['panel437'].sum()==437
    for site,block in m.groupby('locality'):
        train=m[m.locality!=site]
        ref=train[train.estadio=='C'].index
        assert len(ref)==6 and set(train.index).isdisjoint(block.index)
        core=(rel.loc[ref]>=.0001).all()
        mean=clr.loc[train.index].groupby([train.locality,train.estadio,train.depth_cm]).mean().groupby(level=0).mean()
        delta=(mean.iloc[0]-mean.iloc[1]).abs()
        # Independent of the focal site's stage allocations. A different target from BH selection.
        transfer=(~core)&(delta.where(~core).rank(method='first',ascending=False)<=int((~core).sum()//3))
        masks.extend([db,site,i] for i in t.index[transfer])
        for cm,cell in block.groupby('depth_cm'):
            ref_id=cell.query("estadio=='C'").index.item()
            diff=z.loc[cell.index]-z.loc[ref_id]
            for label,ix in dict(fixed,other_sites_upper_third=transfer).items():
                a=diff.loc[:,ix].to_numpy()
                dist=np.linalg.norm(a-a.mean(axis=1,keepdims=True),axis=1)
                compare(cell,db,label,a.shape[1],pd.Series(dist,index=cell.index))
for _,block in m.groupby(['locality','depth_cm']):
    for name in panel:
        compare(block,'marker',name,1,panel.loc[block.index,name])
r=pd.DataFrame(contrasts,columns='layer subset locality depth_cm dimensions D E I A endpoint_gain endpoint_pct grouped_gain ordinal_rho strictly_ordered_means'.split())
dist=pd.DataFrame(raw,columns='layer subset locality depth_cm sample_id stage distance'.split())
assert len(r)==36*9 and len(dist)==36*42
assert not r.duplicated(['layer','subset','locality','depth_cm']).any()
assert r.ordinal_rho.notna().all()
old=pd.read_csv(files[2])
for row in old.itertuples():
    subset={'todos':'all','nucleo':'core','fuera_nucleo':'other','panel437':'panel437'}[row.grupo]
    new=r[(r.layer==row.capa)&(r.subset==subset)&(r.locality==row.sitio)&(r.depth_cm==row.cm)]
    np.testing.assert_allclose(new.endpoint_pct.item(),row.reduccion_pct_recentrada,atol=1e-8)
old=pd.read_csv(files[3]).set_index('sample_id')
for (layer,subset),a in dist[dist.subset.isin(['all','core','other'])].groupby(['layer','subset']):
    np.testing.assert_allclose(a.distance,old.loc[a.sample_id,layer+'_'+subset],atol=1e-8)
old=pd.read_csv(files[4]).query("variante=='primary' and distancia=='dist_nivel'").set_index('panel')
avg=r[r.layer=='marker'].groupby('subset').ordinal_rho.mean()
np.testing.assert_allclose(avg,old.loc[avg.index,'rho_media'],atol=1e-8)
for k in ['I','II','III','IV','differentiated']:
    assert len(r[r.subset==k])==18
out.mkdir(parents=True,exist_ok=False)
for name,frame in [('contrasts',r),('distances',dist),('transfer',pd.DataFrame(masks,columns=['layer','held_out','id']))]:
    frame.to_csv(out/(name+'.tsv'),sep='\t',index=False,float_format='%.12g')
(out/'manifest.json').write_text(json.dumps(dict(inputs=hashes,script=sha(Path(__file__)),
    outputs={p.name:sha(p) for p in sorted(out.glob('*.tsv'))},python=platform.python_version(),
    numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__),indent=2)+'\n')
