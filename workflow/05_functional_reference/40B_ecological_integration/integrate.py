"""Recompute integrated evidence from V2 Supplementary Data 1 and three quantified matrices."""
import itertools
from pathlib import Path
import numpy as np
import pandas as pd
import sys
base,matrices,out=map(Path,sys.argv[1:])
out.mkdir(exist_ok=False,parents=True)
def read(file):
    return pd.read_csv(base/file,sep='\t' if file.endswith('.tsv') else ',')
def save(frame,name):
    frame.to_csv(out/(name+'.tsv'),sep='\t',index=False,float_format='%.10g')
def holm(x):
    i=np.argsort(x)
    return np.minimum(1,np.maximum.accumulate(np.sort(x)*np.arange(len(x),0,-1))[np.argsort(i)])
m=read('26/metadata_analysis.csv').sort_values(['locality','profile_id','depth_cm']).reset_index(drop=True)
assert m.sample_id.is_unique and m.depth_cm.tolist()==[5,20,40]*17
ids=m.sample_id
sites=['Carmen','Cozumel','Tuxpan']
chem=read('source_data/environment_51_plot_depth_means.tsv').set_index('sample_id').loc[ids]
assert (chem.depth_cm.values==m.depth_cm).all()
loci=read('40/inventario.csv')
env=read('source_data/environment_primary_enriched_terms.tsv')
cycles=read('38/01_cobertura_KO.csv').query('elegible').set_index('KO').ciclos
assert len(cycles)==437
def H(x):return x@np.linalg.pinv(x)
def design(*names):
    return np.column_stack([pd.get_dummies(m[n]).values.astype(float) for n in names])
P=H(design('locality','restoration4','depth_cm'))-H(design('restoration4','depth_cm'))
cov=[];div=[];land=[];features=[]
for site,g in m.groupby('locality'):
    c=chem.iloc[g.index]
    for key in ['salinity','pH','redox','ammoniacal_N','phosphate','sulfide']:
        y=c[key].values.reshape(-1,3)
        land.append([site,key,*np.median(y,axis=0),sum(y[:,2]>y[:,0]),sum(y[:,2]<y[:,0])])
    for key in ['ndvi_p50','water_prop_mndwi']:
        assert g.groupby('profile_id')[key].nunique().max()==1
        land.append([site,key,g[key].median(),None,None,None,None])
save(pd.DataFrame(land,columns=['site','measure','median_5_or_plot','median_20','median_40','up','down']),'habitat')
for layer,file in [('Kaiju','13_Kaiju_especies_conteos_pares.tsv'),('KO','KO_complete_RPK.tsv'),('PFAM','PFAM_complete_RPK.tsv')]:
    a=pd.read_csv(matrices/file,sep='\t',index_col=0,keep_default_na=False)[ids]
    assert a.index.is_unique
    if layer!='Kaiju':
        t=loci[loci.capa==layer].set_index('id').copy()
        a=a.loc[t.index]
    x=np.log1p(a.T.values)
    x-=x.mean(1,keepdims=True)
    assert x.shape==(51,dict(Kaiju=22220,KO=7802,PFAM=7190)[layer])
    if layer!='Kaiju':
        ss=((P@x)**2).sum(0)
        t['share_pct']=100*ss/ss.sum()
        t['cycle']=t.index.map(cycles) if layer=='KO' else ''
        t['top_site']=t[['dCLR2_'+s for s in sites]].idxmax(axis=1).str[6:]
        t['depths_top']=[getattr(r,'maximo_n_profundidades_'+r.top_site) for r in t.itertuples()]
        t['stages_top']=[getattr(r,'maximo_n_estadios_'+r.top_site) for r in t.itertuples()]
        features.append(t.reset_index())
    hill=read('26/'+('Taxonomy' if layer=='Kaiju' else layer)+'_hill_samples.csv').set_index('sample_id').loc[ids].q1_exp_shannon.values
    for site,g in m.groupby('locality'):
        n=len(g)//3
        z=chem.iloc[g.index][['salinity','redox','phosphate']].to_numpy().copy()
        z[:,2]=np.arcsinh(z[:,2]/.51)
        within=np.eye(3*n)-np.kron(np.eye(n),np.ones((3,3))/3)
        resid=np.kron(np.eye(n)-np.ones((n,n))/n,np.eye(3)-np.ones((3,3))/3)
        gram=x[g.index]@x[g.index].T
        def ratio(A,k):
            G=A@gram@A
            return (G*H(A@z[:,:k])).sum()/np.trace(G)
        r=ratio(within,3)
        G=resid@gram@resid
        proj=H(resid@z)
        idx=np.arange(n*3).reshape(n,3)
        vals=np.array([(G[np.ix_(ix,ix)]*proj).sum()/np.trace(G) for ix in
            (idx[list(order)].ravel() for order in itertools.permutations(range(n)))])
        cov.append([layer,site,r,r-ratio(within,2),vals[0],len(vals),np.mean(vals>=vals[0]-1e-10)])
        h=hill[g.index].reshape(n,3)
        orders=np.array(list(itertools.permutations(range(3))))
        configs=np.indices((6,)*n).reshape(n,-1)
        means=sum(h[i,orders[configs[i]]] for i in range(n))/n
        stat=((means-h.mean())**2).sum(1)
        div.append([layer,site,*np.median(h,axis=0),len(stat),np.mean(stat>=stat[0]-1e-9)])
for rows,cols,key in [(cov,'layer site within_R2 added_phosphate residual_R2 permutations p','chemistry'),(div,'layer site median5 median20 median40 permutations p','diversity')]:
    b=pd.DataFrame(rows,columns=cols.split())
    b['Holm']=holm(b.p.to_numpy())
    save(b,key)
f=pd.concat(features)
f=f.merge(env[['term','axis','direction','fold_enrichment','retained_gene_q005','retained_single_KO']],left_on='id',right_on='term',how='left')
save(f,'locality_features')
# Descriptive integrations. Keep one feature per catalogue before summing contributions.
f=f.drop_duplicates(['capa','id'])
stats=read('source_data/profundidad_437_sensibilidades.tsv')
assert stats.groupby('variant').size().eq(437).all()
focus=['K00284','K11180','K00937']
depth=stats.query("variant=='primary'").set_index('KO')
assert ((depth.p_Holm_437<.05)&(depth.disminuyen==17)).sum()==55
assert (stats.pivot(index='KO',columns='variant',values='p_Holm_437')<.05).all(axis=1).sum()==37
assert stats[stats.KO.isin(focus)].disminuyen.eq(17).all()
# Variation in the leading locality across the five quantifications of the same KO.
leaders={}
for version in stats.variant.unique():
    values=read('source_data/'+version+'_normalized.tsv').set_index('KO').loc[cycles.index,ids]
    values=values.loc[(values>0).all(axis=1)]
    log=np.log2(values.T).reset_index(drop=True)
    levels=log.groupby([m.locality,m.restoration4]).mean().groupby(level=0).mean()
    leaders[version]=levels.idxmax()
leaders=pd.DataFrame(leaders)
leaders['n_estimable']=leaders.notna().sum(axis=1)
leaders['n_same_as_primary']=leaders.eq(leaders.primary,axis=0).sum(axis=1)
save(leaders.reset_index(),'five_quantifications')
sets=cycles.str.split(';').explode()
selected={'C':sets[sets=='C'].index,'N':sets[sets=='N'].index,'S':sets[sets=='S'].index,'P':sets[sets=='P'].index,'CH4_C1':sets[sets=='CH4_C1'].index,
'transport':['K05845','K05846','K05847','K03307','K02026','K02027'],
'regulation':['GerE','HATPase_c','Response_reg']}
rows=[]
for name,keys in selected.items():
    z=f[f.id.isin(keys)]
    assert len(z)==len(keys)
    rows.append([name,z.capa.iloc[0],len(z),sum(z.nucleo),sum(z.q_BH<=.05),z.share_pct.sum(),
                 *(sum((z.q_BH<=.05)&(z.top_site==s)) for s in sites)])
save(pd.DataFrame(rows,columns=['dimension','layer','n','core','BH_hits','share_pct',*sites]),'dimensions')
rules=read('source_data/rule_sample_evidence_recomputed.tsv')
assert len(rules)==51*90
rc=rules.groupby(['rule_id','locality','state']).size().unstack(fill_value=0).reset_index()
save(rc,'component_evidence')
panel=read('39/resultados/11_medias_perfil.csv')
ap=panel.query("panel in ['Sqr','AprAB']").pivot(index=['perfil','sitio','estadio','variante'],columns='panel',values='razon40_5').reset_index()
for k in ['ammoniacal_N','phosphate','sulfide','redox']:
    u=chem.pivot(index='site_id',columns='depth_cm',values=k)
    ap[k+'_delta']=ap.perfil.map(u[40]-u[5])
save(ap,'paired_profiles')
t=ap.query("sitio=='Tuxpan'")
assert ((t.estadio=='C')==(t.AprAB<1)).all()
assert ((t.estadio=='C')==(t.sulfide_delta>0)).all()
assert ((t.estadio=='C')==(t.ammoniacal_N_delta>0)).all()
assert ((t.estadio=='C')==(t.Sqr<1))[t.variante=='primary'].all()
assert ((t.Sqr<1)&(t.estadio!='C')).any()
markers=read('39/resultados/05_sensibilidad.csv')
tests=read('39/resultados/12_familias.csv')
summary=[]
for row in read('tables/Table_S5C.tsv').query('estimable').itertuples():
    ids2=row.KO.split(';')
    z=f[f.id.isin(ids2)]
    assert len(z)==len(ids2)
    q=markers[markers.panel==row.proceso]
    a=q[q.analisis=='nivel'].set_index('version')[sites]
    b=q[q.analisis=='cambio_40_5'].set_index('version')[sites]
    h=tests[tests.panel==row.proceso].set_index('analisis').p_Holm_34
    summary.append([row.cycle,row.proceso,row.KO,len(z),sum(z.nucleo),sum(z.q_BH<=.05),z.share_pct.sum(),
                    *a.loc['primary'],h.nivel,*b.loc['primary'],h.cambio_40_5,
                    *a.idxmax(axis=1).value_counts().reindex(sites,fill_value=0),
                    *(b>1).sum()])
save(pd.DataFrame(summary,columns=['cycle','panel','KO','components','core','hits','share_pct',
 *['mean_'+s for s in sites],'level_Holm34',*['ratio_'+s for s in sites],'depth_Holm34',
 *['highest_of_5_'+s for s in sites],*['increases_of_5_'+s for s in sites]]),'markers')
# Ensure horizons and taxonomic counts agree with the released Hill estimates.
from hashlib import sha256
for name,expected in {
'KO_complete_RPK.tsv':'40ffa464ac84e97955c39f268e461dfe81b237feb29d9b3e302c5762564ed408',
'PFAM_complete_RPK.tsv':'e6edbbb3203541792f0d6f766b9c100226adf01ff1dfe836400b8580fa59af32',
'13_Kaiju_especies_conteos_pares.tsv':'e1f04537c14ca34ba6aa0f21d18c98664b6172556d58a63b497781674abef409'}.items():
    assert sha256((matrices/name).read_bytes()).hexdigest()==expected
    t=pd.read_csv(matrices/name,sep='\t',index_col=0,keep_default_na=False)[ids]
    prop=t.div(t.sum())
    hill=np.exp(-(prop*np.log(prop.where(prop>0))).sum())
    label='Taxonomy' if name.startswith('13_') else name.split('_')[0]
    np.testing.assert_allclose(hill,read('26/'+label+'_hill_samples.csv').set_index('sample_id').loc[ids].q1_exp_shannon,rtol=1e-8)
assert f.shape[0]==14992
np.testing.assert_allclose(f.groupby('capa').share_pct.sum(),100)
assert (f.loc[f.panel437.eq(True),'q_BH']<=.05).sum()==193
assert (f[f.id.isin(selected['transport'])].nucleo).all()
assert (ap[['sulfide_delta','ammoniacal_N_delta','phosphate_delta']]!=0).all().all()
print('Validated 51 samples, 3 matrices, 437 KOs, 17 sets, 90 rules, locality and paired contrasts.')
