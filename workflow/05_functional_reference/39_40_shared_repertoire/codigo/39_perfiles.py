"""Comparación entre localidades a partir de cuantificaciones 37 y 38. No usa distancias a Conservado."""
import argparse,itertools as it,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
S=['Carmen','Cozumel','Tuxpan']; E=list('DEIAC'); D=[5,20,40]
V=['primary','fractional','reference56','both_mates','supported_fractional']
def adjust(x,mode='holm'):
    n=len(x);o=np.argsort(x);a=x[o]
    if mode=='holm':a=np.maximum.accumulate(a*np.arange(n,0,-1))
    else:a=np.minimum.accumulate((a*n/np.arange(1,n+1))[::-1])[::-1]
    return np.minimum(a,1)[np.argsort(o)]
def contrast(x):return x-x.mean(axis=-2,keepdims=True)
def weights(loc,stage):
    fixed=np.zeros((5,3,len(loc))); maps=[]
    for j,e in enumerate(E):
        ix=np.where(stage==e)[0];labels=loc[ix]
        perms=np.array(sorted(set(it.permutations(labels))))
        block=np.zeros((len(perms),3,len(loc)))
        for k,s in enumerate(S):
            fixed[j,k,ix]=(labels==s)/sum(labels==s)
            block[:,k,ix]=(perms==s)/sum(labels==s)
        maps.append(block)
    sel=np.indices([len(v) for v in maps]).reshape(5,-1)
    null=sum(v[i] for v,i in zip(maps,sel))/len(E)
    assert null.shape==(38880,3,17)
    np.testing.assert_allclose(null.sum(2),1.)
    assert ((np.abs(null-fixed.mean(0)).sum((1,2))<1e-10)).sum()==1
    return fixed,null
def omnibus(x,fixed,null):
    # Two orthogonal contrasts span the space of three centred site means.
    score=np.square(contrast(fixed.mean(0)@x)).sum(0)
    a1=(null[:,0]-null[:,1])/np.sqrt(2)
    a2=(null[:,0]+null[:,1]-2*null[:,2])/np.sqrt(6)
    hits=[]
    for a in range(0,x.shape[1],128):
        y=x[:,a:a+128];b=score[a:a+128]
        tab=(a1@y)**2+(a2@y)**2
        hits.extend((tab>=b-1e-11*np.maximum(1,b)).sum(0))
    hits=np.array(hits);assert (hits>0).all()
    return score,hits,hits/len(null)
def main(inputs,prev,out):
    out.mkdir(exist_ok=False,parents=True)
    files={}
    def read(path,**kw):
        files[path.name]=hashlib.sha256(path.read_bytes()).hexdigest()
        return pd.read_csv(path,**kw)
    def save(t,name):t.to_csv(out/name,index=False,float_format='%.12g')
    m=read(inputs/'metadata_restauracion_manglares.csv').sort_values(['profile_id','depth_cm'])
    assert m.sample_id.is_unique and m.shape[0]==51
    assert m.groupby('profile_id').depth_cm.apply(list).apply(lambda z:z==D).all()
    for field in ['locality','restoration4','sampling']:
        assert m.groupby('profile_id')[field].nunique().max()==1
    assert m.groupby('sampling').locality.nunique().max()==1
    m['estadio']=m.restoration4.str[0]
    prof=m.iloc[::3].copy()
    stage=prof.estadio.to_numpy();loc=prof.locality.to_numpy()
    assert np.array_equal(pd.crosstab(loc,stage).loc[S,E].values,[[1,1,2,1,1],[1,1,2,1,1],[1,1,1,1,1]])
    w,wn=weights(loc,stage)
    ids=m.sample_id.values
    low=m.groupby('profile_id').seq_reads_retained_pct.min().reindex(prof.profile_id).values<50
    assert low.sum()==3
    save(m[['sample_id','profile_id','locality','estadio','depth_cm','sampling','seq_reads_retained_pct','seq_filtered_read_pairs']],'01_diseno.csv')
    a=read(prev/'03_perfiles.csv')
    assert len(a)==51*17*5 and set(a.muestra)==set(ids) and set(a.variante)==set(V)
    for c,key in zip(['sitio','perfil','cm','estadio'],['locality','profile_id','depth_cm','estadio']):
        assert (a[c]==a.muestra.map(m.set_index('sample_id')[key])).all()
    rules=read(prev/'02_elegibilidad_paneles.csv').fillna('')
    save(rules,'02_elegibilidad.csv')
    labels=rules.loc[rules.primary,'panel'].to_list();assert len(labels)==17
    comps=read(prev/'04_componentes.csv')
    check=comps.groupby(['variante','panel','muestra']).valor.agg(lambda x:np.log2(x).mean())
    np.testing.assert_allclose(check,np.log2(a.set_index(['variante','panel','muestra']).media_geometrica.reindex(check.index)),atol=1e-10)
    def tensor(v):
        t=a[a.variante==v].pivot(index='muestra',columns='panel',values='media_geometrica')
        return np.log2(t.loc[ids,labels].to_numpy()).reshape(17,3,17)
    Y=np.stack([tensor(v) for v in V])
    assert np.isfinite(Y).all()
    panes=rules.set_index('panel').loc[labels]
    B=np.einsum('esr,vrdp->vesdp',w,Y); g=B.mean(1)
    assert g.shape==(5,3,3,17)
    full=[]; comp=[]; checks=[]
    for target in ['nivel','cambio_40_5']:
        x=Y.mean(2) if target=='nivel' else Y[:,:,2]-Y[:,:,0]
        centers=x[0];avg=w@centers
        combined=avg.mean(0);alt=w.mean(0)@x
        leave=np.stack([np.delete(avg,i,axis=0).mean(0) for i in range(5)])
        six=np.stack([centers[loc==s].mean(0) for s in S])
        design=np.column_stack([np.ones(len(stage)),loc==S[1],loc==S[2],*[stage==e for e in E[1:]]])
        assert np.linalg.matrix_rank(design[~low])==7
        adj=np.zeros((3,7));adj[:,0]=1;adj[1,1]=adj[2,2]=1;adj[:,3:]=.2
        fit=adj@np.linalg.lstsq(design[~low],centers[~low],rcond=None)[0]
        fits=adj@np.linalg.lstsq(design,centers,rcond=None)[0]
        val,ex,ps=omnibus(centers,w,wn)
        p_adj=adjust(ps)
        for v in range(len(V)):
            _,_,sv=omnibus(x[v],w,wn)
            for j,p in enumerate(labels):
                checks.append([target,p,V[v],*np.exp2(alt[v,:,j]),sv[j],adjust(sv)[j]])
        for j,p in enumerate(labels):
            row=dict(analisis=target,panel=p,ciclo=panes.at[p,'ciclo'],estadistico=val[j],extremos=ex[j],n_perm=len(wn),p=ps[j],p_Holm=p_adj[j])
            for i,s in enumerate(S):
                row[s]=2**combined[i,j]
                row['rel_'+s]=2**contrast(combined)[i,j]
                row['perfiles_sube_'+s]=sum(centers[loc==s,j]>0) if target!='nivel' else None
            full.append(row)
            for i,k in it.combinations(range(3),2):
                def diff(y):return np.exp2(y[...,i,j]-y[...,k,j])
                ratios=diff(alt);lo=diff(leave)
                comp.append(dict(analisis=target,panel=p,numerador=S[i],denominador=S[k],razon=diff(combined),n_etapas_mayor=(diff(avg)>1).sum(),n_etapas_menor=(diff(avg)<1).sum(),
                             min_5_versiones=ratios.min(),max_5_versiones=ratios.max(),min_omitir_etapa=lo.min(),max_omitir_etapa=lo.max(),sin_conservado=lo[4],solo_restauracion=diff(avg[1:4].mean(0)),igual_por_perfil=diff(six),aditivo=diff(fits),aditivo_sin_baja_retencion=diff(fit)))
    save(pd.DataFrame(full),'03_pruebas.csv')
    save(pd.DataFrame(comp),'04_contrastes_descriptivos.csv')
    save(pd.DataFrame(checks,columns=['analisis','panel','version',*S,'p','p_Holm']),'05_sensibilidad.csv')
    tab=[]
    for j,p in enumerate(labels):
        for k,s in enumerate(S):
            for r,d in enumerate(D):
                vals=g[:,k,r,j]
                tab.append([p,s,d,2**vals[0],2**(vals[0]-g[0,:,r,j].mean()),2**vals.min(),2**vals.max(),*np.exp2(B[0,:,k,r,j])])
    save(pd.DataFrame(tab,columns=['panel','localidad','cm','nivel','rel_misma_profundidad','min_5_versiones','max_5_versiones',*E]),'06_detalle.csv')
    save(a[a.variante=='primary'][['sitio','estadio','perfil','cm','muestra','panel','media_geometrica']],'07_observaciones.csv')
    tab=[]
    for (p,ko),frame in comps[comps.variante=='primary'].groupby(['panel','KO']):
        xyz=np.log2(frame.set_index('muestra').loc[ids].valor.values.reshape(17,3))
        cc=w.mean(0)@xyz
        tab.append([p,ko,*np.exp2(cc.mean(1)),*np.exp2(cc[:,2]-cc[:,0])])
    save(pd.DataFrame(tab,columns=['panel','KO',*S,*['cambio_'+s for s in S]]),'08_componentes.csv')
    # Whole-dictionary screen. Effects in log2 CLR units with an offset of one RPK.
    for db in ['KO','PFAM']:
        r=read(inputs/(db+'_complete_RPK.tsv'),sep='\t',index_col=0,keep_default_na=False)
        c=read(inputs/(db+'_complete_counts.tsv'),sep='\t',index_col=0,keep_default_na=False)
        assert r.index.is_unique and r.index.equals(c.index) and set(r.columns)==set(c.columns)==set(ids)
        r=r[ids];c=c[ids]
        assert np.isfinite(r.values).all() and np.isfinite(c.values).all() and (r.values>=0).all() and (c.values>=0).all()
        assert (r.gt(0).values==c.gt(0).values).all()
        freq=r.gt(0).sum(1);total=c.sum(1)
        keep=(freq>=26)&(total>=10)&(np.ptp(np.log1p(r.to_numpy()),axis=1)>0)
        assert keep.sum()==(7802 if db=='KO' else 7190)
        z=np.log2(1+r.loc[keep].T.to_numpy())
        z-=z.mean(1,keepdims=True)
        z=z.reshape(17,3,-1)
        x=z.mean(1)
        score,n,ps=omnibus(x,w,wn)
        df=pd.DataFrame({'id':r.index[keep],'n_muestras':freq.loc[keep].values,'total_fraccional':total.loc[keep].values,'Q':score,'extremos':n,'p':ps,'q_BH':adjust(ps,'bh')})
        centers=w.mean(0)@x
        depth=np.einsum("sr,rdk->sdk",w.mean(0),z)
        for i,s in enumerate(S):
            df['dCLR2_'+s]=contrast(centers)[i]
            df['maximo_n_profundidades_'+s]=(depth.argmax(0)==i).sum(0)
            df['maximo_n_estadios_'+s]=((w@x).argmax(1)==i).sum(0)
        save(df.sort_values(['p','Q'],ascending=[True,False]),'09_'+db+'_exploracion.csv')
        if db=='KO':
            ref=panes.KO.str.split(';')
            valid=list(ref[ref.apply(lambda v:set(v)<=set(r.index[keep]))].index)
            grouped=np.stack([z[:,:,[r.index[keep].get_loc(k) for k in ref[p]]].mean(2) for p in valid],axis=-1)
            t=w.mean(0)@grouped.mean(1);h=w.mean(0)@(grouped[:,2]-grouped[:,0])
            save(pd.DataFrame({'panel':valid,**{s:contrast(t)[i] for i,s in enumerate(S)},**{'cambio_'+s:h[i] for i,s in enumerate(S)}}),'10_paneles_CLR2.csv')
    (out/'huellas.json').write_text(json.dumps(files,indent=2)+'\n')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ['inputs','a38','out']:parser.add_argument('--'+arg,type=Path,required=True)
    a=parser.parse_args()
    main(a.inputs,a.a38,a.out)
