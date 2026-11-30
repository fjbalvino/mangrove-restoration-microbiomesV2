"""Community quantities computed from sample matrices and the paired design."""
import sys as _sys
from pathlib import Path as _Path
_repo = next(p for p in _Path(__file__).resolve().parents if (p/'workflow/lib').is_dir())
_sys.path[:0] = [str(_repo/'workflow/lib')] + [str(p) for p in (_repo/'workflow').iterdir() if p.is_dir()]
import itertools
import sys
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist,squareform
from scipy.special import entr
from study_io import LIB, SITES, STAGES, matrix, write, composition_mask

sys.path.insert(0,str(LIB))
from beta import coordinates,test_depth
from panorama import compare


def holm(p):
    p=np.asarray(p,float);order=np.argsort(p,kind='stable');out=np.empty(len(p))
    out[order]=np.minimum(1,np.maximum.accumulate(p[order]*np.arange(len(p),0,-1)))
    return out


def reference_contrasts(dist,meta):
    profiles=meta.iloc[::3];nr=profiles[profiles.restoration4.ne('Conserved')]
    options=[];observed=np.zeros(len(nr))
    for site in SITES:
        idx=np.flatnonzero(nr.locality.eq(site));labels=[STAGES.index(x) for x in nr.iloc[idx].restoration4]
        def weights(l):return np.array([(.5 if x in [2,3] else -.5)/list(l).count(x)/3 for x in l])
        observed[idx]=weights(labels)
        options.append((idx,np.array([weights(z) for z in sorted(set(itertools.permutations(labels)))])))
    w=np.zeros((np.prod([len(z[1]) for z in options]),len(nr)))
    for i,comb in enumerate(itertools.product(*[range(len(z[1])) for z in options])):
        for (idx,a),j in zip(options,comb):w[i,idx]=a[j]
    records=[]
    for layer,g in dist.groupby('matriz',sort=False):
        wide=g.merge(meta.reset_index()[['sample_id','profile_id']],left_on='muestra',right_on='sample_id',validate='one_to_one').pivot(index='profile_id',columns='cm',values='distancia').loc[nr.profile_id,[5,20,40]]
        y=wide.to_numpy();obs=observed@y;sims=w@y
        for name,effect,sim in [('depth40',obs[2],sims[:,2]),('depth40_minus_shallow',obs[2]-obs[:2].mean(),sims[:,2]-sims[:,:2].mean(axis=1))]:
            records.append(dict(layer=layer,contrast=name,effect=effect,p=float((np.abs(sim)>=abs(effect)-1e-10).mean()),assignments=len(w)))
    return pd.DataFrame(records)


def calculate(paths,meta,env,out):
    # Preserve the original order of plot labels before drawing permutations.
    meta=meta.sort_values(['locality','lat_block','depth_cm'])
    matrices={'Taxonomía':matrix(paths['taxonomy'],meta.index)};complete={};counts={}
    for layer in ['KO','PFAM']:
        complete[layer]=matrix(paths['functional']/f'matrices/{layer}_complete_RPK.tsv',meta.index)
        counts[layer]=matrix(paths['functional']/f'matrices/{layer}_complete_counts.tsv',meta.index).loc[complete[layer].index]
        r,c=complete[layer],counts[layer]
        mask=composition_mask(r,c)
        matrices[layer]=r.loc[mask]
        write(pd.DataFrame(dict(feature=r.index,retained=mask.to_numpy(),prevalence=r.gt(0).sum(axis=1).to_numpy(),total_fragments=c.sum(axis=1).to_numpy())),out/f'composition_filter_{layer}.tsv')
    beta=[];depth=[];dist=[];coords=[]
    for layer,a in matrices.items():
        scores,fractions=coordinates(a)
        # Deterministic display orientation; distances and tests are invariant.
        signs=np.sign(scores[np.abs(scores).argmax(axis=0),np.arange(scores.shape[1])]);scores*=signs
        coords.append(pd.DataFrame(dict(layer='Taxonomy' if layer=='Taxonomía' else layer,sample_id=meta.index,PCo1=scores[:,0],PCo2=scores[:,1],fraction_PCo1=fractions[0],fraction_PCo2=fractions[1])))
        for factor,label in [('locality','Sitio'),('restoration4','Condición'),('depth_cm','Profundidad')]:
            r,p=compare(scores,meta,factor,np.random.default_rng(20261118))
            beta.append(dict(matriz=layer,factor=label,R2_parcial=r,p=p))
        dm=squareform(pdist(scores))
        for site in SITES:
            local=meta[meta.locality.eq(site)];positions=meta.index.get_indexer(local.index)
            depth.append([layer,site,*test_depth(scores[positions].reshape(-1,3,scores.shape[1]))])
            ref=local[local.restoration4.eq('Conserved')].reset_index().set_index('depth_cm').sample_id
            if len(ref)!=3 or not ref.index.is_unique:raise ValueError('Expected one conserved profile per locality')
            for sid,row in local.iterrows():
                rid=ref[row.depth_cm];dist.append([layer,site,row.lat_block,row.restoration4,row.depth_cm,sid,rid,dm[meta.index.get_loc(sid),meta.index.get_loc(rid)]])
    b=pd.DataFrame(beta);b['p_Holm']=holm(b.p);write(b,out/'beta_panorama.tsv')
    d=pd.DataFrame(depth,columns=['matriz','sitio','parcelas','permutaciones','pseudo_F','R2_parcial','p','disp_5','disp_20','disp_40']);d['p_Holm']=holm(d.p);write(d,out/'beta_profundidad.tsv')
    dist=pd.DataFrame(dist,columns=['matriz','sitio','parcela','estadio','cm','muestra','conservado','distancia']);write(dist,out/'beta_distancias.tsv')
    write(pd.concat(coords,ignore_index=True),out/'ordination_coordinates.tsv')
    write(reference_contrasts(dist,meta),out/'global_reference_contrasts.tsv')
    # Fixed conserved-reference cores, from complete matrices, distinct from filtering.
    coverage=[];summary=[]
    for layer,a in complete.items():
        pos=a.div(a.sum()).ge(.0001);core=pos.loc[:,meta.index[meta.restoration4.eq('Conserved')]].all(axis=1)
        cov=100*pos.loc[core].mean(axis=0)
        z=cov.rename('coverage').to_frame().join(meta[['locality','restoration4','profile_id','depth_cm']]);z['layer']=layer;z['core_size']=int(core.sum())
        coverage.append(z.reset_index())
        write(pd.DataFrame(dict(feature=a.index,reference_core=core.to_numpy(),all_sample_core=pos.all(axis=1).to_numpy())),out/f'core_membership_{layer}.tsv')
        sm=z.groupby(['locality','restoration4','profile_id']).coverage.mean().groupby(['locality','restoration4']).mean().rename(layer)
        summary.append(sm)
    write(pd.concat(coverage),out/'functional_core_coverage.tsv')
    write(pd.concat(summary,axis=1).reset_index(),out/'functional_core_plot_mean_summary.tsv')
    # Hill q1 uses unfiltered layers, without rarefaction.
    h=meta[['locality','lat_block','restoration4','depth_cm']].copy();tests=[]
    for layer,a in {'Taxonomía':matrices['Taxonomía'],**complete}.items():
        x=a.to_numpy();h[layer]=np.exp(entr(x/x.sum(axis=0)).sum(axis=0))
        for site in SITES:
            local=h[h.locality.eq(site)];arr=local.pivot(index='lat_block',columns='depth_cm',values=layer)[[5,20,40]].to_numpy();n=len(arr);z=arr-arr.mean(axis=1,keepdims=True)
            obs=n*np.square(z.mean(axis=0)).sum();pp=np.array(list(itertools.permutations(range(3))))
            orders=np.array(list(itertools.product(range(6),repeat=n)));permuted=z[:,pp]
            sim=n*np.square(permuted[np.arange(n),orders].mean(axis=1)).sum(axis=1)
            tests.append([site,layer,*np.median(arr,axis=0),obs/np.square(z).sum(),np.mean(sim>=obs-max(1e-10,obs*1e-12))])
    ht=pd.DataFrame(tests,columns=['Sitio','Matriz','5','20','40','R2','p']);ht['Holm']=holm(ht.p)
    write(h,out/'hill_sample_values.tsv',index=True);write(ht,out/'hill_depth_tests.tsv')
    # Partial chemistry association: remove plot and then common depth effects.
    records=[]
    def center(x):
        z=x.reshape(-1,3,x.shape[-1]);return (z-z.mean(axis=1,keepdims=True)).reshape(x.shape)
    def remove_depth(x):
        z=x.reshape(-1,3,x.shape[-1]);return (z-z.mean(axis=0)).reshape(x.shape)
    def fit(x,y):return x@np.linalg.lstsq(x,y,rcond=None)[0]
    def norm(x):return np.square(x).sum()
    for layer,a in matrices.items():
        clr=np.log1p(a.T.to_numpy());clr-=clr.mean(axis=1,keepdims=True)
        for site in SITES:
            local=meta[meta.locality.eq(site)];g=env.loc[local.index];x=g[['salinity','redox','phosphate']].to_numpy().copy();x[:,2]=np.arcsinh(x[:,2]/.51);x=center(x);x/=x.std(axis=0)
            y=center(clr[meta.index.get_indexer(local.index)]);u,s,_=np.linalg.svd(y,full_matrices=False);y=u*s
            total=norm(y);r2=norm(fit(x,y))/total;gain=r2-norm(fit(x[:,:2],y))/total
            xx,yy=remove_depth(x),remove_depth(y);obs=norm(fit(xx,yy));n=len(x)//3
            proj=np.linalg.qr(xx)[0]
            sims=np.array([norm(proj.T@yy.reshape(n,3,-1)[list(order)].reshape(yy.shape)) for order in itertools.permutations(range(n))])
            records.append([layer,site,r2,gain,obs/norm(yy),np.mean(sims>=obs-1e-9*total)])
    chemistry=pd.DataFrame(records,columns=['matriz','localidad','r2','aporte_P','r2_sin_profundidad','p']);chemistry['pHolm']=holm(chemistry.p)
    write(chemistry,out/'chemical_covariation_summary.tsv')
    return matrices
