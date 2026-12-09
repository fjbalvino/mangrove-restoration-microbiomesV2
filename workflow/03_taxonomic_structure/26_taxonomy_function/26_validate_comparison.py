#!/usr/bin/env python3
"""Independent numerical validation using NumPy/SciPy; does not fit vegan models."""
from pathlib import Path
import argparse, hashlib, json
import numpy as np
import pandas as pd
from scipy.stats import t

STAGES=['Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved']
SITES=['Carmen','Cozumel','Tuxpan']
INPUT_HASHES={'KO_complete_RPK.tsv':'40ffa464ac84e97955c39f268e461dfe81b237feb29d9b3e302c5762564ed408','KO_complete_counts.tsv':'5eb8b36e3f4c31454289061277380eda465e4d09f382006499e6848a53b19b0b','PFAM_complete_RPK.tsv':'e6edbbb3203541792f0d6f766b9c100226adf01ff1dfe836400b8580fa59af32','PFAM_complete_counts.tsv':'8acfaa83798ca7662c2f73fb10618d7f77ab3e6fc3855443fc7ff283133ac538'}
def design(m, terms):
    v=[np.ones(len(m))]
    for term in terms:
        if term=='ECI_PC1' or term=='log10_filtered_pairs':v.append(m[term].to_numpy(float))
        else:
            levels={'restoration4':STAGES,'locality':SITES,'depth_cm':[5,20,40]}[term]
            v.extend((m[term].to_numpy()==k).astype(float) for k in levels[1:])
    return np.array(v).T
def proj(x):
    assert np.linalg.matrix_rank(x)==x.shape[1]
    q=np.linalg.qr(x,mode='reduced')[0];return q@q.T
def bh(p):
    p=np.asarray(p);o=np.argsort(p);q=np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1];r=q.copy();r[o]=np.minimum(q,1);return r
def main():
    ap=argparse.ArgumentParser();ap.add_argument('taxonomy');ap.add_argument('metadata');ap.add_argument('functional');ap.add_argument('out');a=ap.parse_args();out=Path(a.out)
    checks=[]
    def check(name,ok,detail=None):
        checks.append(dict(check=name,passed=bool(ok),detail=detail))
        if not ok:raise AssertionError(name)
    def near(name,x,y,tol=1e-7):
        delta=float(np.max(np.abs(np.asarray(x)-np.asarray(y))));check(name,delta<tol,delta)
    check('canonical metadata SHA256',hashlib.sha256(Path(a.metadata).read_bytes()).hexdigest()=='6658f8cff1358cd5e7d2842a5d6a9a0d52cb9cd7ce36e3beebe92f063ebc9b43')
    check('Kaiju input SHA256',hashlib.sha256(Path(a.taxonomy).read_bytes()).hexdigest()=='e1f04537c14ca34ba6aa0f21d18c98664b6172556d58a63b497781674abef409')
    for fn,h in INPUT_HASHES.items():check(fn+' SHA256',hashlib.sha256((Path(a.functional)/fn).read_bytes()).hexdigest()==h)
    m=pd.read_csv(out/'metadata_analysis.csv');orig=pd.read_csv(a.metadata).set_index('sample_id').loc[m.sample_id]
    near('canonical ECI matching',m.ECI_PC1,orig.ECI_PC1,1e-12)
    check('51 samples 17 complete profiles',len(m)==51 and m.sample_id.nunique()==51 and m.groupby('profile_id').depth_cm.apply(lambda x:set(x)=={5,20,40}).all())
    pm=m.drop_duplicates('profile_id');pa=pd.read_csv(out/'permutations/alpha_profiles.csv').to_numpy(int)-1
    pb=pd.read_csv(out/'permutations/composition_horizons.csv').to_numpy(int)-1
    for name,p,md in [('alpha',pa,pm),('composition',pb,m)]:
        check(name+' valid unique nonidentity permutations',len(p)==9999 and len(np.unique(p,axis=0))==9999 and np.all(np.sort(p,axis=1)==np.arange(len(md))) and not np.any(np.all(p==np.arange(len(md)),axis=1)))
        check(name+' locality retained',np.all(md.locality.to_numpy()[p]==md.locality.to_numpy()))
    check('whole-profile depth matching',np.all(m.depth_cm.to_numpy()[pb]==m.depth_cm.to_numpy()))
    for dep in [5,20,40]:
        md=m[m.depth_cm==dep]
        for block in ['locality','restoration4']:
            pp=pd.read_csv(out/f'permutations/depth{dep}_within_{block}.csv').to_numpy(int)-1
            check(f'depth {dep} {block} valid unique nonidentity permutations',len(pp)==99999 and len(np.unique(pp,axis=0))==99999 and np.all(np.sort(pp,axis=1)==np.arange(17)) and not np.any(np.all(pp==np.arange(17),axis=1)))
    for _,g in m.groupby('profile_id',sort=False):check('whole-profile intact '+g.profile_id.iloc[0],np.all(np.ptp(np.array(pd.Categorical(m.profile_id).codes)[pb[:,g.index]],axis=1)==0))
    matrices={};tax=pd.read_csv(a.taxonomy,sep='\t',index_col=0)[m.sample_id].T
    matrices['Taxonomy']=(tax.to_numpy(float),tax.to_numpy(float))
    for layer in ['KO','PFAM']:
        r=pd.read_csv(Path(a.functional)/f'{layer}_complete_RPK.tsv',sep='\t',index_col=0)[m.sample_id]
        c=pd.read_csv(Path(a.functional)/f'{layer}_complete_counts.tsv',sep='\t',index_col=0)[m.sample_id]
        check(layer+' matching feature identities',r.index.equals(c.index))
        keep=((r>0).sum(axis=1)>=26)&(c.sum(axis=1)>=10)&(np.ptp(np.log1p(r),axis=1)>0)
        audit=pd.read_csv(out/f'{layer}_filter_audit.csv');check(layer+' exact filter identities',np.array_equal(keep.to_numpy(),audit.composition_retained.to_numpy()))
        matrices[layer]=(r.loc[r.sum(axis=1)>0].to_numpy(float).T,r.loc[keep].to_numpy(float).T)
    ht=pd.read_csv(out/'hill_tests.csv');em=pd.read_csv(out/'hill_adjusted_means.csv');bt=pd.read_csv(out/'composition_tests.csv');vt=pd.read_csv(out/'partition_tests.csv')
    for layer,(complete,comp) in matrices.items():
        pr=complete/complete.sum(axis=1,keepdims=True);lp=np.zeros_like(pr);np.log(pr,out=lp,where=pr>0)
        vals=np.c_[(complete>0).sum(axis=1),np.exp(-(pr*lp).sum(axis=1)),1/(pr**2).sum(axis=1)]
        sample=pd.read_csv(out/f'{layer}_hill_samples.csv');near(layer+' all Hill values',vals,sample.iloc[:,2:5])
        hp=pd.read_csv(out/f'{layer}_hill_profiles.csv')
        for j,metric in enumerate(['q0_richness','q1_exp_shannon','q2_inverse_simpson']):
            yy=pd.DataFrame({'profile_id':m.profile_id,'value':vals[:,j]}).groupby('profile_id').value.mean().loc[hp.profile_id].to_numpy();near(layer+metric+' profile means',yy,hp[metric])
            for role in ['primary','filtered_pairs_adjustment']:
                terms=['locality']+(['log10_filtered_pairs'] if role!='primary' else [])
                xr=design(hp,terms);xf=design(hp,terms+['restoration4']);hr=proj(xr);hf=proj(xf)
                rr=np.eye(17)-hr;rf=np.eye(17)-hf;dfnum=xf.shape[1]-xr.shape[1];dfden=17-xf.shape[1]
                def fs(Y):
                    sr=np.sum((Y@rr)**2,axis=-1);sf=np.sum((Y@rf)**2,axis=-1);return ((sr-sf)/dfnum)/(sf/dfden)
                f=fs(yy);res=rr@yy;null=fs((hr@yy)[None,:]+res[pa])
                rec=ht[(ht.layer==layer)&(ht.response==metric)&(ht.role==role)].iloc[0]
                near(layer+metric+role+' F',f,rec.F);near(layer+metric+role+' P',(1+sum(null>=f-1e-10))/10000,rec.p_value,1e-10)
            xf=design(hp,['locality','restoration4']);coef=np.linalg.lstsq(xf,yy,rcond=None)[0];cov=np.linalg.inv(xf.T@xf)*sum((yy-xf@coef)**2)/(17-xf.shape[1])
            grid=pd.DataFrame([(s,k) for s in SITES for k in STAGES],columns=['locality','restoration4']);dg=design(grid,['locality','restoration4'])
            for stage in STAGES:
                v=dg[grid.restoration4==stage].mean(axis=0);estimate=v@coef;se=np.sqrt(v@cov@v);ci=t.ppf(.975,10)*se
                rec=em[(em.layer==layer)&(em.response==metric)&(em.restoration4==stage)].iloc[0]
                near(layer+metric+stage+' EMM and CI',[estimate,estimate-ci,estimate+ci],[rec.estimate,rec.conf_low,rec.conf_high])
        z=np.log1p(comp);z-=z.mean(axis=1,keepdims=True);zc=z-z.mean(axis=0);g=zc@zc.T
        eig=np.linalg.eigvalsh(g)[::-1];eig=eig[eig>max(eig)*1e-12];saved=pd.read_csv(out/f'{layer}_pcoa_eigenvalues.csv');near(layer+' PCoA eigenvalues',eig,saved.eigenvalue,1e-6)
        scores=pd.read_csv(out/f'{layer}_pcoa.csv');coords=scores[['PCoA1','PCoA2']].to_numpy();near(layer+' PCoA coordinate variance',(coords**2).sum(axis=0),eig[:2],1e-6)
        xr=design(m,['locality','depth_cm']);xf=design(m,['locality','depth_cm','restoration4']);sser=np.sum(((np.eye(51)-proj(xr))@zc)**2);ssef=np.sum(((np.eye(51)-proj(xf))@zc)**2);sst=np.sum(zc**2)
        rec=bt[bt.layer==layer].iloc[0];near(layer+' composition F/R2',[(sser-ssef)/4/(ssef/42),(sser-ssef)/sst],[rec.F,rec.R2_total])
        null=pd.read_csv(out/f'permutations/composition_null_{layer}.csv').F;near(layer+' composition P from null',(1+sum(null>=rec.F-np.sqrt(np.finfo(float).eps)))/10000,rec.p_value,1e-12)
        for dep in [5,20,40]:
            md=m[m.depth_cm==dep];yy=z[m.depth_cm==dep];yy-=yy.mean(axis=0);sst=np.sum(yy**2);xf=design(md,['restoration4','ECI_PC1','locality']);ssef=np.sum(((np.eye(17)-proj(xf))@yy)**2)
            for term in ['restoration4','ECI_PC1','locality']:
                terms=[x for x in ['restoration4','ECI_PC1','locality'] if x!=term];xr=design(md,terms);sser=np.sum(((np.eye(17)-proj(xr))@yy)**2)
                adj=(sser/(17-xr.shape[1])-ssef/(17-xf.shape[1]))/(sst/16);f=(sser-ssef)/(xf.shape[1]-xr.shape[1])/(ssef/9)
                rec=vt[(vt.layer==layer)&(vt.depth_cm==dep)&(vt.component==term)].iloc[0]
                near(layer+str(dep)+term+' unique fraction/F',[adj,f],[rec.unique_adjusted_R2,rec.F])
                null=pd.read_csv(out/f'permutations/partition_null_{layer}_{dep}_{term}.csv').F
                near(layer+str(dep)+term+' P from null',(1+sum(null>=f-np.sqrt(np.finfo(float).eps)))/(len(null)+1),rec.p_value,1e-12)
                block='restoration4' if term=='locality' else 'locality';p=pd.read_csv(out/f'permutations/depth{dep}_within_{block}.csv').to_numpy(int)-1
                check(layer+str(dep)+term+' permutation blocks',np.all(md[block].to_numpy()[p]==md[block].to_numpy()))
    for name,tab in [('alpha',ht[ht.role=='primary']),('composition',bt),('partition',vt)]:
        primary=tab[tab.layer.isin(['Taxonomy','KO'])];near(name+' joint BH',bh(primary.p_value),primary.q_BH_primary,1e-12)
    report={'passed':all(x['passed'] for x in checks),'n_checks':len(checks),'checks':checks}
    (out/'independent_validation.json').write_text(json.dumps(report,indent=2));print(json.dumps({'passed':report['passed'],'n_checks':len(checks)}))
if __name__=='__main__':main()
