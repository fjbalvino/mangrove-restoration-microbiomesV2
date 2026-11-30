"""Filter full gene counts, compute the full-catalogue CLR and select variable genes.

Inputs are per-sample counts/RPK and an annotation dictionary. Previously selected
genes, CLR matrices, model fits and manuscript summaries are not read.
"""
import sys as _sys
from pathlib import Path as _Path
_repo = next(p for p in _Path(__file__).resolve().parents if (p/'workflow/lib').is_dir())
_sys.path[:0] = [str(_repo/'workflow/lib')] + [str(p) for p in (_repo/'workflow').iterdir() if p.is_dir()]
import argparse, gzip, csv
from pathlib import Path
import numpy as np
import pandas as pd
from study_io import dump, write

def sample_table(root,sid,columns):
    frame=pd.read_csv(root/'samples'/sid/'counts.tsv.gz',sep='\t',usecols=columns)
    if not frame.gene_numeric_id.is_unique:raise ValueError('Duplicate gene IDs: '+sid)
    values=frame.to_numpy()
    if not np.isfinite(values).all() or (values<0).any():raise ValueError('Invalid count/RPK values: '+sid)
    for column in ['gene_numeric_id','unique_total']:
        if column in frame and not np.equal(frame[column],np.floor(frame[column])).all():
            raise ValueError('Expected integer '+column+': '+sid)
    return frame

def prepare(root,metadata,destination,top=100000):
    destination=Path(destination);destination.mkdir(parents=True,exist_ok=False)
    m=pd.read_csv(metadata)
    m['profile_id']=m.sample_id.str.rsplit('_',n=1).str[0]
    if len(m)!=51 or not m.sample_id.is_unique:raise ValueError('Expected 51 distinct samples')
    m.to_csv(destination/'metadata.csv',index=False)
    cap=1;prev=np.zeros(cap,dtype=np.uint8);total=np.zeros(cap,dtype=np.uint64)
    for j,sid in enumerate(m.sample_id):
        a=sample_table(root,sid,['gene_numeric_id','unique_total'])
        ids=a.gene_numeric_id.to_numpy(dtype=np.int64); counts=a.unique_total.to_numpy(dtype=np.uint64)
        if (counts==0).any():raise ValueError('Sparse gene input includes zero counts')
        if ids.max()>=len(prev):
            pad=int(ids.max())+1-len(prev);prev=np.pad(prev,(0,pad));total=np.pad(total,(0,pad))
        prev[ids]+=1;total[ids]+=counts
        print('Occurrence',j+1,len(m),sid,flush=True)
    keep=(prev>=5)&(total>=10);keep_ids=np.flatnonzero(keep).astype(np.uint32);nkeep=len(keep_ids)
    if nkeep<top:raise ValueError('Fewer eligible genes than the requested selection size')
    sumlog=np.zeros(len(prev));sumlog2=np.zeros(len(prev));cross=np.zeros(len(prev));centers=[];qc=[]
    for j,sid in enumerate(m.sample_id):
        a=sample_table(root,sid,['gene_numeric_id','RPK']);ids=a.gene_numeric_id.to_numpy(dtype=np.int64)
        mask=keep[ids];ids=ids[mask];v=np.log1p(a.RPK.to_numpy()[mask]);center=float(v.sum()/nkeep)
        centers.append(center);sumlog[ids]+=v;sumlog2[ids]+=v*v;cross[ids]+=v*center
        qc.append(dict(sample_id=sid,detected_eligible_genes=len(ids),CLR_center=center,eligible_catalogue_size=nkeep))
        print('CLR centre',j+1,len(m),sid,flush=True)
    centers=np.asarray(centers);n=len(m)
    mean=(sumlog[keep]-centers.sum())/n
    variance=(sumlog2[keep]-2*cross[keep]+np.square(centers).sum()-n*mean**2)/(n-1)
    if not np.isfinite(variance).all() or variance.min() < -1e-12:raise ValueError('Invalid CLR variance')
    threshold=np.partition(variance,-top)[-top]
    above=np.flatnonzero(variance>threshold);ties=np.flatnonzero(variance==threshold)
    candidate=np.r_[above,ties[:top-len(above)]]
    candidate=candidate[np.lexsort((keep_ids[candidate],-variance[candidate]))]
    selected=keep_ids[candidate];lookup=np.full(len(prev),-1,dtype=np.int32);lookup[selected]=np.arange(top)
    raw=np.zeros((top,n));counts=np.zeros((top,n),dtype=np.uint32);both=np.zeros((top,n))
    for j,sid in enumerate(m.sample_id):
        a=sample_table(root,sid,['gene_numeric_id','unique_total','RPK','both_RPK']);pos=lookup[a.gene_numeric_id.to_numpy(dtype=np.int64)];ok=pos>=0
        raw[pos[ok],j]=a.RPK.to_numpy()[ok];counts[pos[ok],j]=a.unique_total.to_numpy()[ok];both[pos[ok],j]=a.both_RPK.to_numpy()[ok]
        print('Selected matrix',j+1,len(m),sid,flush=True)
    clr=np.log1p(raw)-centers[None,:]
    if not np.allclose(clr.var(axis=1,ddof=1),variance[candidate],atol=1e-10):raise ValueError('CLR variance computation inconsistent')
    for name,array in [('selected_RPK',raw),('selected_CLR',clr),('selected_unique_counts',counts),('selected_both_RPK',both),('selected_gene_numeric_ids',selected)]:np.save(destination/(name+'.npy'),array)
    selection=pd.DataFrame(dict(rank=np.arange(1,top+1),gene_numeric_id=selected,variance_clr=variance[candidate],sd_clr=np.sqrt(variance[candidate]),prevalence=prev[selected],total_fragments=total[selected]))
    wanted=set(map(int,selected));annotations=[]
    with gzip.open(root/'annotations.tsv.gz','rt') as f:
        reader=csv.DictReader(f,delimiter='\t')
        for row in reader:
            gid=int(row['gene_numeric_id'])
            if gid in wanted:row['gene_numeric_id']=gid;annotations.append(row)
    annotation=pd.DataFrame(annotations)
    if len(annotation)!=top or not annotation.gene_numeric_id.is_unique:raise ValueError('Annotation dictionary does not uniquely cover selected genes')
    selection=selection.merge(annotation,on='gene_numeric_id',validate='one_to_one',sort=False)
    write(selection,destination/'selected_genes.tsv');write(pd.DataFrame(qc),destination/'sample_centres.tsv')
    dump(dict(samples=n,detected_gene_union=int((prev>0).sum()),filtered_genes=nkeep,selected_genes=top,occurrence_min=5,total_fragments_min=10,pseudocount=1,centre='full_filtered_catalogue'),destination/'preparation.json')
    print('Prepared',nkeep,'eligible genes;',top,'selected',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',type=Path,required=True);p.add_argument('--metadata',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();prepare(a.input,a.metadata,a.out)
