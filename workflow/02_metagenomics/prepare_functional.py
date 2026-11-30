"""Prepare complete and composition-filtered KO/PFAM count, RPK and CLR matrices."""
import numpy as np
import pandas as pd
from study_io import matrix,write,composition_mask

def calculate(paths,metadata,out):
    out.mkdir(parents=True,exist_ok=True)
    for layer in ['KO','PFAM']:
        rpk=matrix(paths['functional']/f'matrices/{layer}_complete_RPK.tsv',metadata.index)
        counts=matrix(paths['functional']/f'matrices/{layer}_complete_counts.tsv',metadata.index)
        if not rpk.index.equals(counts.index):raise ValueError('Different count/RPK features')
        keep=composition_mask(rpk,counts)
        selected=rpk.loc[keep]
        clr=np.log1p(selected.T);clr=clr.sub(clr.mean(axis=1),axis=0)
        write(rpk,out/f'{layer}_complete_RPK.tsv',index=True)
        write(counts,out/f'{layer}_complete_counts.tsv',index=True)
        write(selected,out/f'{layer}_composition_RPK.tsv',index=True)
        write(clr,out/f'{layer}_composition_CLR.tsv',index=True)
        write(pd.DataFrame(dict(feature=rpk.index,occurrence=rpk.gt(0).sum(axis=1),total_fragments=counts.sum(axis=1),retained=keep)),out/f'{layer}_feature_filter.tsv')
