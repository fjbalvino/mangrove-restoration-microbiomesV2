"""Check sample IDs, pairing and the numerical files required by the study."""
from pathlib import Path
import numpy as np
import pandas as pd
from study_io import cohort, matrix, write

def calculate(paths,out):
    m=cohort(paths['metadata'])
    tax=matrix(paths['taxonomy'],m.index)
    if not tax.sum().gt(0).all():raise ValueError('Empty taxonomic sample')
    for layer in ['KO','PFAM']:
        r=matrix(paths['functional']/f'matrices/{layer}_complete_RPK.tsv',m.index)
        c=matrix(paths['functional']/f'matrices/{layer}_complete_counts.tsv',m.index)
        if not r.index.equals(c.index):raise ValueError('RPK/count feature identities differ')
    required=[paths['indices']/n for n in ['HI_CLR.csv','HI_design.csv','MHI_calibration.csv']]
    required += [paths['genes']/'samples'/sid/'counts.tsv.gz' for sid in m.index]
    required += [paths['genes']/'annotations.tsv.gz']
    for file in required:
        if not file.is_file() or file.stat().st_size==0:raise FileNotFoundError(file)
    design=m.copy();design['plot']=design.profile_id
    write(design.reset_index(),out/'sample_design.tsv')
    return m
