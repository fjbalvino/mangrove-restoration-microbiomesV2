"""Construct environmental PCA axes, MHI and HI from numerical calibration data."""
import sys as _sys
from pathlib import Path as _Path
_repo = next(p for p in _Path(__file__).resolve().parents if (p/'workflow/lib').is_dir())
_sys.path[:0] = [str(_repo/'workflow/lib')] + [str(p) for p in (_repo/'workflow').iterdir() if p.is_dir()]
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from study_io import write, dump

BLOCKS = {
 'vegetation_landscape': ['shdi','ndvi_p50','ndvi_sd'],
 'water_inundation': ['ndwi_p50','ndwi_sd','mndwi_p50','mndwi_sd','water_prop_mndwi'],
 'moisture_stress': ['ndmi_p50','ndmi_sd'],
 'physicochemical': ['temperature_c','salinity_ups','ph','redox_shallow_mv'],
 'nutrients_redox': ['n_no2_umol_l','n_no3_umol_l','n_nh3_mg_l_campo','n_nh4plus_umol_l','p_po4_3_umol_l','s_2_umol'],
}
# Orient signs using named environmental variables, never previous PCA scores.
ANCHORS = {'vegetation_landscape':('shdi',1), 'water_inundation':('water_prop_mndwi',-1),
           'moisture_stress':('ndmi_p50',1), 'physicochemical':('salinity_ups',1),
           'nutrients_redox':('s_2_umol',1)}
VARIABLES = [v for block in BLOCKS.values() for v in block]

def pca(frame, columns, anchor=None):
    x=frame[columns].apply(pd.to_numeric)
    x=x.loc[:,x.isna().mean().le(.2)&x.count().ge(5)&x.std().gt(0)]
    x=x.fillna(x.median()); x=(x-x.mean())/x.std(ddof=1)
    u,s,vt=np.linalg.svd(x.to_numpy(),full_matrices=False)
    signs=np.sign(vt[np.arange(len(vt)),np.abs(vt).argmax(axis=1)])
    signs[signs==0]=1
    if anchor:
        variable,direction=anchor
        signs[0]=direction*np.sign(vt[0,x.columns.get_loc(variable)])
    return u*s*signs,vt.T*signs,s*s/(s*s).sum(),x.columns

def environmental_mhi(calibration):
    result=[];parameters=[]
    for locality,g in calibration.groupby('locality',sort=True):
        x=g[VARIABLES].to_numpy(float)
        if not np.isfinite(x).all(): raise ValueError('Nonfinite MHI calibration data')
        median=np.median(x,axis=0); mad=np.median(np.abs(x-median),axis=0)
        if (mad<=0).any(): raise ValueError('MHI calibration contains a zero MAD')
        z=(x-median)/mad; ref=g.restoration4.eq('Conserved').to_numpy()
        if not ref.any(): raise ValueError('MHI requires a local conserved reference')
        centroid=z[ref].mean(axis=0); distance=np.linalg.norm(z-centroid,axis=1)
        if np.ptp(distance)<=0: raise ValueError('MHI calibration distance range is zero')
        result.append(pd.DataFrame({'MHI_local_raw':-distance,
                         'MHI_local':1-2*(distance-distance.min())/np.ptp(distance)},index=g.index))
        parameters.extend(dict(locality=locality,variable=v,median=med,MAD=scale,
                               conserved_centroid=center,distance_min=distance.min(),distance_max=distance.max())
                          for v,med,scale,center in zip(VARIABLES,median,mad,centroid))
    return pd.concat(result),pd.DataFrame(parameters)

def taxonomic_hi(clr, metadata):
    x=clr.loc[:,metadata.index].T.to_numpy(float)
    if not np.isfinite(x).all(): raise ValueError('HI calibration contains nonfinite values')
    design=np.column_stack([np.ones(len(metadata)),pd.get_dummies(metadata.locality,drop_first=True).to_numpy(float),
                            pd.get_dummies(metadata.depth_cm,drop_first=True).to_numpy(float)])
    q=np.linalg.qr(design,mode='reduced')[0]; residual=x-q@(q.T@x)
    u,s,vt=np.linalg.svd(residual-residual.mean(axis=0),full_matrices=False)
    score=u[:,0]*s[0]
    if np.median(score[metadata.collapsed_stage.eq('Preserved')])<np.median(score[metadata.collapsed_stage.eq('Degraded')]):
        score=-score;vt[0]=-vt[0]
    return pd.Series(score,index=metadata.index,name='HI'),pd.Series(vt[0],index=clr.index,name='loading'),s[0]**2/(s*s).sum()

def calculate(paths, out):
    m=pd.read_csv(paths['metadata']).set_index('sample_id',verify_integrity=True)
    # Remove supplied derived columns so none can determine a recalculated score.
    derived=[c for c in m if c.startswith(('ECI_','env_global_','MHI','RBMA')) or c=='HI' or any(c.startswith(k+'_PC') or c.startswith(k+'_pc') for k in BLOCKS)]
    m=m.drop(columns=derived); loadings=[]
    for block,cols in BLOCKS.items():
        score,rotation,fraction,variables=pca(m,cols,ANCHORS[block])
        for i in range(min(2,score.shape[1])): m[f'{block}_PC{i+1}']=score[:,i]
        loadings.extend(dict(axis=block+'_PC1',variable=v,loading=x,fraction_PC1=fraction[0]) for v,x in zip(variables,rotation[:,0]))
    score,rotation,fraction,variables=pca(m,[v for v in VARIABLES if v!='shdi'])
    for i in range(3):m[f'ECI_PC{i+1}']=score[:,i]
    write(pd.DataFrame(rotation,index=variables,columns=[f'PC{i+1}' for i in range(rotation.shape[1])]),out/'ECI_loadings.tsv',index=True)
    cal=pd.read_csv(paths['indices']/'MHI_calibration.csv').set_index('sample_id',verify_integrity=True)
    write(cal[['locality','restoration4','depth_cm','lat_block']],out/'MHI_calibration_design.tsv',index=True)
    mhi,parameters=environmental_mhi(cal)
    m['MHI_local']=mhi.loc[m.index,'MHI_local']
    write(mhi,out/'MHI_calibration_scores.tsv',index=True);write(parameters,out/'MHI_calibration_parameters.tsv')
    hi_meta=pd.read_csv(paths['indices']/'HI_design.csv').set_index('sample_id',verify_integrity=True)
    hi_clr=pd.read_csv(paths['indices']/'HI_CLR.csv',index_col=0)
    hi,weights,variance=taxonomic_hi(hi_clr,hi_meta)
    m['HI']=hi.loc[m.index];m['RBMA1']=m.HI
    write(hi.to_frame(),out/'HI_scores.tsv',index=True);write(weights.to_frame(),out/'HI_loadings.tsv',index=True)
    dump(dict(HI_PC1_variance_fraction=float(variance),MHI_calibration_n=len(cal),analysis_n=len(m)),out/'index_definition.json')
    write(pd.DataFrame(loadings),out/'environment_axes_definition.tsv')
    m.reset_index().to_csv(out/'metadata.csv',index=False)
    return out/'metadata.csv'
