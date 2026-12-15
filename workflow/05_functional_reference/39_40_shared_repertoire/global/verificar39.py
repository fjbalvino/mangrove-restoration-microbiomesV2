"""Independent numerical check using unrestricted profile permutations within stages."""
import argparse
import itertools
from pathlib import Path
import numpy as np
import pandas as pd


def verify(folder,out):
    m = pd.read_csv(folder/'metadata_restauracion_manglares.csv').sort_values(['profile_id','depth_cm'])
    profiles = m.drop_duplicates('profile_id').reset_index(drop=True)
    stage = pd.get_dummies(profiles.restoration4,dtype=float).values
    site = pd.get_dummies(profiles.locality,dtype=float).values
    x = np.column_stack((stage,site[:,1:]))
    assert np.linalg.matrix_rank(x)==7
    q = np.linalg.qr(x)[0]
    project = q[:,5:] @ q[:,5:].T
    blocks = list(profiles.groupby('restoration4').indices.values())
    # Swap all profile IDs, including pair swaps in either duplicated I cell.
    assignments = np.array([sum(row,()) for row in itertools.product(
        *[list(itertools.permutations(g)) for g in blocks])],dtype=np.int8)
    assignments = assignments[:,np.argsort(np.concatenate(blocks))]
    assert assignments.shape == (155520,17)
    output = pd.read_csv(out/'01_global.csv')
    assert len(output) == 4 and not output.duplicated(['capa','respuesta']).any()
    matrices = []
    for row in output.itertuples():
        prefix = row.capa.upper() + '_complete_'
        r,c = [pd.read_csv(folder/(prefix+k+'.tsv'),sep='\t',index_col=0) for k in ['RPK','counts']]
        valid = (r.gt(0).sum(axis=1)>=26) & (c.sum(axis=1)>=10) & np.log1p(r).nunique(axis=1).gt(1)
        assert int(valid.sum()) == row.n_funciones
        y = np.log1p(r.loc[valid,m.sample_id].T.to_numpy())
        y -= y.mean(1)[:,None]
        response = (y[0::3]+y[1::3]+y[2::3])/3 if row.respuesta=='media' else y[2::3]-y[0::3]
        residual = response - q[:,:5] @ (q[:,:5].T@response)
        norm = np.linalg.norm(residual)**2
        gram = residual@residual.T/norm
        matrices.append(gram)
        obs = np.sum(gram*project)
        np.testing.assert_allclose(obs,row.R2_parcial,rtol=1e-10)
        full = np.linalg.norm(response-response.mean(0))**2
        np.testing.assert_allclose(obs*norm/full,row.R2_marginal,rtol=1e-10)
        np.testing.assert_allclose(obs*5/(1-obs),row.pseudo_F,rtol=1e-10)
    # Each response rearrangement is equivalent to permuting projector rows
    # and columns. The set is closed under inversion.
    counts = np.zeros(4,np.int64)
    for at in range(0,len(assignments),2048):
        perm = assignments[at:at+2048]
        pp = project[perm[:,:,None],perm[:,None,:]]
        stats = np.einsum('ijk,ljk->il',pp,np.array(matrices))
        counts += (stats >= output.R2_parcial.to_numpy()-1e-10).sum(0)
    np.testing.assert_array_equal(counts,4*output.extremos)
    np.testing.assert_allclose(counts/len(assignments),output.p,rtol=1e-10)
    for _,frame in output.groupby('respuesta'):
        p = frame.p.values
        np.testing.assert_allclose(frame.p_Holm,np.maximum(p,2*p.min()),rtol=1e-10)
    print('OK. 155520 permutaciones de identidades = 38880 asignaciones de localidad x 4.')
    print('Extremos para las cuatro pruebas:', counts.tolist())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs',required=True,type=Path)
    parser.add_argument('--out',required=True,type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error('Ejecutar sin -O')
    verify(args.inputs,args.out)
