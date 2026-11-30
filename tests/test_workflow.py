"""Independent numerical and data-flow checks using small generated datasets."""
import contextlib
import csv
import gzip
import io
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'workflow/lib')]+[str(p) for p in (ROOT/'workflow').iterdir() if p.is_dir()]
from study_io import matrix,cohort
from prepare_genes import prepare
from prepare_functional import calculate as functional
from build_indices import environmental_mhi,VARIABLES
from gene_results import bh
from community import holm
from beta import coordinates
from scipy.spatial.distance import pdist

class NumericalWorkflow(unittest.TestCase):
    def test_clr_distances_survive_ordination(self):
        a=pd.DataFrame([[0,3,5,7],[2,9,1,4],[11,0,2,1]])
        coords,fraction=coordinates(a)
        clr=np.log1p(a.T.to_numpy());clr-=clr.mean(axis=1,keepdims=True)
        np.testing.assert_allclose(pdist(coords),pdist(clr),atol=1e-12)
        self.assertAlmostEqual(fraction.sum(),1)

    def test_multiple_testing(self):
        p=np.array([.9,.03,.001,1.,.03,.12])
        np.testing.assert_allclose(bh(p),false_discovery_control(p,method='bh'))
        np.testing.assert_allclose(holm([.001,.01,.03,.9]),[.004,.03,.06,.9])

    def test_matrix_alignment_and_invalid_sample_ids(self):
        with tempfile.TemporaryDirectory() as td:
            path=Path(td)/'counts.tsv'
            pd.DataFrame({'B':[1,2],'A':[3,4]},index=['g1','g2']).to_csv(path,sep='\t')
            self.assertEqual(matrix(path,['A','B']).columns.tolist(),['A','B'])
            with self.assertRaises(ValueError):matrix(path,['A','C'])
            pd.DataFrame({'B':[1,2],'A':[3,4]},index=['g1','g1']).to_csv(path,sep='\t')
            with self.assertRaises(ValueError):matrix(path,['A','B'])

    def test_composition_occurrence_filter_is_not_reference_core(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);(root/'matrices').mkdir()
            samples=[f's{i}' for i in range(51)]
            rpk=pd.DataFrame(0.,index=['prevalence25','fragments9','variable26','constant51'],columns=samples)
            rpk.iloc[0,:25]=1;rpk.iloc[1,:26]=1;rpk.iloc[2,:26]=2;rpk.iloc[3,:]=3
            count=rpk.copy();count.iloc[1,:26]=9/26
            for layer in ['KO','PFAM']:
                rpk.to_csv(root/f'matrices/{layer}_complete_RPK.tsv',sep='\t')
                count.to_csv(root/f'matrices/{layer}_complete_counts.tsv',sep='\t')
            functional({'functional':root},pd.DataFrame(index=samples),root/'output')
            got=pd.read_csv(root/'output/KO_composition_RPK.tsv',sep='\t',index_col=0)
            self.assertEqual(got.index.tolist(),['variable26'])

    def test_mhi_uses_calibration_and_is_invariant_to_positive_units(self):
        c=pd.DataFrame({v:np.arange(1.,5.)*(j+1) for j,v in enumerate(VARIABLES)},index=list('abcd'))
        c['locality']='Carmen';c['restoration4']=['Degraded','Early restoration','Advanced restoration','Conserved']
        value,_=environmental_mhi(c)
        np.testing.assert_allclose(value.MHI_local,[-1,-1/3,1/3,1],atol=1e-14)
        scaled=c.copy();scaled[VARIABLES]=scaled[VARIABLES]*1000+7
        scaled_value,_=environmental_mhi(scaled)
        np.testing.assert_allclose(value.MHI_local,scaled_value.MHI_local)

    def test_gene_selection_centres_full_catalogue_including_zeros(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);inp=root/'genes';inp.mkdir()
            samples=[f'P{i//3:02d}_{i%3+1}' for i in range(51)]
            pd.DataFrame({'sample_id':samples}).to_csv(root/'meta.csv',index=False)
            dense=np.zeros((4,51));counts=np.zeros((4,51),dtype=int)
            for j,sid in enumerate(samples):
                counts[:,j]=[10+(j%5),1+j,0 if j%3==0 else 3,2 if j<2 else 0]
                dense[:,j]=counts[:,j]/np.array([2.,3.,4.,5.])
                folder=inp/'samples'/sid;folder.mkdir(parents=True)
                take=counts[:,j]>0
                pd.DataFrame({'gene_numeric_id':np.arange(1,5)[take],'unique_total':counts[take,j],
                              'RPK':dense[take,j],'both_RPK':dense[take,j]/2}).to_csv(folder/'counts.tsv.gz',sep='\t',index=False)
            with gzip.open(inp/'annotations.tsv.gz','wt') as f:
                f.write('gene_numeric_id\thistorical_cluster_id\n')
                for j in range(1,5):f.write(f'{j}\tgene{j}\n')
            with contextlib.redirect_stdout(io.StringIO()):prepare(inp,root/'meta.csv',root/'out',top=2)
            full=np.log1p(dense[:3]);full-=full.mean(axis=0)
            order=np.lexsort((np.arange(1,4),-full.var(axis=1,ddof=1)))[:2]
            np.testing.assert_array_equal(np.load(root/'out/selected_gene_numeric_ids.npy'),order+1)
            np.testing.assert_allclose(np.load(root/'out/selected_CLR.npy'),full[order],atol=1e-14)
            self.assertEqual(json.loads((root/'out/preparation.json').read_text())['filtered_genes'],3)
            self.assertGreater(abs(full[order].mean(axis=0)).max(),.01)

    def test_single_figure_needs_only_its_own_numerical_inputs(self):
        with tempfile.TemporaryDirectory() as td:
            run=Path(td);data=run/'source_data';data.mkdir()
            meta=[];env=[]
            for p in range(17):
                locality=['Carmen','Cozumel','Tuxpan'][min(p//6,2)]
                for d in [5,20,40]:
                    sid=f'P{p}_{d}';meta.append(dict(sample_id=sid,locality=locality))
                    env.append(dict(sample_id=sid,locality=locality,site_id=f'P{p}',depth_cm=d,
                                    salinity=20+p+d/3,pH=7-p/100-d/1000,redox=20-p-d,
                                    ammoniacal_N=1+p+d,phosphate=2+p+d/4,sulfide=3+p+d/2))
            pd.DataFrame(meta).to_csv(data/'sample_design.tsv',sep='\t',index=False)
            pd.DataFrame(env).to_csv(data/'environment_51_plot_depth_means.tsv',sep='\t',index=False)
            result=subprocess.run([sys.executable,str(ROOT/'workflow/08_figures_tables/render_figures.py'),
                '--run',str(run),'--figures','Figure_1_environment'],capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stderr)
            self.assertGreater((run/'figures/Figure_1_environment.png').stat().st_size,10000)
            self.assertEqual(len(list((run/'figures').glob('*.png'))),1)

if __name__=='__main__':unittest.main()
