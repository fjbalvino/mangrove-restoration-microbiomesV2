"""Scientific and provenance failure cases, using synthetic inputs only."""
import json
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'code'))
from study_io import cohort, matrix, extract, dump, sha256, verify_generated, OLD, ECO
from calculate_panel import bounds
from calculate_genes import bh
from calculate_community import holm
sys.path.insert(0, str(OLD / '09_environment_enrichment'))
import rule_logic


class NumericalContracts(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def metadata(self):
        rows = []
        # Suffixes deliberately differ from depth order: identity is metadata-defined.
        for i in range(17):
            for suffix, depth in [(3, 5), (1, 20), (2, 40)]:
                rows.append(dict(sample_id=f'P{i}_{suffix}', depth_cm=depth,
                                 locality='Carmen', restoration4='Conserved', lat_block=i))
        return pd.DataFrame(rows)

    def test_pairing_uses_depth_not_filename_suffix(self):
        path = self.root / 'metadata.csv'
        self.metadata().sample(frac=1, random_state=1).to_csv(path, index=False)
        m = cohort(path)
        self.assertEqual(m.loc['P0_3', 'depth_cm'], 5)
        self.assertTrue(m.groupby('profile_id').depth_cm.apply(list).map(lambda x: x == [5, 20, 40]).all())

    def test_missing_horizon_stops_before_analysis(self):
        m = self.metadata(); m.loc[0, 'depth_cm'] = 20
        path = self.root / 'metadata.csv'; m.to_csv(path, index=False)
        with self.assertRaisesRegex(ValueError, 'complete paired'): cohort(path)

    def test_matrix_identifiers_are_checked_before_reordering(self):
        path = self.root / 'matrix.tsv'
        pd.DataFrame([[1, 2]], index=['K00001'], columns=['B', 'A']).to_csv(path, sep='\t')
        self.assertEqual(matrix(path, ['A', 'B']).iloc[0].tolist(), [2, 1])
        with self.assertRaisesRegex(ValueError, 'incompatible'): matrix(path, ['A', 'C'])

    def test_nonfinite_and_negative_abundance_are_rejected(self):
        path = self.root / 'matrix.tsv'
        for value in [-1, np.inf, np.nan]:
            pd.DataFrame([[value]], index=['K00001'], columns=['A']).to_csv(path, sep='\t')
            with self.assertRaisesRegex(ValueError, 'Invalid abundances'): matrix(path, ['A'])

    def test_unusable_fit_stays_in_bh_family(self):
        np.testing.assert_allclose(bh([.01, 1]), [.02, 1])

    def test_bh_and_holm_are_different_declared_families(self):
        np.testing.assert_allclose(bh([.01, .04, .03, 1]), [.04, .05333333333333333, .05333333333333333, 1])
        np.testing.assert_allclose(holm([.01, .04, .03, 1]), [.04, .09, .09, 1])

    def test_invalid_p_values_are_rejected(self):
        for p in [[-.1], [1.1], [np.nan]]:
            with self.assertRaises(ValueError): bh(p)

    def test_ambiguous_annotation_remains_an_interval(self):
        frac = pd.DataFrame([[6.]], index=['K00001'], columns=['A'])
        full = pd.DataFrame([[10.]], index=['K00001'], columns=['A'])
        patterns = [dict(status='complete_consensus', labels=['K00001', 'K00002']),
                    dict(status='complete_consensus', labels=['K00001', 'K00002', 'K00003'])]
        lower, upper = bounds(frac, full, ['K00001'], patterns, {'complete_consensus'})
        self.assertAlmostEqual(lower.iloc[0, 0], 2)
        self.assertAlmostEqual(upper.iloc[0, 0], 4)

    def test_missing_component_is_unknown_not_absent(self):
        present = {'K00001': np.array([1], dtype=np.int8)}
        self.assertEqual(rule_logic.evaluate(rule_logic.parse('K00001+K00002'), present, 1)[0], 2)
        self.assertEqual(rule_logic.evaluate(rule_logic.parse('K00001,K00002'), present, 1)[0], 1)

    def test_rule_operator_and_optional_component_suite(self):
        rule_logic.self_tests()

    def test_parent_traversal_archive_is_rejected(self):
        archive = self.root / 'bad.zip'
        with zipfile.ZipFile(archive, 'w') as z: z.writestr('../escape', 'bad')
        with self.assertRaisesRegex(ValueError, 'Unsafe ZIP'): extract(archive, self.root / 'out')
        self.assertFalse((self.root / 'escape').exists())

    def test_changed_calculation_blocks_rendering(self):
        data = self.root / 'source_data'; data.mkdir()
        p = data / 'example.tsv'; p.write_text('value\n1\n')
        dump(dict(status='PASS', schema='computed-figure-data-v1', outputs=[dict(path='source_data/example.tsv', sha256=sha256(p))]), self.root / 'analysis_manifest.json')
        verify_generated(data)
        p.write_text('value\n2\n')
        with self.assertRaisesRegex(ValueError, 'changed'): verify_generated(data)

    def test_incomplete_run_cannot_render(self):
        dump(dict(status='INCOMPLETE', schema='computed-figure-data-v1'), self.root / 'analysis_manifest.json')
        with self.assertRaisesRegex(ValueError, 'completed numerical'): verify_generated(self.root / 'source_data')

    def test_vendored_sources_have_recorded_identity(self):
        for record in json.loads((ROOT / 'config/upstream_sources.json').read_text()):
            expected = record.get('local_sha256', record['sha256'])
            self.assertEqual(sha256(ROOT / record['local_path']), expected, record['local_path'])

    def test_prose_extractors_are_retired(self):
        for name in ['extract_environment_aggregates.py', 'build_documents.py', 'prepare_inputs.py']:
            self.assertFalse((ROOT / 'code' / name).exists())


if __name__ == '__main__':
    unittest.main()
