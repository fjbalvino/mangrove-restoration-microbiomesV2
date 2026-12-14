"""Synthetic tests. No study data or previously computed results are needed."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from tables34 import _check_bh
from trends import (
    DEPTHS,
    SITES,
    STAGES,
    check_inputs,
    clr,
    compositions,
    evaluate,
    local_score,
    restore_family,
    shape,
)


class LocalGradients(unittest.TestCase):
    def test_exact_score(self):
        for stages, expected, extremes in [
            ([0, 1, 2, 3], 24, 2),
            ([0, 1, 2, 2, 3], 60, 1),
            ([0, 1, 2, 3, 4], 120, 2),
            ([0, 1, 2, 2, 3, 4], 360, 2),
        ]:
            codes = np.array(stages)
            y = np.column_stack([codes, -codes, np.ones_like(codes)])
            score, p, cross, alloc = local_score(y, codes, validate=True)
            self.assertEqual(len(alloc), expected)
            np.testing.assert_array_equal(score, [cross, -cross, 0])
            # When only the third of four stages is duplicated and its two
            # responses tie, reversing the order would split the tied pair.
            # Only the observed allocation attains the maximum absolute score.
            np.testing.assert_allclose(p, [extremes / expected, extremes / expected, 1])

    def test_shape(self):
        means = np.array([[0, 1, 1, 0], [1, 1, 1, 2], [1, 0, 1, 1], [2, -1, 1, 0]])
        direction, strict, *_ = shape(means)
        np.testing.assert_array_equal(direction, [1, -1, 0, 0])
        self.assertFalse(strict.any())
        np.testing.assert_array_equal(shape(means - 2.5)[0], direction)

    def test_composition_and_distance(self):
        x = np.array([[5.0, 0.0, 3.0], [0.0, 1.0, 1.0]])
        prop = compositions(x)
        np.testing.assert_allclose(prop.sum(axis=1), 1.0)
        np.testing.assert_allclose(clr(x).mean(axis=1), 0.0, atol=1e-14)
        delta = clr(x)[0] - clr(x)[1]
        pairwise = np.log(prop[0] / prop[1])
        self.assertAlmostEqual(
            delta @ delta, np.sum((pairwise[:, None] - pairwise) ** 2) / (2 * x.shape[1])
        )

    def test_local_reference_and_non_detection(self):
        rows = []
        for site in SITES:
            for depth in DEPTHS:
                for code in [0, 1, 2, 3, 4] if site == "Tuxpan" else [0, 1, 2, 2, 3, 4]:
                    rows.append((site, depth, STAGES[code], len(rows)))
        m = pd.DataFrame(rows, columns=["locality", "depth_cm", "restoration4", "row_index"])
        m["sample_id"] = m.row_index.astype(str)
        m["profile_id"] = m.sample_id
        levels = m.restoration4.map(dict(zip(STAGES, [1, 2, 3, 4, 20]))).to_numpy()
        x = np.column_stack([levels, np.full(len(m), 50), 100 * (levels == 20)])
        y = np.log2(compositions(x))
        ids = np.array([7, 12, 28])
        res, _, obs, _ = evaluate(
            y,
            x,
            m,
            ids,
            ids,
            STAGES[:4],
            x / x.sum(axis=1, keepdims=True),
            reference=True,
            detail=True,
            layer="species",
        )
        self.assertEqual(obs.sample_id.nunique(), 42)
        self.assertNotIn("Conserved", set(obs.stage))
        ref = m.set_index("sample_id").loc[obs.reference_sample_id]
        self.assertTrue(ref.restoration4.eq("Conserved").all())
        for field in ("locality", "depth_cm"):
            np.testing.assert_array_equal(ref[field], obs[field])
        first = res.query("feature_id == 7")
        self.assertTrue((first.direction == 1).all())
        self.assertTrue((first.mean_A < 0).all())
        missing = res.query("feature_id == 28")
        self.assertTrue((missing.p_exact == 1).all())
        self.assertFalse(missing.mean_monotone.any())

    def test_restore_family_before_bh(self):
        rows = [(1, site, depth, 0.025, True) for site in SITES for depth in DEPTHS]
        res = restore_family(
            pd.DataFrame(
                rows, columns=["feature_id", "locality", "depth_cm", "p_exact", "eligible"]
            ),
            [1, 2],
        )
        self.assertEqual(len(res), 18)
        np.testing.assert_allclose(res.loc[res.feature_id == 1, "q_BH_local"], 0.05)
        self.assertTrue(res.loc[res.feature_id == 2, "p_exact"].eq(1).all())

    def test_invalid_adjustment(self):
        tests = pd.DataFrame({"p_exact": [0.1, 0.5, 0.9], "q": [0.3, 0.75, 0.9]})
        _check_bh(tests, "q")
        tests.loc[0, "q"] = 0.1
        with self.assertRaises(AssertionError):
            _check_bh(tests, "q")

    def test_external_input_contract(self):
        with TemporaryDirectory() as folder:
            with self.assertRaises(FileNotFoundError):
                check_inputs(Path(folder), "species")
            for name in ("13_Kaiju_especies_conteos_pares.tsv", "13_taxonomia_especies.tsv"):
                (Path(folder) / name).write_text("invalid")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                check_inputs(Path(folder), "species")


if __name__ == "__main__":
    unittest.main()
