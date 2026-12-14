"""Recalculate transforms, test families, local matching and distance sums."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import trends as mod


def validate(inp: Path, out: Path, layer: str):
    mod.check_inputs(inp, layer)
    name = (
        "29_MAG_counts_95id_90aln.tsv" if layer == "MAG" else "13_Kaiju_especies_conteos_pares.tsv"
    )
    syn = []
    for codes in [
        np.array([0, 1, 2, 2, 3, 4]),
        np.arange(5),
        np.array([0, 1, 2, 2, 3]),
        np.arange(4),
    ]:
        strict = codes + np.arange(len(codes)) * 0.001
        y = np.column_stack([strict, -strict, np.ones(len(codes)), codes])
        S, p, n, alloc = mod.local_score(y, codes, True)
        assert S[0] == n and S[1] == -n and p[2] == 1 and p[0] == p[1] == 2 / len(alloc)
        syn.append(
            {
                "n_profiles": len(codes),
                "n_stages": int(codes.max() + 1),
                "assignments": len(alloc),
                "scores": S.tolist(),
                "p": p.tolist(),
            }
        )
    m = pd.read_csv(out / "metadata_analysis.csv")
    ct = pd.read_csv(inp / name, sep="\t", index_col=0)
    x = ct.loc[:, m.sample_id].T.to_numpy(float)
    ids = ct.index.to_numpy()
    z = mod.clr(x)
    pd.testing.assert_frame_equal(
        m[["sample_id", "profile_id", "locality", "depth_cm", "restoration4"]],
        mod.design(inp)[["sample_id", "profile_id", "locality", "depth_cm", "restoration4"]],
    )
    assert len(m) == 51 and m.profile_id.nunique() == 17
    checks = []
    for variant in ["five_groups", "reference_four_groups"]:
        path = out / variant
        res = pd.read_csv(path / f"{layer}_results.csv.gz")
        obs = pd.read_csv(path / f"{layer}_observations.csv.gz")
        means = pd.read_csv(path / f"{layer}_stage_means.csv.gz")
        cand = pd.read_csv(path / "main_candidates.csv")
        assert len(res) == 9 * len(ids) and not res.duplicated(mod.KEY).any()
        for _, g in res.groupby(["locality", "depth_cm"]):
            order = np.argsort(g.p_exact)
            p = g.p_exact.to_numpy()[order]
            q = np.minimum(
                1, np.minimum.accumulate((p * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
            )
            assert np.allclose(q, g.q_BH_local.to_numpy()[order])
        grouped = obs.groupby(["feature_id", "locality", "depth_cm", "stage"]).value.mean()
        reported = means.set_index(["feature_id", "locality", "depth_cm", "stage"]).mean_value
        assert np.allclose(grouped.sort_index(), reported.sort_index(), rtol=1e-12, atol=1e-12)
        stages = mod.STAGES if variant == "five_groups" else mod.STAGES[:4]
        assert set(obs.stage) == set(stages)
        for r in cand.itertuples():
            mm = (
                means[
                    (means.feature_id == r.feature_id)
                    & (means.locality == r.locality)
                    & (means.depth_cm == r.depth_cm)
                ]
                .set_index("stage")
                .loc[stages]
                .mean_value.to_numpy()
            )
            assert np.all(np.diff(mm) * r.direction >= -1e-12)
        # Independent direct computation for every observation.
        wide = obs.pivot(index="sample_id", columns="feature_id", values="value")
        samples = m[m.restoration4.isin(stages)].sample_id
        expected = (
            z.copy()
            if variant == "five_groups"
            else np.log2((x + 1) / (x.sum(axis=1, keepdims=True) + len(ids)))
        )
        if variant == "reference_four_groups":
            assert "Conserved" not in obs.stage.unique() and obs.sample_id.nunique() == 42
            for (site, dep), g in m.groupby(["locality", "depth_cm"]):
                ref = g.index[g.restoration4 == "Conserved"][0]
                expected[g.index] -= expected[ref].copy()
        assert np.allclose(
            wide.loc[samples, ids].to_numpy(),
            expected[m.restoration4.isin(stages)],
            atol=1e-12,
            rtol=1e-12,
        )
        checks.append(
            {
                "variant": variant,
                "n_observations": len(obs),
                "candidates": len(cand),
                "n_tests": len(res),
                "numerical_formula": "PASS",
                "BH": "PASS",
                "stage_means": "PASS",
            }
        )
    comp = pd.read_csv(out / f"reference_four_groups/{layer}_distance_contributions.csv.gz")
    dist = pd.read_csv(out / "reference_four_groups/community_distance_observations.csv")
    total = comp.groupby("sample_id").squared_distance_contribution.sum()
    assert np.allclose(total.loc[dist.sample_id], dist.distance_Aitchison**2)
    assert not np.any(dist.stage == "Conserved") and len(dist) == 42
    # Each local reference is matched by site and depth, not by catalogue origin.
    meta = m.set_index("sample_id")
    for r in dist.itertuples():
        assert (
            meta.loc[r.reference_sample_id, "locality"] == r.locality
            and meta.loc[r.reference_sample_id, "depth_cm"] == r.depth_cm
            and meta.loc[r.reference_sample_id, "restoration4"] == "Conserved"
        )
    summary = pd.read_csv(out / "reference_four_groups/community_distance_trends.csv").set_index(
        ["locality", "depth_cm"]
    )
    for (site, depth), group in dist.groupby(["locality", "depth_cm"]):
        expected = group.groupby("stage").distance_Aitchison.mean().reindex(mod.STAGES[:4])
        np.testing.assert_allclose(
            expected,
            summary.loc[(site, depth), ["mean_D", "mean_E", "mean_I", "mean_A"]].to_numpy(float),
        )
    (out / "validation.json").write_text(
        json.dumps(
            {
                "status": "PASS",
                "synthetic_tests": syn,
                "variant_checks": checks,
                "squared_distance_decomposition": "PASS",
                "canonical_inputs": "hashes match",
                "matched_references": "PASS",
            },
            indent=2,
        )
    )
    print("Validation PASS")
