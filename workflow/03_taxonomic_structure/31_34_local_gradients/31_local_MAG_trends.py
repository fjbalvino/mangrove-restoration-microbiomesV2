"""Independent site-by-depth descriptive trends, with a separate reference version."""

import argparse
import json
import platform
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import numpy as np
import pandas as pd
import scipy
from threadpoolctl import threadpool_limits
from trends import (
    KEY,
    STAGES,
    check_inputs,
    clr,
    community_distances,
    compositions,
    design,
    evaluate,
    phylum_tables,
    restore_family,
)

LAYER = "MAG"


def select(res, sens, reference=False):
    r = res.copy()
    cov = sens[sens.scenario == "coverage_1e-06"][KEY + ["direction", "mean_monotone"]].rename(
        columns={"direction": "coverage_direction", "mean_monotone": "coverage_monotone"}
    )
    r = r.merge(cov, on=KEY, validate="one_to_one")
    r["coverage_agrees"] = (
        (r.direction == r.coverage_direction) & r.coverage_monotone.eq(True) & r.mean_monotone
    )
    r["reference_supported"] = r.reference_breadth >= 0.5
    r["abs_change"] = r.delta_final_initial.abs()
    r = r[r.mean_monotone & r.display_supported].copy()
    cols = (["reference_supported"] if reference else []) + [
        "breadth_tier",
        "coverage_agrees",
        "all_individual_pairs_ordered",
        "abs_change",
        "feature_id",
    ]
    ascending = [False] * (len(cols) - 1) + [True]
    r = r.sort_values(cols, ascending=ascending, kind="stable")
    r["local_direction_rank"] = r.groupby(["locality", "depth_cm", "direction"]).cumcount() + 1
    r["selection_reason"] = (
        "local monotonic shape; local abundance support; coverage-prioritized ranking; no shared-site requirement"
    )
    return r, r[r.local_direction_rank == 1].copy(), r[r.local_direction_rank <= 2].copy()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    inp = Path(a.inputs)
    out = Path(a.out)
    hashes = check_inputs(inp, LAYER)
    m = design(inp)
    out.mkdir(parents=True, exist_ok=False)
    (out / "STATUS.txt").write_text("RUNNING\n")
    ct = pd.read_csv(inp / "29_MAG_counts_95id_90aln.tsv", sep="\t", index_col=0)
    tx = pd.read_csv(inp / "29_MAG_taxonomy.tsv", sep="\t").set_index("mag_id").loc[ct.index]
    ids = ct.index.to_numpy()
    labels = tx.mag_label.to_numpy()
    assert ct.index.is_unique and tx.index.is_unique and set(ct.columns) == set(m.sample_id)
    x = ct.loc[:, m.sample_id].T.to_numpy(float)
    assert (
        x.shape == (51, 1540)
        and np.isfinite(x).all()
        and (x >= 0).all()
        and (x == np.round(x)).all()
    )

    def matrix(name):
        t = pd.read_csv(inp / name, sep="\t", index_col=0)
        assert (
            t.index.is_unique
            and set(t.index) == set(ids)
            and set(t.columns) == set(m.sample_id) | {"cluster_id"}
        )
        return t.loc[ids, m.sample_id].T.to_numpy(float)

    breadth = matrix("06_MAG_covered_fraction_95id_90aln.tsv")
    coverage = matrix("06_MAG_relative_abundance_pct_95id_90aln.tsv")
    coverage /= coverage.sum(axis=1, keepdims=True)
    rawprop = x / x.sum(axis=1, keepdims=True)
    assert ((breadth >= 0) & (breadth <= 1)).all()
    x50 = matrix("06_MAG_conteos_95id_90aln_breadth50.tsv")
    assert np.array_equal(x50, np.where(breadth >= 0.5, x, 0))
    pm = m[["profile_id", "locality", "restoration4", "year_res"]].drop_duplicates()
    assert len(pm) == 17
    m.to_csv(out / "metadata_analysis.csv", index=False)
    pm.to_csv(out / "profile_metadata.csv", index=False)
    pd.crosstab(pm.locality, pm.restoration4).to_csv(out / "replication.csv")
    stages_by_variant = {"five_groups": STAGES, "reference_four_groups": STAGES[:4]}
    summaries = {}
    scenarios = [
        ("count_pc_0.5", x, 0.5),
        ("count_pc_5", x, 5),
        ("count_95id_75aln", matrix("95id_75aln_05_MAG_count.tsv"), 1),
        ("count_breadth50", x50, 1),
    ] + [(f"coverage_{eps:g}", coverage, eps) for eps in [1e-7, 1e-6, 1e-5]]
    for variant, stages in stages_by_variant.items():
        p = out / variant
        p.mkdir()
        ref = variant == "reference_four_groups"
        y = np.log2(compositions(x)) if ref else clr(x)
        print("Running", variant, flush=True)
        res, means, obs, alloc = evaluate(
            y, x, m, ids, labels, stages, rawprop, ref, True, True, layer=LAYER, breadth=breadth
        )
        res = res.merge(
            tx.reset_index().rename(columns={"mag_id": "feature_id"}),
            on="feature_id",
            validate="many_to_one",
        )
        res.to_csv(p / "MAG_results.csv.gz", index=False)
        means.to_csv(p / "MAG_stage_means.csv.gz", index=False)
        obs.to_csv(p / "MAG_observations.csv.gz", index=False)
        np.savez_compressed(p / "exact_stage_allocations.npz", **alloc)
        se = []
        for name, xx, eps in scenarios:
            keep = xx.sum(axis=0) > 0
            yy = np.log2(compositions(xx[:, keep], eps)) if ref else clr(xx[:, keep], eps)
            ss, _, _, _ = evaluate(
                yy, xx[:, keep], m, ids[keep], labels[keep], stages, reference=ref, layer=LAYER
            )
            ss = restore_family(ss, ids)
            ss["scenario"] = name
            ss["n_retained"] = int(keep.sum())
            se.append(ss)
        sens = pd.concat(se, ignore_index=True)
        sens.to_csv(p / "MAG_sensitivities.csv.gz", index=False)
        ranked, panels, heat = select(res, sens, ref)
        ranked.to_csv(p / "MAG_local_ranking.csv.gz", index=False)
        panels.to_csv(p / "main_candidates.csv", index=False)
        heat.to_csv(p / "heatmap_candidates.csv", index=False)
        sens.merge(panels[KEY], on=KEY).to_csv(p / "candidate_sensitivities.csv", index=False)
        summary = []
        for (site, dep), g in res.groupby(["locality", "depth_cm"]):
            candidates = g[g.mean_monotone & g.display_supported]
            summary.append(
                {
                    "locality": site,
                    "depth_cm": int(dep),
                    "n_profiles": int(g.n_profiles.iloc[0]),
                    "n_MAGs": len(g),
                    "increasing": int(sum(g.direction == 1)),
                    "decreasing": int(sum(g.direction == -1)),
                    "local_display_candidates": len(candidates),
                    "candidates_breadth_two_stages": int(sum(candidates.breadth50_stages >= 2)),
                    "BH_local_hits": int(sum(g.q_BH_local < 0.05)),
                    "min_q_BH_local": float(g.q_BH_local.min()),
                    "permutations": int(g.permutations.iloc[0]),
                }
            )
        pd.DataFrame(summary).to_csv(p / "cell_summary.csv", index=False)
        summaries[variant] = summary
        print(pd.DataFrame(summary).to_string(index=False), flush=True)
    community = community_distances(x, m, ids, labels, out, rawprop, LAYER, breadth)
    n_phyla = phylum_tables(x, m, ids, tx, out, LAYER)
    (out / "summary.json").write_text(
        json.dumps(
            {
                "n_samples": 51,
                "n_profiles": 17,
                "n_MAGs": 1540,
                "n_phyla": n_phyla,
                "variants": summaries,
                "community_distance_trends": community.to_dict("records"),
                "input_hashes": hashes,
                "software": {
                    "python": platform.python_version(),
                    "numpy": np.__version__,
                    "pandas": pd.__version__,
                    "scipy": scipy.__version__,
                },
                "finished": datetime.now(ZoneInfo("America/Mexico_City")).isoformat(),
            },
            indent=2,
        )
    )
    (out / "STATUS.txt").write_text("COMPLETED\n")
    print("COMPLETED", out, flush=True)


if __name__ == "__main__":
    with threadpool_limits(limits=2):
        main()
