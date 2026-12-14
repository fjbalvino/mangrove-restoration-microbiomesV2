"""Local Kaiju taxid trends; exact score and shape functions inherited from analysis 31."""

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
    save,
)

LAYER = "species"


def select(res, sens, reference=False):
    matched = sens.merge(
        res[KEY + ["direction"]].rename(columns={"direction": "primary_direction"}),
        on=KEY,
        validate="many_to_one",
    )
    matched["preserved_shape"] = (
        matched.mean_monotone.eq(True)
        & (matched.direction == matched.primary_direction)
        & (matched.primary_direction != 0)
    )
    stability = (
        matched.groupby(KEY)
        .preserved_shape.sum()
        .rename("sensitivities_preserve_shape")
        .reset_index()
    )
    r = res.merge(stability, on=KEY, validate="one_to_one")
    r["reference_supported"] = r.reference_count >= 100
    r["abs_change"] = r.delta_final_initial.abs()
    r = r[r.mean_monotone & r.display_supported].copy()
    cols = (["reference_supported"] if reference else []) + [
        "numerical_support_tier",
        "sensitivities_preserve_shape",
        "all_individual_pairs_ordered",
        "abs_change",
        "feature_id",
    ]
    r = r.sort_values(cols, ascending=[False] * (len(cols) - 1) + [True], kind="stable")
    r["local_direction_rank"] = r.groupby(["locality", "depth_cm", "direction"]).cumcount() + 1
    r["selection_reason"] = (
        "local monotonic means; local abundance rule; count support and transformation stability; no shared-site requirement"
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
    ct = pd.read_csv(inp / "13_Kaiju_especies_conteos_pares.tsv", sep="\t", index_col=0)
    tx = pd.read_csv(inp / "13_taxonomia_especies.tsv", sep="\t", index_col=0).loc[ct.index]
    ids = ct.index.to_numpy()
    labels = tx.taxon_name.to_numpy()
    assert (
        ct.index.is_unique
        and tx.index.is_unique
        and set(ct.columns) == set(m.sample_id)
        and set(tx["rank"]) == {"species"}
        and set(tx.domain_name) == {"Bacteria", "Archaea"}
        and 0 not in ids
    )
    x = ct.loc[:, m.sample_id].T.to_numpy(float)
    assert (
        x.shape == (51, 22220)
        and np.isfinite(x).all()
        and (x >= 0).all()
        and (x == np.round(x)).all()
        and (x.sum(axis=0) > 0).all()
    )
    rawprop = x / x.sum(axis=1, keepdims=True)
    pm = m[["profile_id", "locality", "restoration4", "year_res"]].drop_duplicates()
    assert len(pm) == 17
    save(m, out / "metadata_analysis.csv")
    save(pm, out / "profile_metadata.csv")
    pd.crosstab(pm.locality, pm.restoration4).to_csv(out / "replication.csv")
    save(
        pd.DataFrame(
            {
                "sample_id": m.sample_id,
                "retained_species_pairs": x.sum(axis=1),
                "input_filtered_pairs": m.seq_filtered_read_pairs,
                "pct_input_pairs": 100 * x.sum(axis=1) / m.seq_filtered_read_pairs,
            }
        ),
        out / "sample_assignment_summary.csv",
    )
    np.savez_compressed(
        out / "analysis_arrays.npz",
        counts=x,
        clr=clr(x),
        taxon_ids=ids,
        sample_ids=m.sample_id.to_numpy(dtype=str),
    )
    versions = {"five_groups": STAGES, "reference_four_groups": STAGES[:4]}
    summaries = {}
    full = np.ones(len(ids), bool)
    filt = ((x > 0).sum(axis=0) >= 26) & (x.sum(axis=0) >= 10)
    scenarios = [
        ("count_pc_0.5", x, 0.5, full),
        ("count_pc_5", x, 5, full),
        ("prevalence_26_total10", x, 1, filt),
    ] + [(f"proportion_{eps:g}", rawprop, eps, full) for eps in [1e-7, 1e-6, 1e-5]]
    senscols = KEY + [
        "eligible",
        "mean_monotone",
        "direction",
        "strict_monotone",
        "delta_final_initial",
        "all_individual_pairs_ordered",
        "p_exact",
        "S",
        "q_BH_local",
        "q_BY_local",
        "q_BH_all9",
    ]
    for variant, stages in versions.items():
        p = out / variant
        p.mkdir()
        ref = variant == "reference_four_groups"
        y = np.log2(compositions(x)) if ref else clr(x)
        print("Running", variant, flush=True)
        res, means, obs, alloc = evaluate(
            y, x, m, ids, labels, stages, rawprop, ref, True, True, layer=LAYER
        )
        res = res.merge(
            tx.reset_index().rename(columns={"taxon_id": "feature_id"}),
            on="feature_id",
            validate="many_to_one",
        )
        save(res, p / "species_results.csv.gz")
        save(means, p / "species_stage_means.csv.gz")
        save(obs, p / "species_observations.csv.gz")
        np.savez_compressed(p / "exact_stage_allocations.npz", **alloc)
        del means, obs
        sens = []
        ssummary = []
        for name, xx, eps, keep in scenarios:
            keep = keep & (xx.sum(axis=0) > 0)
            yy = np.log2(compositions(xx[:, keep], eps)) if ref else clr(xx[:, keep], eps)
            ss, _, _, _ = evaluate(
                yy, xx[:, keep], m, ids[keep], labels[keep], stages, reference=ref, layer=LAYER
            )
            ss = restore_family(ss, ids)[senscols]
            ss["scenario"] = name
            ss["n_retained"] = int(keep.sum())
            sens.append(ss)
            ssummary.append(
                {
                    "scenario": name,
                    "n_retained": int(keep.sum()),
                    "n_tests": len(ss),
                    "n_BH_local": int(sum(ss.q_BH_local < 0.05)),
                    "min_BH_local": float(ss.q_BH_local.min()),
                }
            )
            print(variant, name, "done", flush=True)
        sens = pd.concat(sens, ignore_index=True)
        save(sens, p / "species_sensitivities.csv.gz")
        save(pd.DataFrame(ssummary), p / "sensitivity_summary.csv")
        ranked, panels, heat = select(res, sens, ref)
        save(ranked, p / "species_local_ranking.csv.gz")
        save(panels, p / "main_candidates.csv")
        save(heat, p / "heatmap_candidates.csv")
        save(sens.merge(panels[KEY], on=KEY), p / "candidate_sensitivities.csv")
        summary = []
        for (site, dep), g in res.groupby(["locality", "depth_cm"]):
            can = ranked[(ranked.locality == site) & (ranked.depth_cm == dep)]
            summary.append(
                {
                    "locality": site,
                    "depth_cm": int(dep),
                    "n_profiles": int(g.n_profiles.iloc[0]),
                    "n_taxids": len(g),
                    "eligible_taxids": int(sum(g.eligible)),
                    "increasing": int(sum(g.direction == 1)),
                    "decreasing": int(sum(g.direction == -1)),
                    "display_candidates": len(can),
                    "candidates_stable_all6": int(sum(can.sensitivities_preserve_shape == 6)),
                    "BH_local_hits": int(sum(g.q_BH_local < 0.05)),
                    "min_q_BH_local": float(g.q_BH_local.min()),
                    "permutations": int(g.permutations.iloc[0]),
                }
            )
        save(pd.DataFrame(summary), p / "cell_summary.csv")
        summaries[variant] = summary
        print(pd.DataFrame(summary).to_string(index=False), flush=True)
        del sens, res, ranked, panels, heat
    community = community_distances(x, m, ids, labels, out, rawprop, LAYER)
    n_phyla = phylum_tables(x, m, ids, tx, out, LAYER)
    summary = {
        "n_samples": 51,
        "n_profiles": 17,
        "n_taxids": len(ids),
        "domains": tx.domain_name.value_counts().to_dict(),
        "n_named_phyla": n_phyla,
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
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    (out / "STATUS.txt").write_text("COMPLETED\n")
    print("COMPLETED", out, flush=True)


if __name__ == "__main__":
    with threadpool_limits(limits=2):
        main()
