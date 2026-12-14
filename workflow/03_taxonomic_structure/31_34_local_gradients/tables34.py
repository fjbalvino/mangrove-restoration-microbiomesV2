"""Tables and supporting counts for the integrated local comparison (analysis 34).

Inputs are the reference_four_groups directories from analyses 31 and 32.
Community distances are measured on the CLR scale. For the selected examples,
mean_D ... mean_A are means of log2 proportions relative to the local reference.
"""

from pathlib import Path

import numpy as np
import pandas as pd

CELL = ["locality", "depth_cm"]
KEY = CELL + ["feature_id"]
MEANS = ["mean_D", "mean_E", "mean_I", "mean_A"]
CELLS = pd.MultiIndex.from_product([["Carmen", "Cozumel", "Tuxpan"], [5, 20, 40]], names=CELL)


def _check_bh(tests, q_column):
    """Check one complete BH family before any abundance filter."""
    p = tests.p_exact.to_numpy()
    if not ((p >= 0) & (p <= 1)).all():
        raise ValueError("Missing or invalid exact P values")
    order = np.argsort(p)
    scaled = p[order] * len(p) / np.arange(1, len(p) + 1)
    expected = np.minimum.accumulate(scaled[::-1])[::-1]
    np.testing.assert_allclose(tests[q_column].to_numpy()[order], expected, rtol=1e-10, atol=1e-12)


def _community(folder, matrix):
    tests = pd.read_csv(folder / "community_distance_trends.csv", float_precision="round_trip")
    tests = tests.set_index(CELL, verify_integrity=True).sort_index()
    pd.testing.assert_index_equal(tests.index, CELLS)
    _check_bh(tests, "q_BH_9")
    if not np.isfinite(tests[MEANS]).all().all():
        raise ValueError(f"{matrix}: incomplete community distances")
    return tests


def _examples(folder, matrix, ranking):
    """Match by site, depth and ID. One taxid can occur at several depths."""
    chosen = pd.read_csv(folder / "main_candidates.csv", float_precision="round_trip")
    selected = ranking.loc[ranking.local_direction_rank == 1].copy()
    pd.testing.assert_frame_equal(
        selected.set_index(KEY).sort_index(),
        chosen.set_index(KEY).sort_index(),
        check_like=True,
        check_dtype=False,
    )
    if len(selected) != 2 * len(CELLS) or selected.duplicated(CELL + ["direction"]).any():
        raise ValueError(f"{matrix}: expected one example per cell and direction")
    variants = pd.read_csv(folder / "candidate_sensitivities.csv")
    directions = variants.pivot(index=KEY, columns="scenario", values="direction")
    selected = selected.set_index(KEY)
    pd.testing.assert_index_equal(directions.index.sort_values(), selected.index.sort_values())
    directions = directions.loc[selected.index]
    agrees = directions.eq(selected.direction, axis=0)
    if len(directions.columns) != (6 if matrix == "Kaiju" else 7):
        raise ValueError(f"Incomplete sensitivity analyses for {matrix}")
    selected.insert(0, "matrix", matrix)
    fields = [
        "matrix",
        "label",
        "direction",
        *MEANS,
        "abundant_stages",
        "p_exact",
        "q_BH_local",
        "reference_supported",
    ]
    if matrix == "Kaiju":
        np.testing.assert_array_equal(agrees.sum(axis=1), selected.sensitivities_preserve_shape)
        selected["reference_pairs"] = selected.reference_count.astype(int)
        fields += ["reference_pairs", "pairs100_stages", "sensitivities_preserve_shape"]
    else:
        selected["reference_reads"] = selected.reference_count.astype(int)
        selected["breadth50_direction"] = directions["count_breadth50"]
        selected["coverage_variants_agree"] = agrees.filter(regex="^coverage_").sum(axis=1)
        fields += [
            "reference_reads",
            "reference_breadth",
            "breadth50_stages",
            "coverage_variants_agree",
            "breadth50_direction",
        ]
    return selected[fields].reset_index()


def _features(folder, matrix):
    stem = "species" if matrix == "Kaiju" else "MAG"
    columns = KEY + ["n_stages", "direction", "abundant_stages", "p_exact", "q_BH_local"]
    results = pd.read_csv(
        folder / f"{stem}_results.csv.gz", usecols=columns, float_precision="round_trip"
    )
    family_sizes = results.groupby(CELL).size()
    pd.testing.assert_index_equal(family_sizes.index, CELLS)
    if results.duplicated(KEY).any() or not family_sizes.eq(results.feature_id.nunique()).all():
        raise ValueError(f"{matrix}: incomplete or duplicated local tests")
    if not results.n_stages.eq(4).all():
        raise ValueError(f"{matrix}: expected the gradient with four stages")
    for _, family in results.groupby(CELL):
        _check_bh(family, "q_BH_local")

    # Direction is zero for non-monotonic series and locally undetected units.
    monotonic = results.loc[results.direction.isin([-1, 1])]
    supported = monotonic.loc[monotonic.abundant_stages >= 2]
    ranking = pd.read_csv(folder / f"{stem}_local_ranking.csv.gz", float_precision="round_trip")
    pd.testing.assert_frame_equal(
        supported[columns].set_index(KEY, verify_integrity=True).sort_index(),
        ranking[columns].set_index(KEY, verify_integrity=True).sort_index(),
        check_dtype=False,
        rtol=1e-10,
        atol=1e-12,
    )
    counts = supported.groupby(CELL + ["direction"]).size().unstack(fill_value=0)
    pd.testing.assert_index_equal(counts.index, CELLS)
    counts = counts[[1, -1]].rename(columns={1: f"{matrix}_increasing", -1: f"{matrix}_decreasing"})
    examples = _examples(folder, matrix, ranking)
    metrics = {
        "features": results.feature_id.nunique(),
        "monotonic_combinations": len(monotonic),
        "monotonic_features": monotonic.feature_id.nunique(),
        "supported_combinations": len(supported),
        "local_q_below_0.05": (results.q_BH_local < 0.05).sum(),
        "examples": len(examples),
    }
    if matrix == "Kaiju":
        metrics["stable_all_six"] = (ranking.sensitivities_preserve_shape == 6).sum()
        metrics["examples_stable_all_six"] = (examples.sensitivities_preserve_shape == 6).sum()
    else:
        metrics["breadth50_two_stages"] = (ranking.breadth50_stages >= 2).sum()
        metrics["examples_all_coverage_agree"] = (examples.coverage_variants_agree == 3).sum()
        metrics["examples_nonmonotonic_breadth50"] = (examples.breadth50_direction == 0).sum()
        metrics["examples_reference_below_50pct"] = (examples.reference_breadth < 0.5).sum()
    return counts, examples, metrics


def export_tables(mags: Path, kaiju: Path, out: Path) -> None:
    """Write Tables 1 and 2, panel examples and diagnostics to an existing directory."""
    community, counts, examples, metrics = {}, {}, {}, {}
    for matrix, folder in (("Kaiju", kaiju), ("MAGs", mags)):
        community[matrix] = _community(folder, matrix)
        counts[matrix], examples[matrix], metrics[matrix] = _features(folder, matrix)
        metrics[matrix]["community_q_below_0.05"] = (community[matrix].q_BH_9 < 0.05).sum()

    endpoints = {"mean_D": "D", "mean_A": "A", "q_BH_9": "q_BH_9"}
    table1 = pd.concat(
        [
            t[list(endpoints)].rename(columns=endpoints).add_prefix(f"{m}_")
            for m, t in community.items()
        ],
        axis=1,
    )
    table2 = pd.concat(counts.values(), axis=1)
    table2.loc[("Total", ""), :] = table2.sum(axis=0).to_numpy()
    panels = pd.concat(examples.values(), ignore_index=True)
    panels = panels.sort_values(CELL + ["matrix", "direction"])
    # Keep counts, stage support and directions integral with blank inapplicable fields.
    integer_fields = [
        "reference_pairs",
        "pairs100_stages",
        "sensitivities_preserve_shape",
        "reference_reads",
        "breadth50_stages",
        "coverage_variants_agree",
        "breadth50_direction",
    ]
    panels[integer_fields] = panels[integer_fields].astype("Int64")
    table1.to_csv(out / "table_1.csv")
    table2.astype(int).to_csv(out / "table_2.csv")
    panels.to_csv(out / "selected_examples.csv", index=False)
    pd.DataFrame(metrics).T.astype("Int64").to_csv(out / "diagnostics.csv", index_label="matrix")
