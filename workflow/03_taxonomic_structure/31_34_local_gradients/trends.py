"""Ordered local comparisons shared by analyses 31 and 32.

Rows of each measurement matrix are samples, aligned once to the design.
Columns are distinct taxids or representative genomes. Each permutation
moves whole profiles within one locality and one depth.
"""

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

# The reviewed metadata contract is shared with the environmental workflow.
ROOT = Path(__file__).resolve().parents[3]
METADATA = ROOT / "config" / "canonical_metadata.json"
MANIFEST = Path(__file__).with_name("inputs.json")


def check_inputs(folder, layer):
    """Fail before calculating any result if an external input has changed."""
    if not __debug__:
        raise RuntimeError("Use Python without -O so numerical validations remain enabled")
    spec = json.loads(METADATA.read_text())
    expected = json.loads(MANIFEST.read_text())[layer]
    expected[spec["canonical_filename"]] = spec["sha256"]
    for name, digest in expected.items():
        path = folder / name
        if not path.is_file():
            raise FileNotFoundError(f"Missing {layer} input: {path}")
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
                raise ValueError(f"SHA-256 mismatch for {path}")
    return expected


def design(folder):
    """Require one matched Conserved sample and known replication in each cell."""
    spec = json.loads(METADATA.read_text())
    m = (
        pd.read_csv(folder / spec["canonical_filename"])
        .sort_values(["locality", "profile_id", "depth_cm"])
        .reset_index(drop=True)
    )
    assert m.shape == (spec["n_samples"], spec["n_columns"]) and m.sample_id.is_unique
    assert m.profile_id.nunique() == spec["n_profiles"] and set(m.restoration4) == set(STAGES)
    assert set(m.locality) == set(SITES)
    for _, g in m.groupby("profile_id"):
        assert list(g.depth_cm) == DEPTHS and g.locality.nunique() == g.restoration4.nunique() == 1
    for (site, _), g in m.groupby(["locality", "depth_cm"]):
        counts = g.restoration4.value_counts().reindex(STAGES).tolist()
        assert counts == [1, 1, 1 if site == "Tuxpan" else 2, 1, 1]
    m["row_index"] = np.arange(len(m))
    return m


STAGES = [
    "Degraded",
    "Early restoration",
    "Intermediate restoration",
    "Advanced restoration",
    "Conserved",
]
SITES = ["Carmen", "Cozumel", "Tuxpan"]
DEPTHS = [5, 20, 40]
KEY = ["feature_id", "locality", "depth_cm"]
TOL = 1e-12


def clr(x, p=1.0):
    z = np.log(x + p)
    return z - z.mean(axis=1, keepdims=True)


def compositions(x, p=1.0):
    return (x + p) / (x.sum(axis=1, keepdims=True) + p * x.shape[1])


def local_score(y, codes, validate=False):
    """Two-sided signed Jonckheere–Terpstra score with ties and exact enumeration."""
    pairs = np.array(list(itertools.combinations(range(len(codes)), 2)))
    assignments = np.array(sorted(set(itertools.permutations(codes))), dtype=np.int8)
    assert sum(np.all(assignments == codes, axis=1)) == 1
    w = np.sign(assignments[:, pairs[:, 1]] - assignments[:, pairs[:, 0]])
    diff = np.sign(y[pairs[:, 1]] - y[pairs[:, 0]]).astype(np.int16)
    null = w @ diff
    obsw = np.sign(codes[pairs[:, 1]] - codes[pairs[:, 0]])
    S = obsw @ diff
    cross = int(sum(obsw != 0))
    p = np.mean(np.abs(null) >= np.abs(S), axis=0)
    if validate:
        for j in np.linspace(0, y.shape[1] - 1, min(7, y.shape[1]), dtype=int):
            slow = []
            for alloc in assignments:
                val = 0
                for i, k in itertools.combinations(range(len(codes)), 2):
                    val += int(np.sign(alloc[k] - alloc[i])) * int(np.sign(y[k, j] - y[i, j]))
                slow.append(val)
            assert np.array_equal(np.array(slow), null[:, j])
            jt = 0.0
            for i, k in itertools.combinations(range(len(codes)), 2):
                if codes[i] == codes[k]:
                    continue
                if codes[i] > codes[k]:
                    i, k = k, i
                jt += float(y[k, j] > y[i, j]) + 0.5 * float(y[k, j] == y[i, j])
            assert 2 * jt - cross == S[j]
    return S, p, cross, assignments


def shape(means):
    """Classify ordered means, including tied steps but excluding a flat sequence."""
    dd = np.diff(means, axis=0)
    delta = means[-1] - means[0]
    inc = np.all(dd >= -TOL, axis=0) & (delta > TOL)
    dec = np.all(dd <= TOL, axis=0) & (delta < -TOL)
    direction = np.where(inc, 1, np.where(dec, -1, 0))
    strict = (inc & np.all(dd > TOL, axis=0)) | (dec & np.all(dd < -TOL, axis=0))
    return direction, strict, delta, dd


def save(df, path):
    if str(path).endswith(".gz"):
        df.to_csv(path, index=False, compression={"method": "gzip", "compresslevel": 5})
    else:
        df.to_csv(path, index=False)


def evaluate(
    y,
    x,
    m,
    ids,
    labels,
    stages,
    rawprop=None,
    reference=False,
    detail=False,
    validate=False,
    *,
    layer,
    breadth=None,
):
    """Compute separate site × depth families. Display filters never shrink a family."""
    is_mag = layer == "MAG"
    unit = "read" if is_mag else "pair"
    rec = []
    ob = []
    mm = []
    allocations = {}
    for site in SITES:
        for depth in DEPTHS:
            sub = m[(m.locality == site) & (m.depth_cm == depth) & m.restoration4.isin(stages)]
            ii = sub.row_index.to_numpy()
            codes = np.array([stages.index(s) for s in sub.restoration4])
            yy = y[ii].copy()
            cidx = m.index[
                (m.locality == site) & (m.depth_cm == depth) & (m.restoration4 == "Conserved")
            ].to_numpy()
            assert len(cidx) == 1
            ref = int(cidx[0])
            if reference:
                yy -= y[ref]
            means = np.array([yy[codes == j].mean(axis=0) for j in range(len(stages))])
            direction, strict, delta, dd = shape(means)
            S, p, cross, alloc = local_score(yy, codes, validate)
            eligible = x[ii].sum(axis=0) > 0
            p[~eligible] = 1
            S[~eligible] = 0
            direction[~eligible] = 0
            strict[~eligible] = False
            assert len(alloc) == (
                {5: 120, 4: 24}[len(stages)] if site == "Tuxpan" else {5: 360, 4: 60}[len(stages)]
            )
            allocations[f"{site}_{depth}"] = alloc
            nst = (
                np.array(
                    [(rawprop[ii][codes == j].mean(axis=0) >= 0.0001) for j in range(len(stages))]
                ).sum(axis=0)
                if rawprop is not None
                else np.zeros(len(ids), int)
            )

            # Pair support and breadth are distinct measurements. At Intermediate,
            # both profiles must pass to count the stage as supported.
            if is_mag:
                if breadth is None:
                    ref_breadth = np.full(len(ids), np.nan)
                    bstage = np.zeros(len(ids), int)
                    bmed = ref_breadth
                else:
                    ref_breadth = breadth[ref]
                    bstage = np.array(
                        [(breadth[ii][codes == j] >= 0.5).all(axis=0) for j in range(len(stages))]
                    ).sum(axis=0)
                    bmed = np.median(breadth[ii], axis=0)
                support_fields = {
                    "breadth50_stages": bstage,
                    "breadth_tier": np.minimum(bstage, 2),
                    "median_breadth": bmed,
                    "reference_count": x[ref],
                    "reference_breadth": ref_breadth,
                }
            else:
                support = np.array(
                    [(x[ii][codes == j] >= 100).all(axis=0) for j in range(len(stages))]
                ).sum(axis=0)
                support_fields = {
                    "pairs100_stages": support,
                    "numerical_support_tier": np.minimum(support, 2),
                    "min_pair_count": x[ii].min(axis=0),
                    "median_pair_count": np.median(x[ii], axis=0),
                    "reference_count": x[ref],
                }
            alt = []
            if sum(codes == 2) > 1:
                for row in yy[codes == 2]:
                    altmeans = means.copy()
                    altmeans[2] = row
                    alt.append(shape(altmeans)[0] == direction)
                altconsistent = np.all(alt, axis=0) & (direction != 0)
            else:
                altconsistent = np.full(len(ids), np.nan)
            r = pd.DataFrame(
                dict(
                    feature_id=ids,
                    label=labels,
                    locality=site,
                    depth_cm=depth,
                    n_profiles=len(ii),
                    n_stages=len(stages),
                    eligible=eligible,
                    mean_monotone=direction != 0,
                    direction=direction,
                    strict_monotone=strict,
                    delta_final_initial=delta,
                    total_range=np.ptp(means, axis=0),
                    smallest_directed_step=np.min(dd * np.sign(delta), axis=0),
                    S=S,
                    cross_stage_pairs=cross,
                    concordance_balance=S / cross,
                    all_individual_pairs_ordered=(np.abs(S) == cross) & (direction != 0),
                    intermediate_alternates_preserve_shape=altconsistent,
                    p_exact=p,
                    permutations=len(alloc),
                    abundant_stages=nst,
                    display_supported=nst >= 2,
                    **support_fields,
                )
            )
            for j in range(len(stages)):
                r["mean_" + ["D", "E", "I", "A", "C"][j]] = means[j]
            for j in range(len(stages) - 1):
                r["step_" + ["E_D", "I_E", "A_I", "C_A"][j]] = dd[j]
            r.loc[~eligible, ["delta_final_initial", "total_range", "smallest_directed_step"]] = (
                np.nan
            )
            rec.append(r)
            if detail:
                for j, stage in enumerate(stages):
                    mm.append(
                        pd.DataFrame(
                            dict(
                                feature_id=ids,
                                locality=site,
                                depth_cm=depth,
                                stage=stage,
                                mean_value=means[j],
                                n_profiles=int(sum(codes == j)),
                                mean_count=x[ii][codes == j].mean(axis=0),
                                **{f"mean_{unit}_proportion": rawprop[ii][codes == j].mean(axis=0)},
                            )
                        )
                    )
                for k, row in enumerate(sub.itertuples()):
                    extra = {f"{unit}_proportion": rawprop[ii[k]]}
                    if is_mag:
                        extra["breadth"] = breadth[ii[k]] if breadth is not None else np.nan
                    extra["reference_sample_id"] = m.sample_id.iloc[ref]
                    if is_mag:
                        extra["reference_breadth"] = ref_breadth
                    else:
                        extra["reference_count"] = x[ref]
                    ob.append(
                        pd.DataFrame(
                            dict(
                                feature_id=ids,
                                locality=site,
                                depth_cm=depth,
                                stage=row.restoration4,
                                sample_id=row.sample_id,
                                profile_id=row.profile_id,
                                value=yy[k],
                                count=x[ii[k]],
                                **extra,
                            )
                        )
                    )
    res = pd.concat(rec, ignore_index=True)
    res["q_BH_local"] = res.groupby(["locality", "depth_cm"]).p_exact.transform(
        lambda z: stats.false_discovery_control(z, method="bh")
    )
    res["q_BY_local"] = res.groupby(["locality", "depth_cm"]).p_exact.transform(
        lambda z: stats.false_discovery_control(z, method="by")
    )
    res["q_BH_all9"] = stats.false_discovery_control(res.p_exact)
    return (
        res,
        (pd.concat(mm, ignore_index=True) if detail else None),
        (pd.concat(ob, ignore_index=True) if detail else None),
        allocations,
    )


def restore_family(res, ids):
    # Restore omitted features after sensitivity filtering before multiplicity adjustment.
    full = pd.MultiIndex.from_product([ids, SITES, DEPTHS], names=KEY)
    res = res.set_index(KEY).reindex(full).reset_index()
    res.p_exact = res.p_exact.fillna(1)
    res["eligible"] = res.eligible.eq(True)
    res["q_BH_local"] = res.groupby(["locality", "depth_cm"]).p_exact.transform(
        stats.false_discovery_control
    )
    res["q_BY_local"] = res.groupby(["locality", "depth_cm"]).p_exact.transform(
        lambda z: stats.false_discovery_control(z, method="by")
    )
    res["q_BH_all9"] = stats.false_discovery_control(res.p_exact)
    return res


def community_distances(x, m, ids, labels, out, rawprop, layer, breadth=None):
    """Use all features to compute Aitchison distances and squared contributions."""
    z = clr(x)
    dist_rows = []
    comp_rows = []
    absolute_delta = z.copy()
    for site in SITES:
        for depth in DEPTHS:
            ref = m.index[
                (m.locality == site) & (m.depth_cm == depth) & (m.restoration4 == "Conserved")
            ][0]
            ii = m.index[(m.locality == site) & (m.depth_cm == depth)]
            delta = z[ii] - z[ref]
            absolute_delta[ii] = np.abs(delta)
            for k, j in enumerate(ii):
                if m.restoration4.iloc[j] == "Conserved":
                    continue
                dist = float(np.linalg.norm(delta[k]))
                dist_rows.append(
                    {
                        "sample_id": m.sample_id.iloc[j],
                        "profile_id": m.profile_id.iloc[j],
                        "locality": site,
                        "depth_cm": depth,
                        "stage": m.restoration4.iloc[j],
                        "reference_sample_id": m.sample_id.iloc[ref],
                        "distance_Aitchison": dist,
                    }
                )
                comp_rows.append(
                    pd.DataFrame(
                        {
                            "feature_id": ids,
                            "sample_id": m.sample_id.iloc[j],
                            "locality": site,
                            "depth_cm": depth,
                            "stage": m.restoration4.iloc[j],
                            "delta_CLR_reference": delta[k],
                            "absolute_CLR_difference": np.abs(delta[k]),
                            "squared_distance_contribution": delta[k] ** 2,
                        }
                    )
                )
                assert np.isclose((delta[k] ** 2).sum(), dist**2)
    dest = out / "reference_four_groups"
    distances = pd.DataFrame(dist_rows)
    distances.to_csv(dest / "community_distance_observations.csv", index=False)
    save(pd.concat(comp_rows), dest / f"{layer}_distance_contributions.csv.gz")
    del comp_rows
    community = []
    for (site, depth), g in distances.groupby(["locality", "depth_cm"]):
        codes = np.array([STAGES.index(s) for s in g.stage])
        S, p, n, _alloc = local_score(g.distance_Aitchison.to_numpy()[:, None], codes, True)
        means = g.groupby("stage").distance_Aitchison.mean().reindex(STAGES[:4]).to_numpy()
        direction, _strict, delta, _ = shape(means[:, None])
        community.append(
            {
                "locality": site,
                "depth_cm": depth,
                "n_profiles": len(g),
                "S": int(S[0]),
                "concordance_balance": float(S[0] / n),
                "p_exact": float(p[0]),
                "direction": int(direction[0]),
                "mean_D": means[0],
                "mean_E": means[1],
                "mean_I": means[2],
                "mean_A": means[3],
                "delta_A_D": float(delta[0]),
            }
        )
    community = pd.DataFrame(community)
    community["q_BH_9"] = stats.false_discovery_control(community.p_exact)
    community.to_csv(dest / "community_distance_trends.csv", index=False)
    dres, dm, _, _ = evaluate(
        absolute_delta,
        x,
        m,
        ids,
        labels,
        STAGES[:4],
        rawprop,
        False,
        True,
        True,
        layer=layer,
        breadth=breadth,
    )
    dres.to_csv(dest / f"{layer}_absolute_CLR_distance_trends.csv.gz", index=False)
    dm.to_csv(dest / f"{layer}_absolute_CLR_distance_means.csv.gz", index=False)
    return community


def phylum_tables(x, m, ids, tx, out, layer):
    """Named phyla form independent secondary families within each catalogue."""
    stages_by_variant = {"five_groups": STAGES, "reference_four_groups": STAGES[:4]}
    named = tx.phylum_name.notna() & (tx.phylum_name != "Unresolved phylum")
    ph = (
        pd.DataFrame(x[:, named].T, index=ids[named])
        .groupby(tx.loc[ids[named], "phylum_name"])
        .sum()
        .T
    )
    xp = ph.to_numpy()
    pid = ph.columns.to_numpy()
    pp = xp / xp.sum(axis=1, keepdims=True)
    for variant, stages in stages_by_variant.items():
        ref = variant == "reference_four_groups"
        yy = np.log2(compositions(xp)) if ref else clr(xp)
        rr, mm, _oo, _ = evaluate(
            yy, xp, m, pid, pid, stages, rawprop=pp, reference=ref, detail=True, layer=layer
        )
        rr.to_csv(out / variant / "phylum_results.csv", index=False)
        mm.to_csv(out / variant / "phylum_stage_means.csv", index=False)
    return len(pid)
