"""Rebuild the four Spanish report figures from analyses 31 and 32.

Both sources must be the four-stage results with a matched Conserved reference.
Stage positions are categorical. Points are profiles, lines join local stage
means and a horizontal mark identifies the mean of two Intermediate profiles.
"""

from pathlib import Path

import matplotlib as mpl
import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

SITES = {
    "Carmen": ("Ciudad del Carmen", "o", "#087f8c"),
    "Cozumel": ("Cozumel", "s", "#d56b29"),
    "Tuxpan": ("Tuxpan", "^", "#6b51a3"),
}
DEPTHS = (5, 20, 40)
STAGES = {
    "Degraded": "#E41A1C",
    "Early restoration": "#FDAE61",
    "Intermediate restoration": "#FFF7A8",
    "Advanced restoration": "#A6DDA0",
}
RANKS = {"c": "Clase", "f": "Familia", "g": "Género", "s": "Especie"}
TEXT, LIGHT, OCHRE = "#182f37", "#3f535a", "#974511"
# Shared panel limits and tick positions for Figure 1.
COMMUNITY = {
    "Kaiju": ((49, 135), (60, 90, 120)),
    "MAGs": ((52, 174), (70, 110, 150)),
}


def _load(directory, prefix):
    """Read only the selected profiles from the full observation table."""
    directory = Path(directory)
    distances = pd.read_csv(directory / "community_distance_observations.csv")
    candidates = pd.read_csv(directory / "main_candidates.csv", dtype={"feature_id": str})
    keys = ["locality", "depth_cm", "feature_id"]
    panels = ["locality", "depth_cm", "direction"]
    expected = pd.MultiIndex.from_product([SITES, DEPTHS, (1, -1)], names=panels)
    selected = candidates.set_index(panels, verify_integrity=True)
    if not selected.index.sort_values().equals(expected.sort_values()):
        raise ValueError(f"Expected one candidate per site, depth and direction in {directory}")

    observations = []
    with pd.read_csv(
        directory / f"{prefix}_observations.csv.gz",
        usecols=keys + ["profile_id", "stage", "value"],
        dtype={"feature_id": str},
        chunksize=100_000,
    ) as chunks:
        for chunk in chunks:
            observations.append(chunk.merge(candidates[keys], on=keys, validate="many_to_one"))
    profiles = pd.concat(observations).groupby(keys)
    return distances.groupby(["locality", "depth_cm"]), selected, profiles


def _line(fig, y):
    fig.add_artist(
        Line2D([0, 0.998], [y, y], transform=fig.transFigure, color="#b8c8cc", linewidth=0.6)
    )


def _plot(ax, data, column, site, depth):
    """Show individual profiles with a small horizontal offset for ties in stage."""
    marker = SITES[site][1]
    area = {5: 23, 20: 30, 40: 36}[depth]
    groups = data.sort_values("profile_id").groupby("stage")[column]
    counts = groups.size().reindex(STAGES, fill_value=0).tolist()
    if counts != [1, 1, 1 if site == "Tuxpan" else 2, 1] or sum(counts) != len(data):
        raise ValueError(f"Unexpected replication at {site}, {depth} cm: {counts}")
    if not data.profile_id.is_unique or not np.isfinite(data[column]).all():
        raise ValueError(f"Invalid profile data at {site}, {depth} cm")
    means = groups.mean().reindex(STAGES).to_numpy()
    ax.plot(range(4), means, lw=1.05, color=TEXT)
    for j, (stage, color) in enumerate(STAGES.items()):
        values = groups.get_group(stage).to_numpy()
        x = [j]
        if len(values) == 2:
            x = [j - 0.07, j + 0.07]
            ax.plot(j, means[j], marker="_", ms=9.5, mew=1.5, color=TEXT)
        ax.scatter(
            x,
            values,
            s=area,
            marker=marker,
            color=color,
            edgecolors="#3c484c",
            linewidths=0.55,
            zorder=4,
            clip_on=False,
        )
    ax.set_xlim(-0.25, 3.25)
    ax.set_xticks(range(4), list("DEIA"))
    ax.tick_params(length=0, pad=1.8, labelsize=7.1, colors=LIGHT)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dce4e6", linewidth=0.45)
    ax.spines[["top", "left", "right"]].set_visible(False)
    ax.spines["bottom"].set(color="#9bb0b4", linewidth=0.5)
    return means


def _community(sources):
    """Shared distance scale within each method, across sites and depths."""
    fig = Figure(figsize=(6.5, 457 / 72))
    for i, (site, (label, _, color)) in enumerate(SITES.items()):
        top = 1 - i * 154 / 457
        if i:
            _line(fig, top + 9 / 457)
        fig.text(0, top - 10 / 457, "ABC"[i], size=10.5, weight="bold")
        fig.text(15 / 468, top - 9.6 / 457, label, color=color, size=8.45, weight="bold")
        for j, depth in enumerate(DEPTHS):
            left = (70 + 137 * j) / 468
            fig.text(
                left + 58.5 / 468,
                top - 9.6 / 457,
                f"{depth} cm",
                size=8.8,
                weight="bold",
                ha="center",
            )
            for k, (method, (limits, ticks)) in enumerate(COMMUNITY.items()):
                base = top - (65 + 63 * k) / 457
                if j == 0:
                    fig.text(0, base + 18.5 / 457, method, size=8.6, weight="bold")
                ax = fig.add_axes([left, base, 117 / 468, 45 / 457])
                group = sources[method][0].get_group((site, depth))
                _plot(ax, group, "distance_Aitchison", site, depth)
                ax.set_yticks(ticks)
                ax.set_ylim(limits)
    return fig


def _labels(method, row):
    if method == "Kaiju":
        pairs = f"{row.reference_count:,.0f}".replace(",", " ")
        return row.label, f"Taxid {row.feature_id}     Ref. {pairs} pares", LIGHT
    rank, name = row.label.split(" | ")[-1].split(": ", 1)
    breadth = row.reference_breadth * 100
    coverage = f"{breadth:.2f}" if breadth < 1 else f"{breadth:.1f}"
    return (
        f"{RANKS[rank]} {name}",
        f"{row.feature_id}    Ref. {coverage} %",
        OCHRE if breadth < 50 else LIGHT,
    )


def _ratio_scale(ax, values):
    """Each candidate has its own scale including equality to Conserved."""
    lo, hi = min(0, values.min()), max(0, values.max())
    span = hi - lo
    if span <= 0:
        raise ValueError("A candidate must have nonconstant log ratios")
    # Leave clearance between the outermost labels and neighbouring panels.
    locator = MaxNLocator(nbins=3, steps=[1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10])
    ticks = locator.tick_values(lo - 0.0875 * span, hi + 0.0875 * span)
    ticks = ticks[(ticks >= lo - 0.04 * span) & (ticks <= hi + 0.04 * span)]
    ax.set_yticks(ticks, [f"{t:g}".replace("-", "−") for t in ticks])
    ax.set_ylim(lo - 0.16 * span, hi + 0.16 * span)
    ax.axhline(0, color="#427da3", lw=0.8, ls="--", zorder=1)


def _site(sources, site):
    """Two illustrative candidates per matrix and depth, selected upstream."""
    fig = Figure(figsize=(6.5, 446 / 72))
    for x, title in [(126, "Asignaciones de Kaiju"), (352, "Genomas reconstruidos (MAGs)")]:
        fig.text(x / 468, 1 - 9.6 / 446, title, size=9.55, weight="bold", ha="center")
    for i, depth in enumerate(DEPTHS):
        top = 1 - (17 + 143.5 * i) / 446
        _line(fig, top)
        fig.text(0, top - 11.7 / 446, "ABC"[i], size=9.7, weight="bold")
        fig.text(0, top - 23.4 / 446, f"{depth} cm", color=SITES[site][2], size=7.8, weight="bold")
        for j, (method, (_, candidates, profiles)) in enumerate(sources.items()):
            left = (37 + j * 226) / 468
            for k, direction in enumerate((1, -1)):
                base = top - (54.8 + 67.7 * k) / 446
                row = candidates.loc[site, depth, direction]
                group = profiles.get_group((site, depth, row.feature_id))
                title, detail, color = _labels(method, row)
                style = {"style": "italic"} if method == "Kaiju" else {"weight": "bold"}
                fig.text(left, base + 44.8 / 446, title, size=8.15, **style)
                fig.text(left, base + 34.8 / 446, detail, size=7.05, color=color)
                ax = fig.add_axes([left + 19 / 468, base, 170 / 468, 29.5 / 446])
                means = _plot(ax, group, "value", site, depth)
                np.testing.assert_allclose(
                    means, [row.mean_D, row.mean_E, row.mean_I, row.mean_A], rtol=1e-9, atol=1e-10
                )
                _ratio_scale(ax, group.value)
    return fig


def render(mags, kaiju, out):
    """Write figure_1 through figure_4 as 600 dpi PNGs and vector PDFs."""
    sources = {"Kaiju": _load(kaiju, "species"), "MAGs": _load(mags, "MAG")}
    with mpl.rc_context({"font.family": "DejaVu Sans", "text.color": TEXT, "pdf.fonttype": 42}):
        for number, site in enumerate([None, *SITES], 1):
            fig = _community(sources) if site is None else _site(sources, site)
            for extension in ("png", "pdf"):
                fig.savefig(Path(out) / f"figure_{number}.{extension}", dpi=600, facecolor="white")
            fig.clear()
