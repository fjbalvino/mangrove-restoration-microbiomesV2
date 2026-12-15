"""Reproduce Figures S9 and S10 from the local outputs of stages 35 and 36."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

STAGES = list("DEIA")
STAGE_COLORS = ("#e41a1c", "#fdae61", "#fff7a8", "#a6dda0")
SITES = {
    "Carmen": ("Ciudad del Carmen", "o", "#00818b"),
    "Cozumel": ("Cozumel", "s", "#d56b29"),
    "Tuxpan": ("Tuxpan", "^", "#7352ab"),
}
DEPTHS = (5, 20, 40)
INK = "#182f37"
# Fixed, descriptive examples in manuscript order. Values come from the CSVs.
EXAMPLES = [
    ("Kaiju", "Cozumel", cm, "665467") for cm in DEPTHS
] + [
    ("Kaiju", "Carmen", 40, "424902"),
    ("Kaiju", "Tuxpan", 5, "64178"),
    ("MAG", "Cozumel", 20, "CZ_CZ5_3_MetaBAT2_bin.79_sub"),
]
KEY = ["catalogo", "sitio", "cm", "id"]


def trajectory(ax, data, column, site, cm, limits, ticks):
    """Display single profiles and join stage means, omitting the C reference."""
    rows = data.loc[(data.sitio == site) & (data.cm == cm)].sort_values("perfil")
    grouped = rows.groupby("estadio")[column]
    counts = {"D": 1, "E": 1, "I": 1 if site == "Tuxpan" else 2, "A": 1, "C": 1}
    if (grouped.size().to_dict() != counts or rows.perfil.duplicated().any()
            or not np.isfinite(rows[column]).all() or not np.isclose(grouped.mean()["C"], 0)):
        raise ValueError(f"Unexpected profile structure for {column}, {site}, {cm} cm")
    if not rows[column][rows.estadio != "C"].between(*limits).all():
        raise ValueError(f"Values outside manuscript scale for {column}, {site}, {cm} cm")
    means = grouped.mean().loc[STAGES].to_numpy()
    ax.set(xlim=(-.25, 3.25), ylim=limits, yticks=ticks)
    ax.set_xticks(range(4), STAGES)
    ax.tick_params(length=0, colors="#38535d", labelsize=8.2, pad=2)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set(color="#8fa7ac", linewidth=.55)
    ax.grid(axis="y", color="#dae2e5", lw=.55)
    if column == "log2_relativo":
        ax.axhline(0, color="#0072a4", lw=1.05, ls=(0, (3, 2)))
    ax.plot(range(4), means, color=INK, lw=1.2)
    for x, (stage, color) in enumerate(zip(STAGES, STAGE_COLORS)):
        values = grouped.get_group(stage).to_numpy()
        positions = [x]
        if len(values) == 2:
            positions = [x - .07, x + .07]
            ax.hlines(means[x], x - .14, x + .14, color=INK, lw=1.9, zorder=3)
        ax.scatter(positions, values, marker=SITES[site][1],
                   s={5: 32, 20: 41, 40: 49}[cm], facecolor=color,
                   edgecolor=INK, linewidth=.65, zorder=4, clip_on=False)
    return means


def distances(data):
    fig = plt.figure(figsize=(7.5, 7.5 * 1999 / 2048))
    for i, (site, (title, _, color)) in enumerate(SITES.items()):
        top = .985 - .337 * i
        fig.text(.001, top, "ABC"[i], fontsize=12, weight="bold", va="center")
        fig.text(.032, top, title, color=color, fontsize=9.6, weight="bold", va="center")
        if i:
            fig.add_artist(Line2D([0, 1], [top + .034] * 2, color="#aabfc4", lw=.6))
        for j, cm in enumerate(DEPTHS):
            left = .149 + .293 * j
            fig.text(left + .125, top, f"{cm} cm", ha="center", va="center",
                     weight="bold", fontsize=10)
            for row, (column, label, limits, ticks) in enumerate([
                ("Kaiju", "Kaiju", (49, 132), (60, 90, 120)),
                ("MAG", "MAGs", (52, 170), (70, 110, 150)),
            ]):
                bottom = top - .127 - .138 * row
                if not j:
                    fig.text(.001, bottom + .0475, label, va="center",
                             fontsize=10, weight="bold")
                ax = fig.add_axes([left, bottom, .25, .095])
                trajectory(ax, data, column, site, cm, limits, ticks)
    return fig


def examples(patterns, profiles):
    patterns = patterns.set_index(KEY, verify_integrity=True)
    profiles = profiles.set_index(KEY).sort_index()
    fig = plt.figure(figsize=(7.5, 7.5 * 1175 / 2048))
    fig.text(.018, .48, "log₂ (sample proportion / conserved proportion)",
             rotation=90, ha="center", va="center", fontsize=9.5)
    for i, key in enumerate(EXAMPLES):
        catalog, site, cm, _ = key
        pattern = patterns.loc[key]
        rows = profiles.loc[key].reset_index()
        name = pattern.nombre
        if catalog == "Kaiju":
            genus, species = name.split(maxsplit=1)
            name = f"{genus[0]}. {species}"
        else:
            name = name.removeprefix("g: ")
        top = .97 - .49 * (i // 3)
        left = .089 + .316 * (i % 3)
        fig.text(left - .037, top, "ABCDEF"[i], fontsize=12, weight="bold", va="center")
        fig.text(left + .131, top, name, fontsize=10, style="italic", va="center", ha="center")
        fig.text(left + .131, top - .055, f"{site}  ·  {cm} cm  ·  {catalog}",
                 fontsize=8.8, weight="bold", color=SITES[site][2], ha="center", va="center")
        ax = fig.add_axes([left, top - .407, .262, .32])
        means = trajectory(ax, rows, "log2_relativo", site, cm, (-4.45, 7.05), range(-4, 7, 2))
        expected = [pattern[f"log2_{stage}"] for stage in STAGES]
        np.testing.assert_allclose(means, expected, atol=1e-10, err_msg=str(key))
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--a35", type=Path, required=True, help="Stage 35 output directory")
    parser.add_argument("--a36", type=Path, required=True, help="Stage 36 output directory")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    args = parser.parse_args()
    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK, "pdf.fonttype": 42})
    community = pd.read_csv(args.a36 / "01_perfiles_ambiente.csv")
    patterns = pd.read_csv(args.a35 / "04_patrones.csv", dtype={"id": str})
    profiles = pd.read_csv(args.a35 / "10_perfiles.csv.gz", dtype={"id": str})
    figures = {"Figure_S9": distances(community), "Figure_S10": examples(patterns, profiles)}
    args.out.mkdir(parents=True, exist_ok=False)
    for name, fig in figures.items():
        fig.savefig(args.out / f"{name}.pdf", metadata={"CreationDate": None})
        fig.savefig(args.out / f"{name}.png", dpi=600)
        plt.close(fig)


if __name__ == "__main__":
    main()
