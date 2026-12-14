"""Produce the two integrated tables, diagnostics and four local figures."""

import argparse
from pathlib import Path

import pandas as pd
from render34 import render
from tables34 import export_tables


def integrate(mag_results, kaiju_results, out):
    if not __debug__:
        raise RuntimeError("Run without Python optimization to enable numerical checks")
    sources = [folder / "reference_four_groups" for folder in (mag_results, kaiju_results)]
    matched = []
    for source in sources:
        obs = pd.read_csv(source / "community_distance_observations.csv")
        keys = ["sample_id", "profile_id", "locality", "depth_cm", "stage", "reference_sample_id"]
        matched.append(obs[keys].set_index("sample_id", verify_integrity=True).sort_index())
    pd.testing.assert_frame_equal(*matched)
    if len(matched[0]) != 42 or matched[0].reference_sample_id.nunique() != 9:
        raise ValueError("Unexpected gradient or reference sample count")
    out.mkdir(parents=True, exist_ok=False)
    export_tables(*sources, out)
    render(*sources, out)
    print("Tables and figures written to", out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("mag-results", "kaiju-results", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    integrate(**vars(parser.parse_args()))
