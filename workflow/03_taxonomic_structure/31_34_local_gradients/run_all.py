"""Build and validate the local MAG and Kaiju gradients from quantified inputs."""

import argparse
import json
import subprocess
import sys
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import pandas as pd
from trends import ROOT, check_inputs, design
from validate import validate

HERE = Path(__file__).resolve().parent


def run(script, destination, *arguments):
    print(f"Running {script} -> {destination.name}", flush=True)
    command = [sys.executable, str(HERE / script), *map(str, arguments), "--out", str(destination)]
    log = destination.with_suffix(".log")
    with log.open("x", encoding="utf-8") as stream:
        try:
            subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)
        except subprocess.CalledProcessError as exc:
            raise SystemExit(f"{script} failed. See {log}") from exc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mags", type=Path, required=True, help="Directory of analysis 31 inputs")
    parser.add_argument("--kaiju", type=Path, required=True, help="Directory of analysis 32 inputs")
    parser.add_argument("--out", type=Path, help="New output directory, default under local_runs")
    parser.add_argument("--check-inputs", action="store_true", help="Validate inputs and exit")
    args = parser.parse_args()
    check_inputs(args.mags, "MAG")
    check_inputs(args.kaiju, "species")
    pd.testing.assert_frame_equal(design(args.mags), design(args.kaiju))
    print("Verified checksums and design for both catalogues.", flush=True)
    if args.check_inputs:
        return

    stamp = datetime.now(ZoneInfo("America/Mexico_City")).strftime("%Y%m%d_%H%M%S")
    out = args.out or ROOT / "local_runs" / f"34_local_gradients_{stamp}"
    if out.exists():
        parser.error(f"Choose a fresh output directory. Already exists: {out}")
    out.mkdir(parents=True)
    stages = [
        ("31_local_MAG_trends", args.mags, "MAG"),
        ("32_local_Kaiju_trends", args.kaiju, "species"),
    ]
    names = [a[0] for a in stages] + ["33_evaluate_gradient", "34_integrate"]
    folders = [out / f"{name}_{stamp}" for name in names]
    for (name, inputs, layer), folder in zip(stages, folders[:2], strict=True):
        run(name + ".py", folder, "--inputs", inputs)
        validate(inputs, folder, layer)

    results = ["--mag-results", folders[0], "--kaiju-results", folders[1]]
    run("33_evaluate_gradient.py", folders[2], "--mags", args.mags, "--kaiju", args.kaiju, *results)
    run("34_integrate.py", folders[3], *results)
    summary = {
        "status": "COMPLETED",
        "outputs": {name: path.name for name, path in zip(names, folders, strict=True)},
    }
    (out / "run_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("Complete. Integrated tables and figures:", folders[3])


if __name__ == "__main__":
    main()
