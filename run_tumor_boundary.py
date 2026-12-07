#!/usr/bin/env python3
"""Run the tumor seed, seeded-Otsu mask, and H&E contour stages for one sample."""

import argparse
import os
from pathlib import Path
import re
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True, help="Sample name used in the RCTD filenames")
    parser.add_argument("--rctd-root", required=True, type=Path)
    parser.add_argument("--spatial-dir", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path, help="Output directory for this sample")
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.sample):
        parser.error("--sample must start with a letter or digit and contain only letters, digits, _, ., or -")

    sample = args.sample
    rctd = args.rctd_root
    spatial = args.spatial_dir
    output = args.output_dir
    required_inputs = (
        rctd / "results" / f"{sample}_RCTD_weights_full.csv.gz",
        rctd / "results" / f"{sample}_RCTD_result_coordinates.csv.gz",
        rctd / "inputs" / f"{sample}_tissue_positions.csv.gz",
        spatial / "scalefactors_json.json",
        spatial / "tissue_hires_image.png",
    )
    missing = [str(path) for path in required_inputs if not path.is_file()]
    if missing:
        parser.error("Missing input files:\n  " + "\n  ".join(missing))

    seed_dir = output / "seeds"
    mask_dir = output / "mask"
    stages = (
        ("continuous_beta_mixture_tumor_map.py", "--root", rctd, "--output-dir", seed_dir),
        ("plot_seeded_otsu_tumor_regions.py", "--seed-dir", seed_dir, "--output-dir", mask_dir),
        ("plot_seeded_otsu_boundaries_on_he.py", "--root", rctd, "--mask-dir", mask_dir,
         "--spatial-dir", spatial, "--output-dir", output / "he_boundaries"),
    )
    scripts = Path(__file__).resolve().parent
    env = dict(os.environ, MPLBACKEND="Agg")
    for script, *options in stages:
        result = subprocess.run(
            [sys.executable, str(scripts / script), "--sample", sample, *map(str, options)],
            env=env,
        )
        if result.returncode:
            raise SystemExit(result.returncode)


if __name__ == "__main__":
    main()
