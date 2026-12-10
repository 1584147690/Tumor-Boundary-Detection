#!/usr/bin/env python3
"""Run Visium HD 8 µm RCTD deconvolution and tumor boundary detection."""

import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

from prepare_positions import prepare_positions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True, help="Output sample identifier")
    parser.add_argument("--binned-root", type=Path, required=True, help="Space Ranger square_008um directory")
    parser.add_argument("--reference-h5", type=Path, required=True, help="Annotated reference raw counts in 10x HDF5 format")
    parser.add_argument("--reference-annotations", type=Path, required=True, help="Reference TSV with barcode, cell_type, nUMI")
    parser.add_argument("--output-dir", type=Path, required=True, help="New directory for one sample")
    parser.add_argument("--cores", type=int, default=4, help="RCTD workers (default: 4)")
    parser.add_argument("--rscript", default="Rscript", help="Rscript executable for the Bioconductor environment")
    args = parser.parse_args()

    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.sample):
        parser.error("--sample must start with a letter or digit and contain only letters, digits, _, ., or -")
    if args.cores < 1:
        parser.error("--cores must be positive")
    rscript = shutil.which(args.rscript)
    if not rscript:
        parser.error(f"Rscript executable not found: {args.rscript}")

    spatial = args.binned_root / "spatial"
    matrix = args.binned_root / "filtered_feature_bc_matrix.h5"
    required = [
        matrix, spatial / "tissue_positions.parquet", spatial / "tissue_hires_image.png",
        spatial / "scalefactors_json.json", args.reference_h5, args.reference_annotations,
    ]
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        parser.error("Missing inputs:\n  " + "\n  ".join(missing))

    scripts = Path(__file__).resolve().parent
    try:
        args.output_dir.mkdir(parents=True)
    except FileExistsError:
        parser.error(f"--output-dir already exists: {args.output_dir}")
    rctd = args.output_dir / "rctd"
    prepare_positions(args.sample, args.binned_root, rctd)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    commands = [
        [rscript, "--vanilla", scripts / "run_rctd.R", args.sample, rctd, matrix,
         args.reference_h5, args.reference_annotations, args.cores],
        [sys.executable, scripts / "run_tumor_boundary.py", "--sample", args.sample,
         "--rctd-root", rctd, "--spatial-dir", spatial, "--output-dir", args.output_dir / "tumor_boundary"],
    ]
    for command in commands:
        result = subprocess.run(list(map(str, command)), env=env)
        if result.returncode:
            raise SystemExit(result.returncode)


if __name__ == "__main__":
    main()
