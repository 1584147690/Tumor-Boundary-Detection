"""Export all in-tissue 8 um positions and check exact agreement with matrix barcodes."""

import argparse
import json
from pathlib import Path

import h5py
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sample")
    parser.add_argument("binned_root", type=Path)
    parser.add_argument("rctd_root", type=Path)
    args = parser.parse_args()

    prepare_positions(args.sample, args.binned_root, args.rctd_root)


def prepare_positions(sample, binned_root, rctd_root):
    spatial = binned_root / "spatial"
    scale_factors = json.loads((spatial / "scalefactors_json.json").read_text(encoding="utf-8"))
    if float(scale_factors.get("bin_size_um", 0)) != 8.0:
        raise ValueError("Expected a Space Ranger 8 µm bin directory")
    positions = pd.read_parquet(spatial / "tissue_positions.parquet")
    tissue = positions.loc[positions["in_tissue"] == 1].copy()
    with h5py.File(binned_root / "filtered_feature_bc_matrix.h5") as matrix:
        barcodes = pd.Index(matrix["matrix/barcodes"].asstr()[:])
        genes, bins = map(int, matrix["matrix/shape"][:])
    if (
        not tissue["barcode"].is_unique
        or not barcodes.is_unique
        or len(tissue) != len(barcodes)
        or bins != len(barcodes)
        or not tissue["barcode"].isin(barcodes).all()
    ):
        raise ValueError("The complete in-tissue position set differs from the filtered matrix barcode set")
    coordinate_columns = ["array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]
    if tissue[coordinate_columns].isna().any().any() or tissue.duplicated(["array_row", "array_col"]).any():
        raise ValueError("In-tissue spatial coordinates contain missing or duplicate grid positions")
    inputs = rctd_root / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    tissue.to_csv(inputs / f"{sample}_tissue_positions.csv.gz", index=False)
    summary = {
        "sample": sample,
        "spatial_source": str(binned_root),
        "bin_size_um": 8,
        "selection_rule": "All positions with in_tissue == 1",
        "tissue_bins": bins,
        "matrix_genes": genes,
        "exact_barcode_set_match": True,
    }
    (inputs / "spatial_input_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
