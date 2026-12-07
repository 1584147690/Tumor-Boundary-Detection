#!/usr/bin/env python3
"""Overlay seeded-Otsu final Tumor outer boundaries on Space Ranger H&E images."""

import argparse
from pathlib import Path
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--sample", required=True)
parser.add_argument("--root", required=True, type=Path, help="RCTD directory containing inputs/")
parser.add_argument("--spatial-dir", required=True, type=Path, help="Space Ranger 8 µm spatial folder")
parser.add_argument("--mask-dir", required=True, type=Path)
parser.add_argument("--output-dir", required=True, type=Path)
args = parser.parse_args()
OUTPUT = args.output_dir
OUTPUT.mkdir(parents=True, exist_ok=True)

def process_sample(sample, root, mask_dir, spatial):
    labels = pd.read_csv(
        mask_dir / f"{sample}_seeded_Otsu_tumor_calls.csv.gz",
        usecols=["barcode", "seeded_otsu_spatial_class"],
    )
    positions = pd.read_csv(
        root / "inputs" / f"{sample}_tissue_positions.csv.gz",
        usecols=[
            "barcode",
            "array_row",
            "array_col",
            "pxl_row_in_fullres",
            "pxl_col_in_fullres",
        ],
    )
    data = positions.merge(labels, on="barcode", how="left", validate="one_to_one")
    if data["seeded_otsu_spatial_class"].isna().any():
        raise ValueError(f"{sample}: missing seeded-Otsu labels after barcode merge")

    row0 = int(data["array_row"].min())
    col0 = int(data["array_col"].min())
    rr = data["array_row"].to_numpy(int) - row0
    cc = data["array_col"].to_numpy(int) - col0
    shape = (rr.max() + 1, cc.max() + 1)
    tumor = data["seeded_otsu_spatial_class"].isin(
        ["High-confidence Tumor seed", "Otsu-expanded Tumor"]
    ).to_numpy()
    tumor_grid = np.zeros(shape, dtype=bool)
    tumor_grid[rr[tumor], cc[tumor]] = True

    # Fill internal holes only for extracting uncluttered external contours.
    # The underlying seeded-Otsu Tumor calls remain unchanged.
    contour_mask = ndimage.binary_fill_holes(tumor_grid)
    contour_fig, contour_ax = plt.subplots()
    contour_set = contour_ax.contour(contour_mask.astype(float), levels=[0.5])
    contours = [
        segment[:, [1, 0]]
        for segment in contour_set.allsegs[0]
        if len(segment) >= 3
    ]
    plt.close(contour_fig)
    if not contours:
        raise RuntimeError(f"{sample}: no Tumor boundary contour was generated")

    row_to_y = data.groupby("array_row")["pxl_row_in_fullres"].median().sort_index()
    col_to_x = data.groupby("array_col")["pxl_col_in_fullres"].median().sort_index()
    grid_rows = row_to_y.index.to_numpy(float) - row0
    fullres_y = row_to_y.to_numpy(float)
    grid_cols = col_to_x.index.to_numpy(float) - col0
    fullres_x = col_to_x.to_numpy(float)

    with open(spatial / "scalefactors_json.json") as handle:
        hires_scale = float(json.load(handle)["tissue_hires_scalef"])
    he = Image.open(spatial / "tissue_hires_image.png").convert("RGB")

    def contour_xy(contour):
        y = np.interp(contour[:, 0], grid_rows, fullres_y) * hires_scale
        x = np.interp(contour[:, 1], grid_cols, fullres_x) * hires_scale
        return x, y

    boundary_rows = []
    for boundary_id, contour in enumerate(contours, start=1):
        x, y = contour_xy(contour)
        boundary_rows.append(pd.DataFrame({
            "sample": sample,
            "boundary_id": boundary_id,
            "point_order": np.arange(len(x)),
            "x_hires": x,
            "y_hires": y,
            "x_fullres": x / hires_scale,
            "y_fullres": y / hires_scale,
        }))
    pd.concat(boundary_rows, ignore_index=True).to_csv(
        OUTPUT / f"{sample}_seeded_Otsu_Tumor_boundary_coordinates.csv",
        index=False,
    )

    x_hires = data["pxl_col_in_fullres"].to_numpy(float) * hires_scale
    y_hires = data["pxl_row_in_fullres"].to_numpy(float) * hires_scale
    margin = 40.0
    xmin = max(0.0, float(x_hires.min() - margin))
    xmax = min(float(he.width), float(x_hires.max() + margin))
    ymin = max(0.0, float(y_hires.min() - margin))
    ymax = min(float(he.height), float(y_hires.max() + margin))

    capture_width = xmax - xmin
    capture_height = ymax - ymin
    aspect_ratio = capture_height / max(capture_width, 1.0)
    fig_width = 8.5
    fig_height = float(np.clip(fig_width * aspect_ratio + 0.7, 7.0, 14.5))
    fig, ax = plt.subplots(figsize=(fig_width, fig_height), dpi=300)
    ax.imshow(he)
    for contour in contours:
        x, y = contour_xy(contour)
        # Cyan halo remains visible against both eosin-rich and pale regions;
        # the dark inner line provides the precise boundary position.
        ax.plot(
            x,
            y,
            color="#00E5FF",
            linewidth=2.5,
            solid_joinstyle="round",
            solid_capstyle="round",
        )
        ax.plot(
            x,
            y,
            color="#7A0019",
            linewidth=0.9,
            solid_joinstyle="round",
            solid_capstyle="round",
        )
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymax, ymin)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(
        f"{sample} | seeded-Otsu Tumor boundary on H&E",
        fontsize=12.5,
        pad=7,
    )
    fig.tight_layout()
    output_path = OUTPUT / f"{sample}_seeded_Otsu_Tumor_boundary_on_HE.png"
    fig.savefig(output_path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return {
        "sample": sample,
        "n_final_tumor_bins": int(tumor.sum()),
        "n_outer_boundaries": len(contours),
        "hires_scale": hires_scale,
        "output_figure": str(output_path),
    }


summary = [process_sample(args.sample, args.root, args.mask_dir, args.spatial_dir)]
pd.DataFrame(summary).to_csv(
    OUTPUT / "seeded_Otsu_HE_boundary_summary.csv",
    index=False,
)
print(pd.DataFrame(summary).to_string(index=False))
