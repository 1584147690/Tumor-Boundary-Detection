#!/usr/bin/env python3
"""Expand high-confidence Tumor seeds with Otsu and retain seed-connected regions."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from scipy import ndimage


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--sample", required=True)
parser.add_argument("--seed-dir", required=True, type=Path)
parser.add_argument("--output-dir", required=True, type=Path)
args = parser.parse_args()
OUTPUT = args.output_dir
OUTPUT.mkdir(parents=True, exist_ok=True)
BIN_SIZE_UM = 8.0
PERIPHERY_DISTANCE_UM = 50.0
CONNECTIVITY = ndimage.generate_binary_structure(2, 2)


def threshold_otsu(values, bins=256):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if values.size < 2 or np.allclose(values.min(), values.max()):
        raise ValueError("Otsu requires a non-constant continuous score distribution")
    hist, edges = np.histogram(values, bins=bins, range=(values.min(), values.max()))
    centers = (edges[:-1] + edges[1:]) / 2
    weight1 = np.cumsum(hist)
    weight2 = np.cumsum(hist[::-1])[::-1]
    mean1 = np.cumsum(hist * centers) / np.maximum(weight1, 1)
    mean2 = (np.cumsum((hist * centers)[::-1]) / np.maximum(weight2[::-1], 1))[::-1]
    between = weight1[:-1] * weight2[1:] * (mean1[:-1] - mean2[1:]) ** 2
    return float(centers[int(np.nanargmax(between))])


def bool_values(series):
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False).to_numpy(bool)
    return series.astype(str).str.strip().str.lower().isin(["true", "t", "1"]).to_numpy()


def analyze_sample(sample, seed_dir):
    calls_path = seed_dir / f"{sample}_3component_beta_mixture_posterior099_tumor_calls.csv.gz"
    calls = pd.read_csv(
        calls_path,
        usecols=[
            "barcode",
            "array_row",
            "array_col",
            "smoothed_malignant_share",
            "beta_mixture_eligible",
            "spatial_class",
        ],
    )
    calls["array_row"] = calls["array_row"].astype(int)
    calls["array_col"] = calls["array_col"].astype(int)

    row_min = int(calls["array_row"].min())
    col_min = int(calls["array_col"].min())
    rr = calls["array_row"].to_numpy(int) - row_min
    cc = calls["array_col"].to_numpy(int) - col_min
    shape = (rr.max() + 1, cc.max() + 1)

    tissue_grid = np.zeros(shape, dtype=bool)
    eligible_grid = np.zeros(shape, dtype=bool)
    score_grid = np.full(shape, np.nan, dtype=np.float32)
    seed_grid = np.zeros(shape, dtype=bool)
    tissue_grid[rr, cc] = True

    eligible = bool_values(calls["beta_mixture_eligible"])
    scores = calls["smoothed_malignant_share"].to_numpy(float)
    finite = np.isfinite(scores)
    eligible_grid[rr[eligible], cc[eligible]] = True
    score_grid[rr[finite], cc[finite]] = scores[finite]

    # The stored Tumor class is the spatially filtered posterior>=0.99 seed
    # region from the original Beta-mixture analysis.
    seed = calls["spatial_class"].eq("Tumor").to_numpy()
    seed_grid[rr[seed], cc[seed]] = True

    otsu_threshold = threshold_otsu(scores[eligible & finite])
    otsu_candidate = eligible_grid & np.isfinite(score_grid) & (score_grid >= otsu_threshold)
    # Guarantee that every original high-confidence seed remains represented.
    otsu_candidate = (otsu_candidate | seed_grid) & tissue_grid
    otsu_candidate = ndimage.binary_closing(
        otsu_candidate,
        structure=CONNECTIVITY,
        iterations=1,
    ) & tissue_grid

    labels, n_labels = ndimage.label(otsu_candidate, structure=CONNECTIVITY)
    seed_labels = np.unique(labels[seed_grid & (labels > 0)])
    seeded_tumor_grid = np.isin(labels, seed_labels) & tissue_grid
    if not seeded_tumor_grid.any():
        raise RuntimeError(f"{sample}: no Otsu component overlapped a high-confidence seed")

    expanded_grid = seeded_tumor_grid & ~seed_grid
    distance_to_tumor = ndimage.distance_transform_edt(
        ~seeded_tumor_grid,
        sampling=(BIN_SIZE_UM, BIN_SIZE_UM),
    )
    periphery_grid = (
        tissue_grid
        & ~seeded_tumor_grid
        & (distance_to_tumor <= PERIPHERY_DISTANCE_UM)
    )

    spatial_class = np.full(len(calls), "Other tissue", dtype=object)
    spatial_class[periphery_grid[rr, cc]] = "Tumor periphery"
    spatial_class[expanded_grid[rr, cc]] = "Otsu-expanded Tumor"
    spatial_class[seed_grid[rr, cc]] = "High-confidence Tumor seed"
    output_calls = calls.copy()
    output_calls["seeded_otsu_threshold"] = otsu_threshold
    output_calls["seeded_otsu_spatial_class"] = spatial_class
    output_calls.to_csv(
        OUTPUT / f"{sample}_seeded_Otsu_tumor_calls.csv.gz",
        index=False,
    )

    class_grid = np.full(shape, np.nan, dtype=float)
    class_grid[tissue_grid] = 0.0
    class_grid[periphery_grid] = 1.0
    class_grid[expanded_grid] = 2.0
    class_grid[seed_grid] = 3.0
    counts = {
        "Other tissue": int(np.count_nonzero(spatial_class == "Other tissue")),
        "Tumor periphery": int(np.count_nonzero(spatial_class == "Tumor periphery")),
        "Otsu-expanded Tumor": int(np.count_nonzero(spatial_class == "Otsu-expanded Tumor")),
        "High-confidence Tumor seed": int(np.count_nonzero(spatial_class == "High-confidence Tumor seed")),
    }

    cmap = ListedColormap(["#D9D9D9", "#64B5F6", "#FF9E95", "#D7191C"])
    cmap.set_bad("white")
    height, width = shape
    aspect_ratio = height / max(width, 1)
    fig_width = 8.4
    fig_height = float(np.clip(fig_width * aspect_ratio + 1.3, 7.0, 13.5))
    fig, ax = plt.subplots(figsize=(fig_width, fig_height), dpi=300)
    ax.imshow(
        np.ma.masked_invalid(class_grid),
        origin="upper",
        interpolation="none",
        cmap=cmap,
        vmin=-0.5,
        vmax=3.5,
        aspect="equal",
    )
    # Draw the outer boundary of the final seeded-Otsu Tumor region.
    ax.contour(
        seeded_tumor_grid.astype(float),
        levels=[0.5],
        colors=["#6A1B1A"],
        linewidths=0.55,
    )
    # Match the BANKSY domain orientation by reversing only x.
    ax.set_xlim(width - 0.5, -0.5)
    ax.set_ylim(height - 0.5, -0.5)
    ax.set_title(
        f"{sample}: high-confidence-seeded Otsu Tumor region\n"
        f"Otsu threshold = {otsu_threshold:.3f}; periphery = 50 µm",
        fontsize=12.2,
        fontweight="bold",
        loc="left",
        pad=8,
    )
    ax.axis("off")
    ax.legend(
        handles=[
            Patch(
                facecolor="#D7191C",
                label="High-confidence Tumor seed (n={:,})".format(
                    counts["High-confidence Tumor seed"]
                ),
            ),
            Patch(
                facecolor="#FF9E95",
                label="Additional Otsu-expanded Tumor (n={:,})".format(
                    counts["Otsu-expanded Tumor"]
                ),
            ),
            Patch(
                facecolor="#64B5F6",
                label="Tumor periphery (n={:,})".format(counts["Tumor periphery"]),
            ),
            Patch(
                facecolor="#D9D9D9",
                label="Other tissue (n={:,})".format(counts["Other tissue"]),
            ),
        ],
        loc="upper left",
        bbox_to_anchor=(0.0, -0.012),
        frameon=False,
        fontsize=8.0,
        ncol=1,
        borderaxespad=0,
    )
    fig.tight_layout(rect=(0, 0.10, 1, 1))
    figure_path = OUTPUT / f"{sample}_seeded_Otsu_Tumor_spatial.png"
    fig.savefig(figure_path, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    final_tumor_bins = int(seeded_tumor_grid[rr, cc].sum())
    return {
        "sample": sample,
        "otsu_threshold": otsu_threshold,
        "n_eligible_bins": int(eligible.sum()),
        "n_high_confidence_seed_bins": counts["High-confidence Tumor seed"],
        "n_additional_otsu_expanded_tumor_bins": counts["Otsu-expanded Tumor"],
        "n_final_seeded_otsu_tumor_bins": final_tumor_bins,
        "n_tumor_periphery_bins": counts["Tumor periphery"],
        "n_other_tissue_bins": counts["Other tissue"],
        "n_otsu_candidate_components": int(n_labels),
        "n_seed_connected_components_retained": int(len(seed_labels)),
        "output_figure": str(figure_path),
    }


summary = [analyze_sample(args.sample, args.seed_dir)]
pd.DataFrame(summary).to_csv(OUTPUT / "seeded_Otsu_tumor_region_summary.csv", index=False)
print(pd.DataFrame(summary).to_string(index=False))
