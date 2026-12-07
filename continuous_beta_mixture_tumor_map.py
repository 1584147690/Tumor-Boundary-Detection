#!/usr/bin/env python3
"""Continuous-weight Tumor map using a strict three-component Beta mixture."""

import argparse
from pathlib import Path
import json

import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from scipy import ndimage, optimize
from scipy.special import betaln, logsumexp


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--sample", required=True)
parser.add_argument("--root", required=True, type=Path, help="RCTD directory containing inputs/ and results/")
parser.add_argument("--output-dir", required=True, type=Path)
args = parser.parse_args()

ROOT = args.root
RESULTS = ROOT / "results"
OUTPUT = args.output_dir
OUTPUT.mkdir(parents=True, exist_ok=True)
SAMPLE = args.sample

SIGMA_BINS = 2.0
BIN_SIZE_UM = 8.0
MIN_HEPATOCYTE_SIGNAL = 0.10
MIN_TUMOR_POSTERIOR = 0.99
MIN_COMPONENT_BINS = 1000
CLOSING_ITERATIONS = 1
PERIPHERY_DISTANCE_UM = 50.0


def threshold_otsu(values, bins=256):
    """Report-only comparator; never used for Tumor classification."""
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    hist, edges = np.histogram(values, bins=bins, range=(values.min(), values.max()))
    centers = (edges[:-1] + edges[1:]) / 2
    weight1 = np.cumsum(hist)
    weight2 = np.cumsum(hist[::-1])[::-1]
    mean1 = np.cumsum(hist * centers) / np.maximum(weight1, 1)
    mean2 = (np.cumsum((hist * centers)[::-1]) / np.maximum(weight2[::-1], 1))[::-1]
    variance = weight1[:-1] * weight2[1:] * (mean1[:-1] - mean2[1:]) ** 2
    return float(centers[int(np.nanargmax(variance))])


def beta_log_pdf(x, alpha, beta):
    return (
        (alpha - 1.0) * np.log(x)
        + (beta - 1.0) * np.log1p(-x)
        - betaln(alpha, beta)
    )


def moment_start(x, weights):
    total = weights.sum()
    mean = float(np.dot(weights, x) / total)
    variance = float(np.dot(weights, (x - mean) ** 2) / total)
    mean = float(np.clip(mean, 1e-3, 1 - 1e-3))
    variance = max(variance, 1e-5)
    concentration = mean * (1 - mean) / variance - 1.0
    concentration = float(np.clip(concentration, 0.2, 500.0))
    return max(mean * concentration, 0.05), max((1 - mean) * concentration, 0.05)


def optimize_beta_component(x, weights, start):
    sum_weights = float(weights.sum())
    sum_log_x = float(np.dot(weights, np.log(x)))
    sum_log_1mx = float(np.dot(weights, np.log1p(-x)))

    def objective(log_params):
        alpha, beta = np.exp(log_params)
        value = (
            (alpha - 1.0) * sum_log_x
            + (beta - 1.0) * sum_log_1mx
            - sum_weights * betaln(alpha, beta)
        )
        return -float(value)

    fit = optimize.minimize(
        objective,
        np.log(np.asarray(start, dtype=float)),
        method="L-BFGS-B",
        bounds=[(np.log(0.05), np.log(1000.0))] * 2,
    )
    if not fit.success:
        return start
    alpha, beta = np.exp(fit.x)
    return float(alpha), float(beta)


def fit_beta_mixture(values, n_components, max_iter=300, tolerance=1e-7):
    x = np.clip(np.asarray(values, dtype=float), 1e-5, 1 - 1e-5)
    order_index = np.argsort(x, kind="mergesort")
    initial_labels = np.empty(len(x), dtype=int)
    initial_labels[order_index] = np.minimum(
        np.arange(len(x), dtype=int) * n_components // len(x),
        n_components - 1,
    )
    hard = np.column_stack([
        (initial_labels == k).astype(float) for k in range(n_components)
    ])
    if np.any(hard.sum(axis=0) == 0):
        raise RuntimeError("Beta-mixture initialization failed: empty component")

    params = [moment_start(x, hard[:, k]) for k in range(n_components)]
    proportions = hard.mean(axis=0)
    previous_log_likelihood = -np.inf

    for iteration in range(1, max_iter + 1):
        log_joint = np.column_stack([
            np.log(max(proportions[k], 1e-12))
            + beta_log_pdf(x, params[k][0], params[k][1])
            for k in range(n_components)
        ])
        log_norm = logsumexp(log_joint, axis=1)
        responsibilities = np.exp(log_joint - log_norm[:, None])
        log_likelihood = float(log_norm.sum())

        proportions = responsibilities.mean(axis=0)
        updated = []
        for k in range(n_components):
            start = moment_start(x, responsibilities[:, k])
            updated.append(optimize_beta_component(x, responsibilities[:, k], start))
        params = updated

        if np.isfinite(previous_log_likelihood):
            relative_change = abs(log_likelihood - previous_log_likelihood) / max(
                1.0, abs(previous_log_likelihood)
            )
            if relative_change < tolerance:
                break
        previous_log_likelihood = log_likelihood

    means = np.array([a / (a + b) for a, b in params])
    order = np.argsort(means)
    params = [params[i] for i in order]
    proportions = proportions[order]
    means = means[order]

    log_joint = np.column_stack([
        np.log(max(proportions[k], 1e-12))
        + beta_log_pdf(x, params[k][0], params[k][1])
        for k in range(n_components)
    ])
    final_log_norm = logsumexp(log_joint, axis=1)
    responsibilities = np.exp(log_joint - final_log_norm[:, None])
    final_log_likelihood = float(final_log_norm.sum())
    return {
        "params": params,
        "proportions": proportions,
        "means": means,
        "posterior_high": responsibilities[:, -1],
        "iterations": iteration,
        "log_likelihood": final_log_likelihood,
        "bic": float(
            -2.0 * final_log_likelihood
            + (3 * n_components - 1) * np.log(len(x))
        ),
        "n_components": int(n_components),
    }


def remove_small_components(mask, min_size):
    structure = ndimage.generate_binary_structure(2, 2)
    labels, n_labels = ndimage.label(mask, structure=structure)
    if n_labels == 0:
        return mask
    sizes = np.bincount(labels.ravel())
    keep = sizes >= min_size
    keep[0] = False
    return keep[labels]


weights = pd.read_csv(RESULTS / f"{SAMPLE}_RCTD_weights_full.csv.gz")
coords = pd.read_csv(RESULTS / f"{SAMPLE}_RCTD_result_coordinates.csv.gz")
positions = pd.read_csv(ROOT / "inputs" / f"{SAMPLE}_tissue_positions.csv.gz")
rctd = coords.merge(
    weights[["barcode", "malignant_hepatocyte", "nonmalignant_hepatocyte"]],
    on="barcode",
    validate="one_to_one",
)
data = positions.merge(rctd, on="barcode", how="left", validate="one_to_one")

valid = data["malignant_hepatocyte"].notna().to_numpy()
row0 = int(data.array_row.min())
col0 = int(data.array_col.min())
rr = (data.array_row.astype(int) - row0).to_numpy()
cc = (data.array_col.astype(int) - col0).to_numpy()
shape = (rr.max() + 1, cc.max() + 1)

malignant_grid = np.zeros(shape, dtype=np.float32)
nonmalignant_grid = np.zeros(shape, dtype=np.float32)
tissue_grid = np.zeros(shape, dtype=bool)
observed_grid = np.zeros(shape, dtype=bool)
malignant_grid[rr[valid], cc[valid]] = data.loc[valid, "malignant_hepatocyte"].to_numpy(np.float32)
nonmalignant_grid[rr[valid], cc[valid]] = data.loc[valid, "nonmalignant_hepatocyte"].to_numpy(np.float32)
tissue_grid[rr, cc] = True
observed_grid[rr[valid], cc[valid]] = True

smoothed_malignant = ndimage.gaussian_filter(malignant_grid, sigma=SIGMA_BINS)
smoothed_nonmalignant = ndimage.gaussian_filter(nonmalignant_grid, sigma=SIGMA_BINS)
score_grid = smoothed_malignant / (
    smoothed_malignant + smoothed_nonmalignant + 1e-6
)

raw_hepatocyte_signal = np.full(len(data), np.nan, dtype=float)
raw_hepatocyte_signal[valid] = (
    data.loc[valid, "malignant_hepatocyte"].to_numpy(float)
    + data.loc[valid, "nonmalignant_hepatocyte"].to_numpy(float)
)
eligible = valid & (raw_hepatocyte_signal >= MIN_HEPATOCYTE_SIGNAL)
eligible_scores = score_grid[rr[eligible], cc[eligible]]
if eligible_scores.size < 1000:
    raise RuntimeError("Too few hepatocyte-eligible bins for Beta-mixture fitting")

mixture_two = fit_beta_mixture(eligible_scores, n_components=2)
mixture = fit_beta_mixture(eligible_scores, n_components=3)
if not np.all(np.diff(mixture["means"]) > 0):
    raise RuntimeError("Beta-mixture high component was not identifiable")

seed_tumor = np.zeros(shape, dtype=bool)
eligible_rr = rr[eligible]
eligible_cc = cc[eligible]
high_posterior = mixture["posterior_high"] >= MIN_TUMOR_POSTERIOR
seed_tumor[eligible_rr[high_posterior], eligible_cc[high_posterior]] = True

tumor_grid = ndimage.binary_closing(
    seed_tumor,
    structure=ndimage.generate_binary_structure(2, 2),
    iterations=CLOSING_ITERATIONS,
) & tissue_grid
tumor_grid = remove_small_components(tumor_grid, MIN_COMPONENT_BINS)
if not tumor_grid.any():
    raise RuntimeError("No Tumor component survived the spatial filters")

distance_to_tumor = ndimage.distance_transform_edt(
    ~tumor_grid,
    sampling=(BIN_SIZE_UM, BIN_SIZE_UM),
)
periphery_grid = (
    tissue_grid
    & ~tumor_grid
    & (distance_to_tumor <= PERIPHERY_DISTANCE_UM)
)

spatial_class = np.full(len(data), "Other tissue", dtype=object)
spatial_class[periphery_grid[rr, cc]] = "Tumor periphery"
spatial_class[tumor_grid[rr, cc]] = "Tumor"
data["malignant_hepatocyte_weight"] = data["malignant_hepatocyte"]
data["nonmalignant_hepatocyte_weight"] = data["nonmalignant_hepatocyte"]
data["raw_hepatocyte_signal"] = raw_hepatocyte_signal
data["smoothed_malignant_share"] = score_grid[rr, cc]
data["beta_mixture_eligible"] = eligible
data["spatial_class"] = spatial_class
data.to_csv(
    OUTPUT / f"{SAMPLE}_3component_beta_mixture_posterior099_tumor_calls.csv.gz",
    index=False,
)

class_grid = np.full(shape, np.nan, dtype=float)
class_grid[tissue_grid] = 0.0
class_grid[periphery_grid] = 1.0
class_grid[tumor_grid] = 2.0
counts = {
    "Other tissue": int(np.count_nonzero(spatial_class == "Other tissue")),
    "Tumor periphery": int(np.count_nonzero(spatial_class == "Tumor periphery")),
    "Tumor": int(np.count_nonzero(spatial_class == "Tumor")),
}

cmap = ListedColormap(["#D9D9D9", "#1E88E5", "#FF3030"])
cmap.set_bad("white")
fig, ax = plt.subplots(figsize=(8.2, 12.0), dpi=300)
ax.imshow(
    np.ma.masked_invalid(class_grid),
    origin="upper",
    interpolation="none",
    cmap=cmap,
    vmin=-0.5,
    vmax=2.5,
    aspect="equal",
)
ax.set_title(
    f"{SAMPLE}: highest Beta-mixture component (P >= 0.99)",
    fontsize=14,
    fontweight="bold",
    loc="left",
    pad=8,
)
ax.axis("off")
legend_handles = [
    Patch(facecolor="#1E88E5", label="Tumor periphery (n={:,})".format(counts["Tumor periphery"])),
    Patch(facecolor="#FF3030", label="Tumor (n={:,})".format(counts["Tumor"])),
    Patch(facecolor="#D9D9D9", label="Other tissue (n={:,})".format(counts["Other tissue"])),
]
ax.legend(
    handles=legend_handles,
    loc="upper center",
    bbox_to_anchor=(0.5, -0.012),
    ncol=3,
    frameon=False,
    fontsize=9.5,
    handlelength=1.2,
    handleheight=1.2,
    columnspacing=1.0,
)
fig.tight_layout(rect=(0, 0.035, 1, 1))
figure_path = OUTPUT / f"{SAMPLE}_3component_beta_mixture_posterior099_Tumor_spatial.png"
fig.savefig(figure_path, bbox_inches="tight", facecolor="white")
plt.close(fig)

labels, n_components = ndimage.label(
    tumor_grid,
    structure=ndimage.generate_binary_structure(2, 2),
)
component_areas = np.bincount(labels.ravel())[1:].astype(int).tolist()
eligible_tumor_scores = eligible_scores[high_posterior]
report = {
    "sample": SAMPLE,
    "uses_DeconvolutionClass": False,
    "tumor_score": "Gaussian-smoothed malignant/(malignant + nonmalignant hepatocyte)",
    "smoothing_sigma_bins": SIGMA_BINS,
    "smoothing_sigma_micrometres": SIGMA_BINS * BIN_SIZE_UM,
    "raw_hepatocyte_signal_minimum": MIN_HEPATOCYTE_SIGNAL,
    "mixture": "three-component Beta mixture fitted to eligible smoothed scores; only the highest-mean component can be Tumor",
    "component_alpha_beta": [list(map(float, pair)) for pair in mixture["params"]],
    "component_means": mixture["means"].astype(float).tolist(),
    "component_proportions": mixture["proportions"].astype(float).tolist(),
    "mixture_iterations": int(mixture["iterations"]),
    "three_component_log_likelihood": float(mixture["log_likelihood"]),
    "three_component_bic": float(mixture["bic"]),
    "two_component_log_likelihood_for_comparison": float(mixture_two["log_likelihood"]),
    "two_component_bic_for_comparison": float(mixture_two["bic"]),
    "bic_improvement_three_vs_two": float(mixture_two["bic"] - mixture["bic"]),
    "high_component_minimum_posterior": MIN_TUMOR_POSTERIOR,
    "empirical_minimum_score_among_high_posterior_seeds": float(eligible_tumor_scores.min()),
    "report_only_otsu_threshold_not_used": threshold_otsu(eligible_scores),
    "closing_iterations": CLOSING_ITERATIONS,
    "fill_holes": False,
    "minimum_component_bins": MIN_COMPONENT_BINS,
    "connectivity": 8,
    "periphery_distance_micrometres": PERIPHERY_DISTANCE_UM,
    "n_tissue_bins": int(len(data)),
    "n_rctd_bins": int(valid.sum()),
    "n_hepatocyte_eligible_bins": int(eligible.sum()),
    "n_high_posterior_seed_bins": int(high_posterior.sum()),
    "n_filtered_tumor_bins": counts["Tumor"],
    "n_tumor_periphery_bins": counts["Tumor periphery"],
    "n_other_tissue_bins": counts["Other tissue"],
    "tumor_connected_components": int(n_components),
    "tumor_component_areas_bins": sorted(component_areas, reverse=True),
    "output_figure": str(figure_path),
}
(OUTPUT / f"{SAMPLE}_3component_beta_mixture_posterior099_summary.json").write_text(
    json.dumps(report, indent=2, ensure_ascii=False)
)
print(json.dumps(report, indent=2, ensure_ascii=False))
