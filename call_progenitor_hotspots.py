#!/usr/bin/env python3
"""Call connected Q95 Progenitor hotspots from an existing Visium HD tumor mask."""

import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage


BIN_UM = 8
RADIUS_UM = 48
EXTERIOR_UM = 50
QUANTILE = 0.95
MIN_BINS = 100
CONNECTIVITY = np.ones((3, 3), dtype=np.uint8)
TUMOR_LABELS = {"High-confidence Tumor seed", "Otsu-expanded Tumor"}
NORMALIZED = "progenitor_weights_full_bin_normalized"
LOCAL = "local_progenitor_weight_48um"
CALL_COLUMNS = ["barcode", "array_row", "array_col", "seeded_otsu_spatial_class"]
FOCUS_FIELDS = [
    "tumor_focus", "search_distance_upper_um_exclusive", "n_search_bins",
    "q95_threshold", "n_candidate_bins_ge_q95", "n_candidate_components",
    "n_retained_components_ge_100_bins", "n_retained_hotspot_bins",
]
HOTSPOT_FIELDS = [
    "hotspot_id", "tumor_focus", "q95_threshold", "n_bins", "area_um2",
    "equivalent_circle_radius_um", "centroid_array_row", "centroid_array_col",
]


def read_csv(path, columns=None):
    frame = pd.read_csv(path, usecols=columns, dtype={"barcode": str})
    if "barcode" not in frame or frame.barcode.isna().any() or not frame.barcode.is_unique:
        raise ValueError(f"{path.name}: barcodes must be present, nonmissing and unique")
    return frame


def read_weights(path, weight_format):
    if weight_format == "normalized":
        frame = read_csv(path, ["barcode", NORMALIZED])
        weights = pd.to_numeric(frame[NORMALIZED])
        if not weights.dropna().between(0, 1).all():
            raise ValueError("Normalized Progenitor weights must be in [0, 1]")
        return frame.assign(**{NORMALIZED: weights})

    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="", encoding="utf-8-sig") as handle:
        header = next(csv.reader(handle), [])
    if len(set(header)) != len(header) or "barcode" not in header:
        raise ValueError("RCTD CSV must have unique column names including barcode")
    columns = [name for name in header if name != "barcode"]
    targets = [i for i, col in enumerate(columns) if col.lower() == "progenitor"]
    if len(targets) != 1:
        raise ValueError("RCTD weights_full must contain exactly one Progenitor cell-type column")

    frame = read_csv(path)
    weights = frame[columns].to_numpy(dtype=float)
    if not np.isfinite(weights).all() or (weights < 0).any():
        raise ValueError("RCTD weights_full must contain finite nonnegative cell-type weights only")
    totals = weights.sum(axis=1)
    if (totals <= 0).any() or not np.isfinite(totals).all():
        raise ValueError("Each fitted RCTD weights_full bin must have a finite positive weight sum")
    return pd.DataFrame({"barcode": frame.barcode, NORMALIZED: weights[:, targets[0]] / totals})


def bin_grid(calls):
    if calls.empty:
        raise ValueError("Tumor calls must include all in-tissue bins, not just the tumor bins")
    coords = calls[["array_row", "array_col"]].to_numpy(dtype=float)
    if not np.isfinite(coords).all() or not np.equal(coords, np.floor(coords)).all():
        raise ValueError("array_row and array_col must be finite integers")
    coords = coords.astype(np.int64)
    if calls.duplicated(["array_row", "array_col"]).any():
        raise ValueError("Each lattice position must occur at most once")
    origin = coords.min(axis=0)
    rr, cc = (coords - origin).T
    return rr, cc, (int(rr.max()) + 1, int(cc.max()) + 1), origin


def assign_tumor_foci(tumor):
    old_labels, n = ndimage.label(tumor, structure=CONNECTIVITY)
    if not n:
        raise ValueError("Tumor mask has no connected component")
    if tumor.all():
        raise ValueError("Tumor mask fills the grid; signed distance requires non-tumor lattice positions")
    sizes = np.bincount(old_labels.ravel())[1:]
    # Use the legacy descending-size ranking for T1, T2, etc.
    ranked = np.argsort(-sizes, kind="quicksort") + 1
    remap = np.zeros(n + 1, dtype=np.int32)
    remap[ranked] = np.arange(1, n + 1)
    components = remap[old_labels]

    signed, nearest = ndimage.distance_transform_edt(
        ~tumor, sampling=BIN_UM, return_indices=True
    )
    assigned = components[tuple(nearest)]
    signed -= BIN_UM / 2
    inside = ndimage.distance_transform_edt(tumor, sampling=BIN_UM)
    signed[tumor] = BIN_UM / 2 - inside[tumor]
    return components, assigned, signed, n


def local_mean(weights, rr, cc, shape):
    offset = np.arange(-(RADIUS_UM // BIN_UM), RADIUS_UM // BIN_UM + 1)
    kernel = (offset[:, None] ** 2 + offset ** 2 <= (RADIUS_UM / BIN_UM) ** 2)
    valid = np.isfinite(weights)
    numerator = np.zeros(shape, dtype=np.float32)
    denominator = np.zeros(shape, dtype=np.float32)
    numerator[rr[valid], cc[valid]] = weights[valid]
    denominator[rr[valid], cc[valid]] = 1
    total = ndimage.convolve(numerator, kernel, mode="constant", cval=0)[rr, cc]
    count = ndimage.convolve(denominator, kernel, mode="constant", cval=0)[rr, cc]
    mean = np.full(count.size, np.nan, dtype=np.float32)
    np.divide(total, count, out=mean, where=count > 0)
    return mean, count.astype(np.int16)


def find_hotspots(calls, weights, requested_foci):
    rr, cc, shape, origin = bin_grid(calls)
    data = calls.merge(weights, how="left", on="barcode", validate="one_to_one")
    if not data[NORMALIZED].notna().any():
        raise ValueError("No fitted Progenitor weights matched the in-tissue barcodes")

    tumor = np.zeros(shape, dtype=bool)
    is_tumor = data.seeded_otsu_spatial_class.isin(TUMOR_LABELS).to_numpy()
    tumor[rr, cc] = is_tumor
    components, assigned, distance, n_foci = assign_tumor_foci(tumor)
    valid_foci = {f"T{i}": i for i in range(1, n_foci + 1)}
    if requested_foci == ["all"]:
        selected = list(valid_foci)
    elif set(requested_foci).issubset(valid_foci) and len(set(requested_foci)) == len(requested_foci):
        selected = requested_foci
    else:
        raise ValueError(f"--focus must be 'all' or distinct IDs in T1-T{n_foci}")

    mean, n_fitted = local_mean(data[NORMALIZED].to_numpy(dtype=float), rr, cc, shape)
    bin_focus, bin_distance = assigned[rr, cc], distance[rr, cc]
    threshold_values = mean.astype(float)
    candidate_union = np.zeros(len(data), dtype=bool)
    selected_union = np.zeros(len(data), dtype=bool)
    focus_records, hotspots = [], []
    for focus in selected:
        search = (bin_focus == valid_foci[focus]) & (bin_distance < EXTERIOR_UM)
        selected_union |= search
        scope = search & np.isfinite(mean)
        # Cast to double before computing the focus-specific linear percentile.
        threshold = float(np.quantile(threshold_values[scope], QUANTILE)) if scope.any() else np.nan
        candidate = scope & (threshold_values >= threshold)
        candidate_union |= candidate
        grid = np.zeros(shape, dtype=bool)
        grid[rr[candidate], cc[candidate]] = True
        labels, n_components = ndimage.label(grid, structure=CONNECTIVITY)
        sizes = np.bincount(labels.ravel(), minlength=n_components + 1)
        kept = np.flatnonzero(sizes[1:] >= MIN_BINS) + 1
        focus_records.append(dict(zip(FOCUS_FIELDS, [
            focus, EXTERIOR_UM, int(scope.sum()), threshold, int(candidate.sum()),
            n_components, len(kept), int(sizes[kept].sum()),
        ])))
        if not kept.size:
            continue
        objects = ndimage.find_objects(labels)
        for label in kept:
            region = objects[label - 1]
            r, c = np.where(labels[region] == label)
            r, c = r + region[0].start, c + region[1].start
            n_bins = int(sizes[label])
            area = n_bins * BIN_UM ** 2
            record = {
                "tumor_focus": focus, "q95_threshold": threshold, "n_bins": n_bins,
                "area_um2": area, "equivalent_circle_radius_um": np.sqrt(area / np.pi),
                "centroid_array_row": float(r.mean() + origin[0]),
                "centroid_array_col": float(c.mean() + origin[1]),
            }
            hotspots.append((record, r, c))

    hotspots.sort(key=lambda item: (
        -item[0]["n_bins"], item[0]["tumor_focus"],
        item[0]["centroid_array_row"], item[0]["centroid_array_col"],
    ))
    hotspot_grid = np.zeros(shape, dtype=np.int32)
    for i, (record, r, c) in enumerate(hotspots, 1):
        record["hotspot_id"] = f"H{i}"
        hotspot_grid[r, c] = i

    data["is_tumor"] = is_tumor
    data["component_number"] = bin_focus
    data["tumor_focus"] = [f"T{i}" for i in bin_focus]
    data["signed_distance_um"] = bin_distance
    data[LOCAL] = mean
    data["n_fitted_bins_within_48um"] = n_fitted
    data["in_focus_search_region"] = selected_union
    data["q95_candidate"] = candidate_union
    data["retained_hotspot_id"] = [f"H{i}" if i else "" for i in hotspot_grid[rr, cc]]
    return data, focus_records, [record for record, _, _ in hotspots], (components, hotspot_grid, origin)


def plot_he(data, grids, selected, positions_path, spatial, output):
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
    from PIL import Image

    positions = read_csv(positions_path, [
        "barcode", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres",
    ])
    pixels = data[["barcode", "array_row", "array_col"]].merge(
        positions, on=["barcode", "array_row", "array_col"], how="left", validate="one_to_one"
    )
    if not np.isfinite(pixels[["pxl_row_in_fullres", "pxl_col_in_fullres"]].to_numpy(float)).all():
        raise ValueError("H&E plotting requires matching pixel coordinates for every in-tissue bin")
    scale = float(json.loads((spatial / "scalefactors_json.json").read_text())["tissue_hires_scalef"])
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("H&E tissue_hires_scalef must be finite and positive")
    with Image.open(spatial / "tissue_hires_image.png") as image:
        he = image.convert("RGB")

    components, hotspots, origin = grids

    def centers(axis, index, pixel):
        median = pixels.groupby(index)[pixel].median().sort_index()
        values = np.interp(origin[axis] + np.arange(components.shape[axis]), median.index, median)
        return np.pad(values, 1, mode="edge") * scale

    y = centers(0, "array_row", "pxl_row_in_fullres")
    x = centers(1, "array_col", "pxl_col_in_fullres")
    fig = Figure(figsize=(9, 9))
    ax = fig.subplots()
    ax.imshow(he)
    for i in range(1, int(components.max()) + 1):
        focus = f"T{i}"
        # Filling holes affects the display only, never distances or hotspot calling.
        mask = ndimage.binary_fill_holes(components == i)
        ax.contour(x, y, np.pad(mask, 1), levels=[0.5], colors=["#00E5FF"],
                   linewidths=1.2, linestyles="solid" if focus in selected else "dashed")
    for i in range(1, int(hotspots.max()) + 1):
        mask = hotspots == i
        ax.contour(x, y, np.pad(mask, 1), levels=[0.5], colors=["#FF1744"], linewidths=1.5)
        rows, cols = np.where(mask)
        ax.text(x[round(cols.mean()) + 1], y[round(rows.mean()) + 1], f"H{i}", ha="center",
                va="center", fontsize=8, bbox={"facecolor": "white", "edgecolor": "none"})
    ax.set_axis_off()
    ax.set_title("Q95 Progenitor hotspots" if hotspots.any() else "No retained Q95 Progenitor hotspots")
    ax.legend(handles=[
        Line2D([], [], color="#00E5FF", label="Tumor boundary"),
        Line2D([], [], color="#FF1744", label="Retained hotspot"),
    ], loc="lower left")
    for ext in ("png", "pdf"):
        fig.savefig(output / f"progenitor_hotspots_on_he.{ext}", dpi=300, bbox_inches="tight")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tumor-calls", type=Path, required=True)
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--weight-format", choices=["normalized", "rctd-full"], default="normalized")
    parser.add_argument("--focus", nargs="+", required=True, help="Tumor focus IDs (e.g. T1 T3) or all")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--positions", type=Path, help="Optional in-tissue full-resolution coordinates CSV")
    parser.add_argument("--spatial-dir", type=Path, help="Optional Space Ranger 8-um spatial directory")
    args = parser.parse_args()
    if bool(args.positions) != bool(args.spatial_dir):
        parser.error("--positions and --spatial-dir must be supplied together")
    try:
        calls = read_csv(args.tumor_calls, CALL_COLUMNS)
        weights = read_weights(args.weights, args.weight_format)
        data, foci, hotspots, grids = find_hotspots(calls, weights, args.focus)
        output = args.output_dir
        output.mkdir(parents=True, exist_ok=True)
        selected = [row["tumor_focus"] for row in foci]
        if args.positions:
            plot_he(data, grids, selected, args.positions, args.spatial_dir, output)
        data.to_csv(output / "progenitor_hotspot_bin_calls.csv.gz", index=False)
        pd.DataFrame(foci, columns=FOCUS_FIELDS).to_csv(output / "progenitor_hotspot_foci.csv", index=False)
        pd.DataFrame(hotspots, columns=HOTSPOT_FIELDS).to_csv(output / "progenitor_hotspot_metadata.csv", index=False)
        (output / "progenitor_hotspot_parameters.json").write_text(json.dumps({
            "bin_um": BIN_UM, "smoothing_radius_um": RADIUS_UM, "max_distance_um_exclusive": EXTERIOR_UM,
            "quantile": QUANTILE, "minimum_component_bins": MIN_BINS, "candidate_connectivity": 8,
            "foci": selected, "weight_format": args.weight_format, "mask_hole_filling": False,
            "n_in_tissue_bins": len(data), "n_bins_with_progenitor_weight": int(data[NORMALIZED].notna().sum()),
        }, indent=2) + "\n", encoding="utf-8")
    except (OSError, ValueError) as exc:
        parser.exit(1, f"error: {exc}\n")
    print(f"Retained {len(hotspots)} hotspot(s) across {len(foci)} selected tumor foci; output: {output}")


if __name__ == "__main__":
    main()
