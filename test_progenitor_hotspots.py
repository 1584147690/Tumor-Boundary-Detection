"""Synthetic tests only; no study data are required."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd
from PIL import Image

from call_progenitor_hotspots import NORMALIZED, find_hotspots, local_mean, read_weights


def make_grid(shape, tumor_slices):
    r, c = np.indices(shape)
    tumor = np.zeros(shape, dtype=bool)
    for region in tumor_slices:
        tumor[region] = True
    return pd.DataFrame({
        "barcode": [f"bin-{i}" for i in range(r.size)],
        "array_row": r.ravel(), "array_col": c.ravel(),
        "seeded_otsu_spatial_class": np.where(tumor.ravel(), "Otsu-expanded Tumor", "Other"),
    })


class HotspotTests(unittest.TestCase):
    def test_circle_membership_missing_and_zero_weights(self):
        rr = np.array([0, 0, 0, 6, 10])
        cc = np.array([0, 1, 6, 1, 10])
        mean, count = local_mean(np.array([np.nan, 0, 1, 1, np.nan]), rr, cc, (11, 11))
        self.assertEqual(count[0], 2)  # (0,6) is included; (6,1) is outside the circle.
        self.assertEqual(mean[0], 0.5)
        self.assertEqual(count[-1], 0)
        self.assertTrue(np.isnan(mean[-1]))

    def test_focus_selection_ties_and_size_limit(self):
        calls = make_grid((60, 60), [(slice(15, 42), slice(10, 31)), (slice(50, 55), slice(50, 55))])
        weights = pd.DataFrame({"barcode": calls.barcode, NORMALIZED: 0.5})
        bins, foci, hotspots, _ = find_hotspots(calls, weights, ["T1"])
        self.assertEqual([f["tumor_focus"] for f in foci], ["T1"])
        self.assertEqual(len(hotspots), 1)
        self.assertEqual(hotspots[0]["n_bins"], int(bins.in_focus_search_region.sum()))
        self.assertTrue(bins.q95_candidate.equals(bins.in_focus_search_region))
        self.assertTrue((bins.loc[bins.in_focus_search_region, "signed_distance_um"] < 50).all())
        self.assertTrue((bins.loc[bins.is_tumor, "signed_distance_um"] < 0).all())
        _, foci, hotspots, _ = find_hotspots(calls, weights.assign(**{
            NORMALIZED: (calls.array_row * 60 + calls.array_col) / 3599,
        }), ["T2"])
        self.assertLess(foci[0]["n_candidate_bins_ge_q95"], 100)
        self.assertEqual(hotspots, [])

    def test_cli_raw_weight_and_optional_he(self):
        calls = make_grid((24, 24), [(slice(4, 20), slice(4, 20))])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            calls.to_csv(root / "mask.csv.gz", index=False)
            calls[["barcode", "array_row", "array_col"]].assign(
                pxl_row_in_fullres=10 + 4 * calls.array_row,
                pxl_col_in_fullres=10 + 4 * calls.array_col,
            ).to_csv(root / "positions.csv", index=False)
            pd.DataFrame({"barcode": calls.barcode, "Progenitor": 2, "Other": 6}).to_csv(
                root / "weights.csv.gz", index=False
            )
            self.assertTrue((read_weights(root / "weights.csv.gz", "rctd-full")[NORMALIZED] == 0.25).all())
            (root / "scalefactors_json.json").write_text(json.dumps({"tissue_hires_scalef": 1.0}))
            Image.new("RGB", (120, 120), color="white").save(root / "tissue_hires_image.png")
            output = root / "output"
            result = subprocess.run([
                sys.executable, str(Path(__file__).with_name("call_progenitor_hotspots.py")),
                "--tumor-calls", str(root / "mask.csv.gz"), "--weights", str(root / "weights.csv.gz"),
                "--weight-format", "rctd-full", "--focus", "all", "--output-dir", str(output),
                "--positions", str(root / "positions.csv"), "--spatial-dir", str(root),
            ], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            meta = pd.read_csv(output / "progenitor_hotspot_metadata.csv")
            self.assertEqual(meta.hotspot_id.tolist(), ["H1"])
            self.assertEqual(meta.n_bins.tolist(), [len(calls)])
            self.assertTrue((output / "progenitor_hotspots_on_he.pdf").is_file())
            self.assertTrue((output / "progenitor_hotspots_on_he.png").is_file())


if __name__ == "__main__":
    unittest.main()
