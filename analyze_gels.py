#!/usr/bin/env python3
"""Percent unfolded protein from SDS-PAGE heat-modifiability gels (OmpA, Opa60, OpaD).

For every gel listed in gel_config.csv the script
  1. loads the unaltered gel image (8-bit grayscale PNG), rescales it to 1771 pixels wide
     (Lanczos) if needed, and flips it so that the ladder is on the left,
  2. inverts the gray values (255 - gray) so that dark protein bands have high values,
  3. builds an intensity profile for each of the six time lanes (0, 5, 15, 30, 60, 90 min):
     the mean (or median) inverted gray value of 41 pixel columns centered on the lane,
     over rows (folded_row - 120) to (folded_row + 60),
  4. fits each profile with a sum of Gaussian peaks plus a background (see fit_lane),
  5. writes band intensities (integrated Gaussian areas) and percent unfolded protein.

Usage
  python analyze_gels.py --images images/ --out results/
  python analyze_gels.py --images images/ --out results/ --sensitivity
  python analyze_gels.py --images images/ --out results/ --check reference/expected_percent_unfolded.csv
"""
import argparse, csv, os, sys
import numpy as np
from PIL import Image
from scipy.optimize import nnls

TIMES = [0, 5, 15, 30, 60, 90]
WIDTH_PX = 1771          # all pixel distances refer to images rescaled to this width
HALF_LANE = 20           # lane profile = 41 pixel columns (x - 20 ... x + 20)
ROWS_ABOVE, ROWS_BELOW = 120, 60
BROAD_OFFSET, BROAD_SD = 30, 18   # broad peak: 30 px below the folded band, SD 18 px
WIDTHS = (3.0, 4.5, 6.0)          # shared peak width, pixels
POS_RANGE = 16                    # folded band position searched within +/- 16 px (1 px steps)
DIST_RANGE = 3                    # folded-unfolded distance searched within +/- 3 px (1 px steps)
EXTRA_OFFSETS = range(20, 32, 2)  # extra band 20-30 px above the folded band (nuisance lanes only)


def load_gel(path, flip):
    im = Image.open(path).convert("L")
    if im.size[0] != WIDTH_PX:
        im = im.resize((WIDTH_PX, int(round(im.size[1] * WIDTH_PX / im.size[0]))), Image.LANCZOS)
    a = np.array(im).astype(float)
    return a[:, ::-1] if flip else a


def gauss(y, center, sd):
    return np.exp(-0.5 * ((y - center) / sd) ** 2)


def design(y, yf, d, w, extra=None, use_broad=True, use_slope=True):
    """Columns: folded peak, unfolded peak, [broad peak], [extra band], constant (+/-), [slope (+/-)].
    A signed term is two non-negative columns (+ and -), so non-negative least squares can
    return a background of either sign."""
    n = len(y)
    t = (y - y.mean()) / 100.0
    cols = [gauss(y, yf, w), gauss(y, yf - d, w)]
    if use_broad:
        cols.append(gauss(y, yf + BROAD_OFFSET, BROAD_SD))
    if extra is not None:
        cols.append(gauss(y, yf - extra, w))
    cols += [np.ones(n), -np.ones(n)]
    if use_slope:
        cols += [t, -t]
    return np.array(cols).T


def fit_lane(y, p, row, d0, extra_lane=False, use_broad=True, use_slope=True):
    """Grid over folded position, distance, and width; NNLS for the amplitudes; keep the
    combination with the smallest residual."""
    best = None
    extras = tuple(EXTRA_OFFSETS) if extra_lane else (None,)
    for yf in np.arange(row - POS_RANGE, row + POS_RANGE + 0.1, 1.0):
        for d in range(int(d0) - DIST_RANGE, int(d0) + DIST_RANGE + 1):
            for w in WIDTHS:
                for e in extras:
                    if e is not None and abs(e - d) < 8:
                        continue
                    coef, resid = nnls(design(y, yf, d, w, e, use_broad, use_slope), p)
                    if best is None or resid < best[0]:
                        best = (resid, yf, d, w, e, coef)
    resid, yf, d, w, e, coef = best
    area = w * np.sqrt(2 * np.pi)          # integrated area = amplitude x width x sqrt(2 pi)
    extra_area = coef[2 + int(use_broad)] * area if e is not None else 0.0
    return dict(folded=coef[0] * area, unfolded=coef[1] * area, extra=extra_area,
                position=yf, distance=d, width=w, resid=resid)


def read_config(path):
    with open(path, newline="") as f:
        out = []
        for r in csv.DictReader(f):
            r["lane_x"] = [int(v) for v in r["lane_x"].split()]
            r["folded_row"] = [int(v) for v in r["folded_row"].split()]
            r["distance_px"] = int(r["distance_px"])
            r["extra_lanes"] = {int(v) for v in r["extra_band_lanes"].split()}  # lane index, 0 = 0 min
            out.append(r)
    return out


def analyze(cfg, image_dir, use_broad=True, use_slope=True):
    rows = []
    for g in cfg:
        inv = 255.0 - load_gel(os.path.join(image_dir, g["image"]), g["flip"] == "yes")
        for i, (x, row) in enumerate(zip(g["lane_x"], g["folded_row"])):
            y = np.arange(row - ROWS_ABOVE, row + ROWS_BELOW + 1)
            block = inv[y][:, x - HALF_LANE:x + HALF_LANE + 1]
            p = np.median(block, axis=1) if g["profile"] == "median" else block.mean(axis=1)
            r = fit_lane(y, p, row, g["distance_px"], i in g["extra_lanes"], use_broad, use_slope)
            # fraction of pixels with raw gray value <= 5 (inverted >= 250) in rows row-40 ... row+30
            # (folded and unfolded band region) across the lane's 41 columns
            sat = float((inv[row - 40:row + 31, x - HALF_LANE:x + HALF_LANE + 1] >= 250).mean())
            tot = r["folded"] + r["unfolded"]
            rows.append(dict(gel=g["gel"], protein=g["protein"], sample=g["sample"],
                             replicate=g["replicate"], time_min=TIMES[i],
                             folded_band_intensity=round(r["folded"], 2),
                             unfolded_band_intensity=round(r["unfolded"], 2),
                             extra_band_intensity=round(r["extra"], 2),
                             percent_unfolded=round(100 * r["unfolded"] / tot, 4),
                             folded_row_fit=r["position"], distance_fit=r["distance"], width_fit=r["width"],
                             fraction_pixels_gray_le5_band_region=round(sat, 4)))
    return rows


def write_csv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def summarize(rows):
    groups = {}
    for r in rows:
        groups.setdefault((r["protein"], r["sample"], r["time_min"]), []).append(r["percent_unfolded"])
    return [dict(protein=k[0], sample=k[1], time_min=k[2], n=len(v), mean_percent_unfolded=round(np.mean(v), 2),
                 sd_percent_unfolded=round(np.std(v, ddof=1), 2)) for k, v in sorted(groups.items())]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--images", required=True, help="folder with the unaltered gel PNGs")
    ap.add_argument("--config", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "gel_config.csv"))
    ap.add_argument("--out", default="results")
    ap.add_argument("--sensitivity", action="store_true",
                    help="refit without the broad peak, without the slope, and without both (Table S7)")
    ap.add_argument("--check", help="CSV of expected percent unfolded values; report the largest difference")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    cfg = read_config(a.config)
    base = analyze(cfg, a.images)
    write_csv(os.path.join(a.out, "band_intensities_all_lanes.csv"), base)
    write_csv(os.path.join(a.out, "percent_unfolded_mean_sd.csv"), summarize(base))
    print(f"{len(cfg)} gels, {len(base)} lanes written to {a.out}/")
    check_failed = False
    if a.check:
        with open(a.check, newline="") as f:
            exp = {(r["gel"], int(r["time_min"])): float(r["percent_unfolded"]) for r in csv.DictReader(f)}
        diff = max(abs(r["percent_unfolded"] - exp[(r["gel"], r["time_min"])]) for r in base)
        print(f"largest difference from reference: {diff:.4f} percentage points")
        check_failed = diff > 0.05
        print("CHECK FAILED" if check_failed else "CHECK PASSED")
    if a.sensitivity:
        variants = {"without_broad_peak": (False, True), "without_slope": (True, False), "without_both": (False, False)}
        main_mean = {(r["protein"], r["sample"], r["time_min"]): r["mean_percent_unfolded"] for r in summarize(base)}
        main_lane = {(r["gel"], r["time_min"]): r["percent_unfolded"] for r in base}
        out = []
        for name, (ub, us) in variants.items():
            alt = analyze(cfg, a.images, ub, us)
            for r in alt:
                out.append(dict(variant=name, level="lane", gel=r["gel"], protein=r["protein"], sample=r["sample"], time_min=r["time_min"],
                                percent_unfolded=r["percent_unfolded"], difference=round(r["percent_unfolded"] - main_lane[(r["gel"], r["time_min"])], 2)))
            for s in summarize(alt):
                k = (s["protein"], s["sample"], s["time_min"])
                out.append(dict(variant=name, level="group_mean", gel="", protein=s["protein"], sample=s["sample"], time_min=s["time_min"],
                                percent_unfolded=s["mean_percent_unfolded"], difference=round(s["mean_percent_unfolded"] - main_mean[k], 2)))
        write_csv(os.path.join(a.out, "sensitivity_table_S7.csv"), out)
        for name in variants:
            g = [abs(r["difference"]) for r in out if r["variant"] == name and r["level"] == "group_mean"]
            l = [abs(r["difference"]) for r in out if r["variant"] == name and r["level"] == "lane"]
            print(f"{name}: largest group-mean change {max(g):.1f}, largest lane change {max(l):.1f} percentage points")
    if check_failed:
        sys.exit(1)


if __name__ == "__main__":
    main()
