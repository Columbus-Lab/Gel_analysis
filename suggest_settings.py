#!/usr/bin/env python3
"""Propose the folded-band row of each lane and the folded-to-unfolded distance for each gel.

Input: gel_config.csv (needs only image, flip, and lane_x per gel).
Output: a table of proposed folded_row and distance_px values, with the values currently in the
config for comparison. The proposals are a starting point: view each gel with the proposed rows
and correct any lane where a row is wrong (for example a weak or distorted folded band) before
copying values into gel_config.csv.

  python suggest_settings.py --images images/ --out results/suggested_settings.csv --plots

If the automatic starting row is wrong for a gel (the proposed rows differ by tens of pixels between
lanes, or from what you see), put a rough folded-band row (any row inside the folded band) in the
`rough_row` column of gel_config.csv for that gel and run again. `needs_review` is set when
fewer than two lanes show two resolved bands (the protein default distance is then proposed) or the
proposed rows differ from the config rows by more than 25 px.
"""
import argparse, csv, os
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from scipy.stats import theilslopes
from analyze_gels import load_gel, read_config

DEFAULT_DIST = {"OmpA": 22, "Opa60": 38, "OpaD": 37}   # used when fewer than two lanes show two resolved bands


def rough_row(inv, xs):
    """Row of the strongest band across the six lanes (after removing the slowly varying background)."""
    cols = np.concatenate([np.arange(x - 15, x + 16) for x in xs])
    prof = inv[:, cols].mean(1)
    prof = prof - gaussian_filter1d(prof, 30)
    prof = gaussian_filter1d(prof, 3)
    lo, hi = 500, 1150
    return lo + int(np.argmax(prof[lo:hi]))


def folded_rows(inv, xs, rest):
    """Per lane: lowest strong peak within a window around the rough row (the folded band runs below the unfolded band)."""
    rows = []
    for x in xs:
        y = np.arange(rest - 110, rest + 90)
        p = gaussian_filter1d(inv[y][:, x - 15:x + 16].mean(1), 2)
        p = p - gaussian_filter1d(p, 30)
        win = (y >= rest - 70) & (y <= rest + 70)
        i0 = int(np.argmax(np.where(win, p, -1e9)))
        pk, _ = find_peaks(p, prominence=0.12 * p[i0], distance=8)
        cand = [i for i in pk if i0 - 5 <= i <= i0 + 48 and p[i] > 0.2 * p[i0]]
        rows.append(int(y[max(cand) if cand else i0]))
    return rows


def smooth_rows(rows):
    """Robust straight line through the six lane rows (band tilt); limits the effect of one misplaced lane."""
    s, b, _, _ = theilslopes(np.array(rows, float), np.arange(len(rows)))
    return [int(round(b + s * i)) for i in range(len(rows))]


def estimate_distance(inv, xs, rows, protein):
    """Median distance between the folded and unfolded bands in lanes where both are resolved."""
    ds = []
    for x, r in zip(xs, rows):
        y = np.arange(r - 70, r + 25)
        p = gaussian_filter1d(inv[y][:, x - 15:x + 16].mean(1), 1.5)
        p = p - gaussian_filter1d(p, 30)
        pk, _ = find_peaks(p, prominence=0.2 * p.max(), distance=8)
        pk = [y[i] for i in pk]
        low = [v for v in pk if abs(v - r) <= 8]
        up = [v for v in pk if 15 <= r - v <= 55]
        if low and up:
            ds.append(r - max(up, key=lambda v: inv[v, x]))
    return (int(round(np.median(ds))), len(ds)) if len(ds) >= 2 else (DEFAULT_DIST[protein], 0)


def overlay(inv, g, rows, d, path):
    """Gel crop with the proposed folded row (red) and unfolded row (blue) marked beside each lane."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    xs = g["lane_x"]
    y0, y1 = min(rows) - 140, max(rows) + 90
    x0, x1 = xs[0] - 90, xs[-1] + 90
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.imshow(255 - inv[y0:y1, x0:x1], cmap="gray", vmin=0, vmax=255, extent=(x0, x1, y1, y0), aspect="auto")
    for x, r in zip(xs, rows):
        ax.plot([x - 38, x - 24], [r, r], color="red", lw=2)
        ax.plot([x - 38, x - 24], [r - d, r - d], color="deepskyblue", lw=2)
    ax.set_title(f"{g['gel']}: red = proposed folded row, blue = proposed unfolded row (distance {d} px)")
    ax.set_xticks([]); ax.set_yticks([])
    fig.tight_layout(); fig.savefig(path, dpi=110); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--images", required=True)
    ap.add_argument("--config", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "gel_config.csv"))
    ap.add_argument("--out", default="results/suggested_settings.csv")
    ap.add_argument("--plots", action="store_true",
                    help="save one overlay PNG per gel (results/check_<gel>.png) to inspect the proposed rows")
    a = ap.parse_args()
    out = []
    for g in read_config(a.config):
        inv = 255.0 - load_gel(os.path.join(a.images, g["image"]), g["flip"] == "yes")
        xs = g["lane_x"]
        rest = int(g["rough_row"]) if g.get("rough_row") else rough_row(inv, xs)   # optional manual starting row
        rows = smooth_rows(folded_rows(inv, xs, rest))
        d, n = estimate_distance(inv, xs, rows, g["protein"])
        if a.plots:
            overlay(inv, g, rows, d, os.path.join(os.path.dirname(a.out) or ".", f"check_{g['gel']}.png"))
        out.append(dict(gel=g["gel"], proposed_folded_row=" ".join(map(str, rows)),
                        config_folded_row=" ".join(map(str, g["folded_row"])),
                        max_row_difference=int(max(abs(p - c) for p, c in zip(rows, g["folded_row"]))),
                        needs_review="yes" if (n == 0 or max(abs(p - c) for p, c in zip(rows, g["folded_row"])) > 25) else "",
                        proposed_distance_px=d, lanes_with_two_resolved_bands=n, config_distance_px=g["distance_px"]))
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    for r in out:
        print(f"{r['gel']:9s}{'  REVIEW' if r['needs_review'] else ''}  rows off by up to {r['max_row_difference']:3d} px | distance proposed {r['proposed_distance_px']} (n={r['lanes_with_two_resolved_bands']}) vs config {r['config_distance_px']}")


if __name__ == "__main__":
    main()
