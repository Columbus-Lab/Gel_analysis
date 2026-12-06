# Percent unfolded protein from SDS-PAGE heat-modifiability gels

Analysis code for the thermal unfolding (90 °C, 0 to 90 min) of OmpA, Opa60, and OpaD in the
LOS-Opa paper: refolded and OM-extracted OmpA, Opa60, and OpaD, and OM-extracted OpaD from BL21(DE3),
HMS174(DE3), and ClearColi. 24 gels, 6 lanes each.

## Contents
| File | Purpose |
|---|---|
| `analyze_gels.py` | Complete analysis: image loading, lane profiles, peak fitting, band intensities, percent unfolded, sensitivity test |
| `suggest_settings.py` | Proposes the folded-band row of each lane and the band distance from the image, with an overlay PNG per gel to inspect (`--plots`) |
| `gel_config.csv` | One row per gel: image file, ladder-side flip, lane x positions, folded-band row per lane, band distance, profile statistic, lanes with an extra band |
| `reference/expected_percent_unfolded.csv` | Percent unfolded for all 144 lanes, used as a self-check |
| `results/` | Output of the run described below (band intensities, mean and SD, sensitivity) |
| `images/` | Place the unaltered gel PNGs here (from the two image archives deposited with the paper) |

## Getting the images
The gel images are not in this repository. Download the two image archives deposited with the paper
(DOI: **[ADD DOI]**) and place all 24 PNGs in `images/`. File names must match the `image` column of
`gel_config.csv` (for example `ClearColi_rep1.png`); `FILE_KEY.csv` in each archive gives the source TIFF for each PNG.

## Requirements
Python 3.12 or later with NumPy, SciPy, Pillow, and Matplotlib (`pip install -r requirements.txt`).
Matplotlib is needed only for the overlay plots of `suggest_settings.py --plots`. The pinned versions are the ones
with which the reference values were reproduced.

## Run
```
python analyze_gels.py --images images/ --out results/ --check reference/expected_percent_unfolded.csv --sensitivity
```
Run time is about 20 seconds. The check should print `CHECK PASSED` (largest difference 0.0000 percentage points);
if it fails, the script still writes all outputs (including the sensitivity table) and then exits with status 1.
The sensitivity run refits all gels without the broad peak, without the linear slope, and without both (Table S7).

## Method in brief
1. Gel image rescaled to 1771 pixels wide (Lanczos) if needed, flipped so the ladder is on the left, and inverted (255 minus gray value).
2. Lane profile: mean inverted gray value of 41 pixel columns centered on the lane (median for the torn ClearColi replicate 2), over 120 rows above to 60 rows below the folded-band row.
3. Profile fit with: folded Gaussian, unfolded Gaussian above it (distance from `distance_px`, varied by 3 px), broad Gaussian (SD 18 px, 30 px below the folded band), constant background, and linear slope. The constant and slope can each be positive or negative (each is a pair of non-negative columns). Folded and unfolded peaks share one width.
4. Non-negative least squares over a grid: folded position (within 16 px of `folded_row`, 1 px steps), distance (+/- 3 px), width (3, 4.5, 6 px). The smallest residual is kept.
5. Band intensity = integrated area of the fitted Gaussian = amplitude x width x sqrt(2 pi).
   Percent unfolded = unfolded / (unfolded + folded) x 100.
6. In the 0 min lane of BL21(DE3) OpaD replicates 2 and 3, an extra band 20 to 30 px above the folded band is fit with an added Gaussian (`extra_band_lanes`) and excluded from percent unfolded.

## Inputs set by inspection
`lane_x` (lane centers), `folded_row` (expected folded-band row in each lane), and the per-gel `distance_px`
(median folded-to-unfolded distance in lanes where both bands are resolved; where fewer than two lanes resolve both,
set by inspection of the gel or to a protein default of 22, 38, or 37 px for OmpA, Opa60, or OpaD) were set from the
gel images and are stored in
`gel_config.csv`, so the results do not depend on any interactive step.

## Proposing the settings from the images
```
python suggest_settings.py --images images/ --out results/suggested_settings.csv --plots
```
The script finds the folded band in each lane, fits a straight line through the six rows (band tilt), and takes the
median folded-to-unfolded distance from lanes where both bands are resolved. It writes the proposed values next to the
values in `gel_config.csv`. Inspect each `check_<gel>.png` (red = folded row, blue = unfolded row) and correct any lane that is
off. If the automatic starting row is wrong for a gel, enter a rough folded-band row in the `rough_row` column.

How well the proposals reproduce the manuscript values (24 gels): for 20 gels, percent unfolded from the proposed settings
differs from the reference by at most 2.4 percentage points in any lane. For four OmpA gels (OM replicates 2 and 3 and
refolded replicates 1 and 2), where the two bands are only 21 to 26 px apart, a row error of 6 to 20 px lets the fit swap
the folded and unfolded peaks, and percent unfolded differs by 8 to 90 points. The values in `gel_config.csv` were set from the
images with the overlay check and are the ones used for the manuscript.

## Image notes
The PNGs are lossless 8-bit grayscale conversions of the source TIFFs (see `FILE_KEY.csv` in each image archive for the
ladder side and original pixel size). Pixel distances in this code refer to images rescaled to 1771 pixels wide.
ClearColi replicate 2 uses the torn gel (`ClearColi_rep2.png`); the repeat gel is not analyzed.
8-bit saturation pulls percent unfolded toward 50%, so low values are upper estimates; `fraction_pixels_gray_le5_band_region`
in the output is the fraction of pixels with raw gray value 5 or less (near saturation) in the band region (40 rows above
to 30 rows below `folded_row`, across the 41 lane columns), which covers both the folded and unfolded bands.

## Output columns (`band_intensities_all_lanes.csv`)
gel, protein, sample, replicate, time_min, folded_band_intensity, unfolded_band_intensity, extra_band_intensity,
percent_unfolded, folded_row_fit, distance_fit, width_fit, fraction_pixels_gray_le5_band_region.

## License and citation
Released under the MIT License (see `LICENSE`). If you use this code, please cite the paper: **[ADD CITATION]**.
