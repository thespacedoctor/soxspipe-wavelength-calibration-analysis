# SOXS NIR wavelength calibration analysis

This folder holds the script `soxs_telluric_wavelength_offsets.py`. Michaël wrote the first version and Dave adapted it. The script measures wavelength offsets in SOXS NIR spectra against HITRAN telluric lines, and uses archival X-Shooter spectra to check the line list and as a control.

The spectra are not in this repository. Before you run the script, set `SOXS_ROOT` and `XSHOOTER_ROOT` to the folders that hold your spectra.

TL;DR ... skip to the [results](#results).

## Changes Dave made to the script

- `MAX_SLIT_WIDTH_ARCSEC` sets the widest slit of the SOXS spectra that the script uses and plots. It is needed because the X-Shooter comparison spectra were all taken in nodding mode with slits of 1.2 arcsec or narrower (see the table below), while the SOXS spectra mix stare and nodding mode and include a 5 arcsec slit. A wide-slit SOXS spectrum is not a fair comparison with these X-Shooter spectra.

  | Slit width (arcsec) | Number of X-Shooter spectra |
  | --- | --- |
  | 0.4 | 1 |
  | 0.6 | 8 |
  | 0.9 | 7 |
  | 1.2 | 4 |
  | **Total** | **20** |

- `MIN_MEDIAN_SNR` sets the lowest median SNR of the SOXS spectra that the script uses (default 15). The script reads the SNR from the header key `ESO QC SNR MEDIAN`. It is needed because a low-SNR spectrum gives noisy line minima. Set it to `None` to turn the cut off. A spectrum without the key (for example, the `soxspipe` 0.17.1 products) is kept, and when the cut is on the script prints a warning.
- `MIN_GOOD_LINES` sets the fewest good lines (accepted and not clipped, after the global shift) that a SOXS spectrum needs (default 100). It is needed because a spectrum with few good lines gives an unreliable global shift. In the 0.20.0 data, a GD71 spectrum with 49 lines and a 5 arcsec stare spectrum with 76 lines had about three times the scatter of the others. A spectrum below the minimum is listed as failed at the end of the run. Set it to `None` to turn the cut off. The X-Shooter spectra are not cut.
- `MIN_DEPTH` and `MAX_CORE_RATIO` reject lines that are too shallow or saturated. The script also rejects a minimum at the edge of the search window. These tests are needed because the first version accepted false minima, which gave wrong offsets.
- `MIN_XSH_FRACTION` and `XSH_MAX_OFFSET_NM` keep only the HITRAN lines that the X-Shooter spectra measure well. This is needed because not every HITRAN line can be measured well, and a line that the X-Shooter spectra cannot measure adds noise to the SOXS offsets.
- `CORE_SIGMA_FACTOR` and `SIDEBAND_WIDTH_NM` set the local continuum around each line. The script fits the continuum to sidebands outside the line core, and the core scales with the measured line width of each spectrum. This is needed to measure the depth of a line correctly, which the depth and saturation tests use.
- `REFINE_HALF_WINDOW_NM` and `CLIP_SIGMA` control the global shift of each spectrum. The shift is now the clipped median of the offsets of all accepted lines, with a second pass in a narrower window. It replaces the shift from a polynomial fit to one reference line, which depended on that one line.
- `DIAGNOSTIC_CUTOUTS` writes a PDF that shows the fit to each line, coloured by status (accepted, clipped, or rejected). It is needed because bad fits to the minima were hard to find without seeing them.

  <img width="2870" height="1433" alt="image" src="https://github.com/user-attachments/assets/3f346b74-8a5b-4376-98df-98c4e377dcdc" />

- `VERBOSE` prints the detail of each file. By default the script prints only four numbered stages and one results table for each instrument, which makes the output easier to read.

## What the script does

1. Load the HITRAN line list and convert it from vacuum to air wavelengths.
2. Load the SOXS and X-Shooter spectra, keep the ones that match the target and slit settings, and normalize their flux.
3. Measure the X-Shooter spectra and keep only the HITRAN lines that they validate. If fewer than `MIN_XSH_SPECTRA` X-Shooter spectra are usable, the script prints a warning, keeps all HITRAN lines, and skips the SOXS − X-Shooter differential.
4. For each SOXS spectrum, estimate the line width, measure the offset of each kept line, reject bad lines and clip outliers, and find one global wavelength shift.
5. Do the same for each X-Shooter spectrum, as a control.
6. Print a results table for each instrument and write the CSV tables, the cutouts PDF, and the plots.

The X-Shooter spectra also validate the lines, so the X-Shooter shifts are not independent of the line selection. Use them as a consistency check.

## How to run the script

Adjust the settings at the top of the script to your preferences. Each setting has a comment that says what it does. The settings are in three blocks:

- `USER SETTINGS`: the data folders, the target and slit cuts, and the output. Change these for normal use.
- `ADVANCED SETTINGS (LINE MEASUREMENT)`: how the script measures each line. Change these only to test the method.
- `INTERNAL CONSTANTS (DO NOT EDIT)`: values that other parts of the script depend on.

The script has no command-line arguments. Run it from inside this folder, because the paths are relative:

```bash
conda activate soxspipe
cd soxs_nir_analysis
python soxs_telluric_wavelength_offsets.py
```

The script needs `numpy`, `pandas`, `matplotlib`, `astropy`, and `scipy`.

## Terminal output

The script prints a settings header, then four numbered stages:

1. `[1/4]` Loading the line list and spectra.
2. `[2/4]` Validating the HITRAN lines against X-shooter.
3. `[3/4]` Measuring the SOXS offsets.
4. `[4/4]` Measuring the X-shooter offsets (control).

The header shows the SOXS data folder, the SOXS targets, the slit cut, and the median SNR cut, the X-shooter data folder, the line list, and the output folder.

The file scan prints one summary line for each instrument. For example, `SOXS: 15 files, 10 kept, 5 skipped, 0 failed`. A file counts as skipped when a filter rejects it (target, slit width, median SNR, file name, or the X-shooter limit). It counts as failed when it cannot be loaded.

Stages 3 and 4 print one results table for each instrument. Each row is one spectrum. The spectrum name has the ending that all names share removed. The columns are:

| Column | Meaning |
| --- | --- |
| `spectrum` | Spectrum name. |
| `date` | Observation date. |
| `line σ` | Line sigma (nm) of the spectrum. |
| `fits` | Number of Gaussian fits behind the line sigma. |
| `global shift` | Global wavelength shift (nm). |
| `N` | Number of lines used for the global shift. |
| `original` (`median`, `σ`) | Median and robust σ of the line offsets before the shift. |
| `after shift` (`median`, `σ`) | Median and robust σ of the line offsets after the shift. |

All values are in nm. A line under the table gives the median and the standard deviation of the global shifts.

At the end, the script lists each failed file with its instrument and error text. This includes SOXS spectra with fewer than `MIN_GOOD_LINES` good lines. The last line is `Wrote N files to <OUTDIR>`.

By default the script does not print each skipped file or each saved path. Set `VERBOSE = True` to print them. A warning, such as an unknown slit width or median SNR, always prints.

## Outputs

The script writes to `<SOXS_ROOT>/plots_soxs_telluric_offsets/`. It writes no SOXS files if no SOXS spectrum gives a result. It writes the X-Shooter files in the same folder (see [X-Shooter outputs](#x-shooter-outputs)).

The script always writes these CSV files, also when `SAVE_FIG = False`:

- `<OUTFILE_PREFIX>_lines.csv`. One row for each measured line of each spectrum. The SOXS spectra have an `original` and a `shifted` row for each line. The X-Shooter spectra have an `original` row. Columns: `spectrum`, `instrument`, `version`, `line_nm`, `wmin_nm`, `offset_nm`, `depth`, `core_flux`, `continuum`, `core_ratio`, `continuum_mode`, `parabola_fallback`, `reason`, `clipped`, `differential_nm`.
- `<OUTFILE_PREFIX>_summary.csv`. One row for each spectrum, with the shift, the line sigma (`line_sigma_nm`), the number of width fits (`n_width_fits`), the number of failed fits (`n_width_failed`), the robust σ of the fitted sigmas (`line_sigma_mad_nm`), the number of lines, the median and robust σ of the offsets and of the differentials, a count for each rejection reason, and a count for each continuum mode (`mode_two_sided`, `mode_one_sided`). A file that fails to load or measure gets a row with `status` set to `failed` and the error text.
- `<OUTFILE_PREFIX>_reference_lines.csv`. One row for each HITRAN line, with the X-Shooter validation result (`n_measured`, `n_accepted`, `fraction`, `median_offset_nm`, `is_valid`, `validation_available`).

When `DIAGNOSTIC_CUTOUTS = True`, the script writes `<OUTFILE_PREFIX>_cutouts.pdf`. It shows the flux around each line of the first SOXS spectrum (original wavelengths), in wavelength order, so accepted, rejected, and clipped lines are mixed. It leaves out `too_few_points` lines. It writes no file if no line is left. The panel border and the cross at the measured minimum show the status of the line: green for accepted, orange for clipped, and red for rejected (`CUTOUT_STATUS_COLORS`). The panel title also gives the status (`ok`, `clipped`, or the reject reason). Each panel shows the flux samples (blue dots), the HITRAN line (orange dashed line), and the measured minimum (a cross). It also shows the continuum (a purple horizontal line over the sideband range, only when the line has a continuum), the sideband points (open cyan squares), and the core region (grey shading). The sideband points are the pixels that remain after the script removes the core and the pixels near other HITRAN lines. They are the candidates for the continuum fit, so they include any points that the fit later rejects. The x-axis is wide enough to show the sidebands. Each page has one legend at the bottom that explains these items.

When `SAVE_FIG = True`, the script writes these PNG files:

- `<OUTFILE_PREFIX>_page01.png`, `_page02.png`, and so on. Each page is a grid of panels with the offset to HITRAN against HITRAN wavelength for each spectrum. Each panel shows the original and the shifted offsets of the accepted, unclipped lines.
- `<OUTFILE_PREFIX>_summary.png`. Two panels. The top panel shows the original and shifted offsets of the accepted, unclipped lines. The bottom panel shows the shifted SOXS − X-Shooter differentials of the same lines.

### X-Shooter outputs

The script writes these files with the start `XSH_OUTFILE_PREFIX`, in the same folder:

- `<XSH_OUTFILE_PREFIX>_lines.csv`. Same columns as the SOXS file. Each X-Shooter spectrum has an `original` and a `shifted` row for each line. The `differential_nm` column is the offset minus the per-line median of the shifted X-Shooter spectra.
- `<XSH_OUTFILE_PREFIX>_summary.csv`. One row for each X-Shooter spectrum, with the same columns as the SOXS summary. It also lists each file that failed to load and each spectrum whose shift failed, with `status` set to `failed` and the error text. The script writes it also when every shift fails. It then writes no plots.
- `<XSH_OUTFILE_PREFIX>_cutouts.pdf`, when `DIAGNOSTIC_CUTOUTS = True`. The cutouts of the first X-Shooter spectrum.
- `<XSH_OUTFILE_PREFIX>_page01.png`, `_page02.png`, and so on, and `<XSH_OUTFILE_PREFIX>_summary.png`, when `SAVE_FIG = True`. These have the same layout as the SOXS plots. The original offsets are orange and the shifted offsets are red.

The script writes no `reference_lines` file for X-Shooter. The SOXS `_lines.csv` and `_summary.csv` are the same as before, and still hold the X-Shooter control rows.

A new run overwrites files that have the same name. Files from earlier runs that used a different prefix stay in the folder.

## Results

### Comparison of the 1751.1 nm HITRAN line region

**soxspipe v0.17.1**

<img width="1589" height="1082" alt="image" src="https://github.com/user-attachments/assets/f2cccdc0-03dd-4891-8316-50370fe5f7d1" />

**soxspipe v0.19.0**

<img width="1658" height="1123" alt="image" src="https://github.com/user-attachments/assets/65413afb-da8f-4c3e-a42b-750f3e27ccf5" />

**soxspipe v0.20.0**

<img width="1727" height="1112" alt="image" src="https://github.com/user-attachments/assets/9004b1ea-8661-4560-9a9a-a5d8fc09e056" />

### soxspipe v.0.20.0

**Median global shift +0.0603 nm, std 0.0492 nm**

<img width="1846" height="1008" alt="image" src="https://github.com/user-attachments/assets/4da7b1d2-2fe3-433a-97f5-0e65e3140f4f" />
<img width="1346" height="1008" alt="image" src="https://github.com/user-attachments/assets/8f0b3e09-0de8-43c9-bf22-1cdfaa68f56e" />

And the X-shooter comparison data:

**Median global shift +0.0059 nm, std 0.0151 nm**

<img width="1846" height="1008" alt="image" src="https://github.com/user-attachments/assets/f0dc4f55-3ac9-4c37-a0c2-78cdbf95b457" />
<img width="1346" height="1008" alt="image" src="https://github.com/user-attachments/assets/f6463b7e-d509-4073-8370-5c03a71326b0" />

### A Note on the difference between measuring a Wavelength Correction via Telluric Lines (this script) vs Sky Lines (used by the pipeline) 

* Sky lines tie the wavelength scale to the slit centre. Sky emission lines come from light that fills the slit evenly. On average, their light lands as if it came from the slit centre, so sky-line tuning puts the wavelength scale on the slit-centre frame. 
* Telluric lines tie the scale to where the star's light falls. Telluric absorption lines are absorbed from the star's light. So they show where the star's light falls on the detector. An off-centre star lands at a shifted wavelength. Sky lines cannot see that offset. Telluric lines can.

<img width="1567" height="850" alt="image" src="https://github.com/user-attachments/assets/b3f77e44-d3fa-4ab1-aabd-6d180b1da9ff" />

*(a) A 5-arcsec slit seen on the sky. The sky fills the slit evenly, but the star sits Δx off-centre. The direction across the slit is the dispersion direction. (b) One line at true wavelength λ0 as it lands on the detector. The sky emission line is a flat-topped profile as wide as the slit, with its centroid at the slit centre, so it gives λ0. The telluric absorption line in the star's spectrum is imprinted on the star's light only, so its centroid sits at the star's position, λ0 + Δλ*

The question is why the star would be off-centre. Is it the guiding issue, or is the star not centred in the first place?



