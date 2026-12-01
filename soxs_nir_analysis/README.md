# SOXS NIR wavelength calibration analysis

This folder contains the `soxs_telluric_wavelength_offsets.py` script (originally written by Michaël and adapted by Dave) and data that measure wavelength offsets in SOXS NIR spectra against HITRAN telluric lines. 

Here is an overview of the main updates Dave has made to the script:

* A more robust measurement of the minima of the telluric lines, rejecting the null/erroneous fits. These were hard to find without visualising how the code fit the minima.
* Below you will find a table of the slit widths for the X-shooter data used for comparison. As you can see, the greatest width is 1.2 arcseconds. Therefore, it is an unfair comparison to compare these against SOXS data with a slit width of 5 arcseconds. All X-shooter data were taken in nodding mode, whereas the SOXS data is a mixture of stare and nodding. The script now has a `MAX_SLIT_WIDTH_ARCSEC` setting to set the maximum slit width allowed in the comparison plots.


| Slit Width | Frequency |
|--------|-----------|
| 0.4    | 1         |
| 0.6    | 8         |
| 0.9    | 7         |
| 1.2    | 4         |
| **Total** | **20** |


## Comparison of the 1751.1 nm HITRAN line region

**soxspipe v0.17.1**

<img width="1589" height="1082" alt="image" src="https://github.com/user-attachments/assets/f2cccdc0-03dd-4891-8316-50370fe5f7d1" />

**soxspipe v0.19.0**

<img width="1658" height="1123" alt="image" src="https://github.com/user-attachments/assets/65413afb-da8f-4c3e-a42b-750f3e27ccf5" />

**soxspipe v0.20.0**

<img width="1727" height="1112" alt="image" src="https://github.com/user-attachments/assets/9004b1ea-8661-4560-9a9a-a5d8fc09e056" />



## What the script does

`soxs_telluric_wavelength_offsets.py` compares the telluric absorption lines in SOXS NIR spectra with a list of HITRAN line positions. It also loads archival X-Shooter spectra of the same kind of target. It uses them to check the HITRAN line list and to show an overview figure. The script does these steps:

1. Load the HITRAN line list and convert it from vacuum to air wavelengths (see [Wavelength conversion](#wavelength-conversion)).
2. Load the SOXS spectra (`*_EXTRACTED_ME*.fits` and `*_SPECTRUM*.fits` in `SOXS_ROOT`). Keep a spectrum only if its `OBS NAME` (or `OBJECT`) header contains at least one string of `SOXS_MATCH_STRING`. Skip files with `NOTFLAT` or `ERROR` in the name. Skip a spectrum when its slit is wider than `MAX_SLIT_WIDTH_ARCSEC`. The script reads the slit width from the slit header keys (`SLIT_HEADER_KEYS`), then from the file name, then from the `OBS NAME`. If it finds no width, it keeps the spectrum and prints a warning. Load the X-Shooter spectra the same way, using `XSHOOTER_MATCH_STRING`.
3. Divide each spectrum's flux by its median in `NORM_WAVE_RANGE`.
4. Estimate the line width of each spectrum (SOXS and X-Shooter). A first pass measures the lines with the default sigma `DEFAULT_LINE_SIGMA_NM`. The script fits a Gaussian plus a straight continuum to each accepted line that has no other HITRAN line within `WIDTH_FIT_HALF_WINDOW_NM`, and keeps the fits with a depth in `WIDTH_DEPTH_RANGE`. The line sigma of the spectrum is the median sigma of these fits. If there are fewer than `MIN_WIDTH_LINES` fits, the script uses `DEFAULT_LINE_SIGMA_NM`. The script prints the sigma in the results table and stores it in the summary CSV. Lines with a one-sided continuum are left out, because a flat continuum on a sloped spectrum biases the width. The script also stores the number of failed fits (`n_width_failed`) and the robust σ of the fitted sigmas (`line_sigma_mad_nm`). The estimate uses only accepted, isolated lines of moderate depth, so it favours well-measured lines. Broad lines are rejected more often, so the estimate can be biased low.
5. Measure each X-Shooter spectrum against all HITRAN lines (see step 6). Keep a HITRAN line only if it is accepted, not clipped, and has an offset smaller than `XSH_MAX_OFFSET_NM` in at least a fraction `MIN_XSH_FRACTION` of the X-Shooter spectra that cover it. This needs at least `MIN_XSH_SPECTRA` X-Shooter spectra. If there are fewer, the script prints a warning, measures all HITRAN lines, and does not calculate the SOXS − X-Shooter differential.
6. For each kept line in the wavelength range of a spectrum, find the flux minimum within `SEARCH_HALF_WINDOW_NM` of the line. Refine an interior minimum with a parabola through the three points around it. The offset is the minimum minus the HITRAN wavelength. The script rejects a line and gives it one reason. It tests in this order:
   - `too_few_points`: the window has fewer than `MIN_POINTS_IN_WINDOW` points.
   - `edge_minimum`: the lowest point is the first or last point of the window.
   - `no_continuum`: the script cannot fit a continuum. The sidebands start at the edge of the core, which is `CORE_SIGMA_FACTOR` times the line sigma on each side of the measured minimum. They extend `SIDEBAND_WIDTH_NM` outward on each side. The script leaves out sideband pixels that are not finite, and pixels within `NEIGHBOUR_MASK_SIGMA_FACTOR` times the line sigma of another HITRAN line (the full line list, not only the validated lines). The masked positions are the HITRAN positions plus the known offset of the spectrum: the coarse median offset from step 4 for the first passes, and minus the global shift for the original SOXS measurement. A small factor keeps more sideband pixels, so fewer lines get `no_continuum`. The wings of a neighbour line farther than this width stay in the sideband and can lower the continuum. A two-sided fit needs at least `MIN_SIDEBAND_POINTS` points, with at least one on each side of the minimum. If one side has no more than one point and the other side has at least `MIN_ONE_SIDED_POINTS`, the script uses a one-sided fit instead (see below). The fitted continuum must also be greater than zero.
   - `too_shallow`: the depth is less than `MIN_DEPTH` (when `MIN_DEPTH` is set). The depth is 1 − (lowest flux ÷ continuum).
   - `saturated`: the lowest flux ÷ continuum (the core ratio) is less than `MAX_CORE_RATIO` (when `MAX_CORE_RATIO` is set).
   - `offset_too_large`: the absolute offset is `MAX_OFFSET_TO_ACCEPT_NM` or more.
   The continuum is a straight line fitted to the sideband points. The script rejects, once, the sideband points that are more than `CONTINUUM_REJECT_SIGMA` robust σ below the fit (for example a blended neighbour line). It fits again only if at least `MIN_POINTS_PER_SIDE_AFTER_REJECTION` points remain on each side. The one-sided continuum is flat: the median of the points on the longer side, after the same rejection pass. The `continuum_mode` column is `two_sided` or `one_sided`. The script evaluates the continuum at the position of the minimum. The depth and the core ratio do not depend on the flux scale. The line sigma comes from step 4.
7. Clip outliers. For each accepted line, calculate the median offset of the other accepted lines within ±`CLIP_TREND_WINDOW_NM`/2 in wavelength. The line itself is not in this median. Use the global median if the line has fewer than `MIN_TREND_NEIGHBOURS` neighbours, or if the spectrum has fewer than 10 accepted lines. Sigma-clip the differences with `CLIP_SIGMA`. The script marks the clipped lines in the `clipped` column.
8. Find one global wavelength shift for each SOXS spectrum:
   1. The coarse shift is minus the sigma-clipped median of the accepted offsets.
   2. Apply the coarse shift. Measure the lines again with the narrower window `REFINE_HALF_WINDOW_NM`, and clip outliers.
   3. The global shift is the coarse shift minus the sigma-clipped median of the remaining offsets.

   If a spectrum has no accepted lines, the script records it as failed and goes on.
9. Measure the SOXS spectrum again on the shifted wavelengths, with the same window as the refine pass (`REFINE_HALF_WINDOW_NM`). The original offsets use `SEARCH_HALF_WINDOW_NM`.
10. For each line, calculate the SOXS − X-Shooter differential: the SOXS offset minus the median X-Shooter offset of the same line.
11. Write the SOXS CSV tables, the cutouts PDF, and the plots (see [Outputs](#outputs)). If no SOXS spectrum gives a result, the script prints a message and skips these files.
12. Run steps 4, 8, 9, and 10 on each X-Shooter spectrum, on the same validated measurement lines. The X-Shooter differential is the offset minus the median offset of the same line in the shifted X-Shooter spectra (`rebase_differentials_on_shifted_median`), not the validation median. The lower panel of the X-Shooter summary figure then shows the scatter between X-Shooter spectra. The script prints the X-Shooter results table (stage 4) and writes the X-Shooter files (see [Outputs](#outputs)). This step runs also when no SOXS spectrum gives a result.

**Caveat:** the X-Shooter spectra also validate the lines (step 5, offset smaller than `XSH_MAX_OFFSET_NM`). The X-Shooter shifts are therefore not independent of the line selection. Use them as a consistency check, not as an independent measurement.

Every spread in the output is a robust σ: 1.4826 times the median absolute deviation (MAD). The script prints a results table with the shift of each spectrum, and the median and standard deviation of all shifts (see [Terminal output](#terminal-output)). It also prints the number of validated lines and the X-Shooter control statistics. Step 12 prints the same table for the X-Shooter spectra. In the run on `soxs_extractions_0.20.0` with 20 X-Shooter spectra, the X-Shooter median shift was +0.0059 nm and the standard deviation was 0.0151 nm.

## Folder layout

| Path | Content |
| --- | --- |
| `soxs_telluric_wavelength_offsets.py` | The analysis script. |
| `reference/telluric_5_lines.dat` | HITRAN telluric lines in vacuum nm (766 lines, 1097 nm to 2478 nm). One wavelength on each line. |
| `data/` | Spectra and plots. Not in version control. |
| `legacy/` | A superseded script and its old plots. |

## How to run the script

The script has no command-line arguments. Edit the constants in the `# USER SETTINGS` block at the top of the file. Run it from inside this folder, because the paths are relative.

```bash
conda activate soxspipe
cd soxs_nir_analysis
python soxs_telluric_wavelength_offsets.py
```

The script needs `numpy`, `pandas`, `matplotlib`, `astropy`, and `scipy`. With `SHOW_FIG = True` it opens figure windows. With `SAVE_FIG = True` it saves the PNG files. Set `SHOW_FIG = False` to run without windows. Set `VERBOSE = True` to print the detail of each file (see [Terminal output](#terminal-output)).

## Settings

All settings are at the top of the script, in three blocks: `# USER SETTINGS`, `# ADVANCED SETTINGS (LINE MEASUREMENT)`, and `# INTERNAL CONSTANTS (DO NOT EDIT)`.

### User settings

Change these to choose the data, the cuts, and the output. The values below are the current values in the script.

| Constant | Current value | Meaning |
| --- | --- | --- |
| `SOXS_ROOT` | `data/soxs_extractions_0.20.0` | Folder of SOXS spectra. The script lists the other data sets in a comment (`data/soxs_extractions_0.17.1`, `data/soxs_extractions_0.19.0`). Replace the value to use one of them. |
| `TELL_FILE` | `reference/telluric_5_lines.dat` | HITRAN line list (vacuum nm). |
| `XSHOOTER_ROOT` | `data/xshooter_extractions` | Folder of X-Shooter products. |
| `SOXS_MATCH_STRING` | `["SOXS_LTT3218", "SOXS_Feige110", "SOXS_EG21"]` | List of texts. A SOXS spectrum is kept when its `OBS NAME` header contains at least one of them. |
| `MAX_SLIT_WIDTH_ARCSEC` | `5.0` | Widest slit (arcsec) of a SOXS spectrum to use and plot. `None` turns the cut off. |
| `XSHOOTER_MATCH_STRING` | `Hip012377_TELL_SLT` | Text that the X-Shooter header must contain. |
| `MAX_XSHOOTER_FILES` | `20` | Maximum number of X-Shooter spectra to load. |
| `NORMALIZE`, `NORM_MODE`, `NORM_WAVE_RANGE` | `True`, `"median"`, `(1671, 1676)` | Flux normalization (wavelengths in nm). `NORM_MODE` is `"median"`, `"mean"`, or `"max"`. |
| `SHOW_FIG` | `True` | Open each figure in a window. |
| `SAVE_FIG` | `True` | Write the PNG plots to `OUTDIR`. |
| `DIAGNOSTIC_CUTOUTS` | `True` | Write the cutouts PDF for the first spectrum of each instrument. |
| `TOPPANEL_WAVE_RANGE` | `(1700, 1850)` | Wavelength range (nm) of the top panel of the overview figure. |
| `OVERVIEW_ZOOM_WINDOW` | `(1750.0, 1752.0)` | Wavelength range (nm) of the zoom panel of the overview figure. |
| `XLIM_NM` | `None` | x-axis limits (nm) of the offset plots. `None` lets matplotlib choose. |
| `YLIM_OFFSET_NM` | `(-0.3, 0.3)` | y-axis limits (nm) of the offset plots. `None` lets matplotlib choose. |
| `VERBOSE` | `False` | Print the detail of each file (skipped files and the reason, load failures, saved paths) as well as the summary. |

### Advanced settings

These control how the script measures each line. Change them only to test the method.

| Constant | Current value | Meaning |
| --- | --- | --- |
| `SEARCH_HALF_WINDOW_NM` | `0.25` | Half-width (nm) of the search window around each line. |
| `REFINE_HALF_WINDOW_NM` | `0.15` | Half-width (nm) of the narrower window. Used in the refine pass of the global shift and to measure the shifted offsets. |
| `MAX_OFFSET_TO_ACCEPT_NM` | `SEARCH_HALF_WINDOW_NM` | An offset must be smaller than this (nm). The script also uses it in the refine pass. |
| `MIN_POINTS_IN_WINDOW` | `5` | Fewest points in a search window. |
| `MIN_HALF_WINDOW_PIXELS` | `3` | The window is never narrower than ± this many local pixel steps. |
| `PIXEL_STEP_SAMPLES_PER_SIDE` | `4` | Samples on each side of the line that the script uses to estimate the local pixel step. |
| `PARABOLA_REFINE` | `True` | Refine each minimum with a parabola. |
| `MIN_DEPTH` | `0.05` | Smallest fractional line depth (1 − lowest flux ÷ continuum). `None` turns the test off. |
| `MAX_CORE_RATIO` | `0.1` | A line with a lowest flux ÷ continuum below this value is `saturated`. `None` turns the test off. |
| `DEFAULT_LINE_SIGMA_NM` | `0.1` | Line sigma (nm) for the first pass, and the fallback when there are too few width fits. |
| `CORE_SIGMA_FACTOR` | `2.5` | Core half-width as a multiple of the line sigma. Points inside the core around the measured minimum are not used for the continuum. |
| `NEIGHBOUR_MASK_SIGMA_FACTOR` | `1.0` | Sideband pixels closer than this multiple of the line sigma to another HITRAN line (shifted by the known offset of the spectrum) are not used. A larger value removes more neighbour wings but leaves fewer lines with a sideband. |
| `SIDEBAND_WIDTH_NM` | `0.25` | Width (nm) of each sideband, measured outward from the core edge. |
| `MIN_SIDEBAND_POINTS` | `3` | Fewest sideband points for the two-sided continuum fit. At least one must be on each side of the line. |
| `MIN_ONE_SIDED_POINTS` | `3` | Fewest points on the longer side for a one-sided (flat) continuum, when the other side has no more than one point. |
| `CONTINUUM_REJECT_SIGMA` | `2.0` | Sideband points more than this many robust σ below the first fit are rejected before the second fit. |
| `MIN_POINTS_PER_SIDE_AFTER_REJECTION` | `2` | Fewest points on each side for the second fit. With fewer, the script keeps the first fit. |
| `MIN_WIDTH_LINES` | `10` | Fewest Gaussian fits for a line-width estimate. |
| `WIDTH_DEPTH_RANGE` | `(0.2, 0.8)` | Range of fractional depth for a line to count in the width estimate. |
| `WIDTH_FIT_HALF_WINDOW_NM` | `0.6` | Half-width (nm) of the window for the Gaussian fit. A line with another HITRAN line closer than this is not used. |
| `WIDTH_SIGMA_BOUNDS_NM` | `(0.02, 0.6)` | Bounds (nm) on the sigma of the Gaussian fit. |
| `MIN_WIDTH_FIT_POINTS` | `8` | Fewest points for a Gaussian fit. |
| `MIN_XSH_FRACTION` | `0.5` | Smallest fraction of X-Shooter spectra that must accept a line. |
| `MIN_XSH_SPECTRA` | `3` | Fewest X-Shooter spectra for line validation. |
| `XSH_MAX_OFFSET_NM` | `0.05` | Largest absolute X-Shooter offset (nm) for a line to count as accepted. |
| `CLIP_TREND_WINDOW_NM` | `20` | Full width (nm) of the wavelength window for the local median in outlier clipping. |
| `CLIP_SIGMA` | `3.0` | Sigma limit for clipping. The script also uses it for the clipped median of the global shift. |
| `MIN_LINES_FOR_TREND` | `10` | Fewest accepted lines for a local median. With fewer, clipping uses the global median. |
| `MIN_TREND_NEIGHBOURS` | `3` | Fewest neighbours for a local median. With fewer, the line uses the global median. |

The block also holds small numerical limits for the fits (`CONTINUUM_MIN_SIGMA_FRACTION`, `CONTINUUM_TOLERANCE`, `MIN_GAUSSIAN_AMPLITUDE`, `SIGMA_BOUND_LOW_FACTOR`, `SIGMA_BOUND_HIGH_FACTOR`, and `OTHER_LINE_TOLERANCE_NM`). Leave them as they are.

### Internal constants

The block `# INTERNAL CONSTANTS (DO NOT EDIT)` holds values that other parts of the script depend on. Do not change them. They include:

- `OUTDIR`: the output folder, `SOXS_ROOT / "plots_soxs_telluric_offsets"`.
- `OUTFILE_PREFIX`: the start of each SOXS output file name, `f"{'_'.join(SOXS_MATCH_STRING)}_telluric_offsets"`. With the current `SOXS_MATCH_STRING` it is `SOXS_LTT3218_SOXS_Feige110_SOXS_EG21_telluric_offsets`.
- `XSH_OUTFILE_PREFIX`: the start of each X-Shooter output file name, `f"XSHOOTER_{XSHOOTER_MATCH_STRING}_telluric_offsets"`. It is now `XSHOOTER_Hip012377_TELL_SLT_telluric_offsets`.
- `SOXS_FLUX_COL` (`FLUX_COUNTS`): the flux column. The script uses `extractedFluxOptimal` if this column is missing.
- `SLIT_HEADER_KEYS`: the header keys that hold the slit name (`HIERARCH ESO INS OPTI5 NAME`, `HIERARCH ESO INS SLIT NAME`, `HIERARCH ESO INS SLIT1 NAME`).
- `XSHOOTER_FILENAME` (`SDP_TELL_SLIT_FLUX_MERGE1D_NIR.fits`): the file name to search for under `XSHOOTER_ROOT`.
- `MAD_TO_SIGMA` (`1.4826`): the factor that changes the MAD to a σ.
- The output column lists, the rejection reasons, the plot colors, and the grid size of the plots (`N_ROWS`, `N_COLS`: `3`, `4`).

The code removes three older constants: `SHIFT_REFERENCE_WINDOW`, `SHIFT_POLY_DEGREE`, and `OFFSET_CLIP_NM`.

## Terminal output

The script prints a settings header, then four numbered stages:

1. `[1/4]` Loading the line list and spectra.
2. `[2/4]` Validating the HITRAN lines against X-shooter.
3. `[3/4]` Measuring the SOXS offsets.
4. `[4/4]` Measuring the X-shooter offsets (control).

The header shows the SOXS data folder, the SOXS targets and slit cut, the X-shooter data folder, the line list, and the output folder.

The file scan prints one summary line for each instrument. For example, `SOXS: 15 files, 10 kept, 5 skipped, 0 failed`. A file counts as skipped when a filter rejects it (target, slit width, file name, or the X-shooter limit). It counts as failed when it cannot be loaded.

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

At the end, the script lists each failed file with its instrument and error text. The last line is `Wrote N files to <OUTDIR>`.

By default the script does not print each skipped file or each saved path. Set `VERBOSE = True` to print them. A warning, such as an unknown slit width, always prints.

## Wavelength conversion

The HITRAN line list is in vacuum wavelengths. The SOXS and X-Shooter spectra are in air wavelengths. The function `vac_to_air_um` converts a vacuum wavelength in micrometers to an air wavelength. It divides the wavelength by the refractive index `n`. The index uses the constants `a = 8.34213e-5`, `b1 = 2.406030e-2`, `c1 = 130.0`, `b2 = 1.5997e-4`, and `c2 = 38.9`, as written in the script.

`load_hitran_air_nm` reads the file, converts nm to micrometers, converts to air, converts back to nm, and removes duplicates. The script does this once, before it uses the lines.

## Outputs

The script writes to `<SOXS_ROOT>/plots_soxs_telluric_offsets/`. It writes no SOXS files if no SOXS spectrum gives a result. It writes the X-Shooter files in the same folder (see [X-Shooter outputs](#x-shooter-outputs)).

The script always writes these CSV files, also when `SAVE_FIG = False`:

- `<OUTFILE_PREFIX>_lines.csv`. One row for each measured line of each spectrum. The SOXS spectra have an `original` and a `shifted` row for each line. The X-Shooter spectra have an `original` row. Columns: `spectrum`, `instrument`, `version`, `line_nm`, `wmin_nm`, `offset_nm`, `depth`, `core_flux`, `continuum`, `core_ratio`, `continuum_mode`, `parabola_fallback`, `reason`, `clipped`, `differential_nm`.
- `<OUTFILE_PREFIX>_summary.csv`. One row for each spectrum, with the shift, the line sigma (`line_sigma_nm`), the number of width fits (`n_width_fits`), the number of failed fits (`n_width_failed`), the robust σ of the fitted sigmas (`line_sigma_mad_nm`), the number of lines, the median and robust σ of the offsets and of the differentials, a count for each rejection reason, and a count for each continuum mode (`mode_two_sided`, `mode_one_sided`). A file that fails to load or measure gets a row with `status` set to `failed` and the error text.
- `<OUTFILE_PREFIX>_reference_lines.csv`. One row for each HITRAN line, with the X-Shooter validation result (`n_measured`, `n_accepted`, `fraction`, `median_offset_nm`, `is_valid`, `validation_available`).

When `DIAGNOSTIC_CUTOUTS = True`, the script writes `<OUTFILE_PREFIX>_cutouts.pdf`. It shows the flux around each line of the first SOXS spectrum (original wavelengths), in wavelength order, so accepted, rejected, and clipped lines are mixed. It leaves out `too_few_points` lines. It writes no file if no line is left. The panel border and the cross at the measured minimum show the status of the line: green for accepted, orange for clipped, and red for rejected (`CUTOUT_STATUS_COLORS`). The panel title also gives the status (`ok`, `clipped`, or the reject reason). Each panel shows the flux samples (blue dots), the HITRAN line (orange dashed line), and the measured minimum (a cross). It also shows the continuum (a purple horizontal line over the sideband range), the sideband points that the continuum fit used (open cyan squares), and the core region (grey shading). The sideband points are the pixels that remain after the script removes the core and the pixels near other HITRAN lines. The x-axis is wide enough to show the sidebands. Each page has one legend at the bottom that explains these items.

When `SAVE_FIG = True`, the script writes these PNG files:

- `<OUTFILE_PREFIX>_page01.png`, `_page02.png`, and so on. Each page is a grid of panels with the offset to HITRAN against HITRAN wavelength for each spectrum. Each panel shows the original and the shifted offsets of the accepted, unclipped lines.
- `<OUTFILE_PREFIX>_summary.png`. Two panels. The top panel shows all offsets. The bottom panel shows the shifted SOXS − X-Shooter differentials.

### X-Shooter outputs

The script writes these files with the start `XSH_OUTFILE_PREFIX`, in the same folder:

- `<XSH_OUTFILE_PREFIX>_lines.csv`. Same columns as the SOXS file. Each X-Shooter spectrum has an `original` and a `shifted` row for each line. The `differential_nm` column is the offset minus the per-line median of the shifted X-Shooter spectra.
- `<XSH_OUTFILE_PREFIX>_summary.csv`. One row for each X-Shooter spectrum, with the same columns as the SOXS summary. It also lists each file that failed to load and each spectrum whose shift failed, with `status` set to `failed` and the error text. The script writes it also when every shift fails. It then writes no plots.
- `<XSH_OUTFILE_PREFIX>_cutouts.pdf`, when `DIAGNOSTIC_CUTOUTS = True`. The cutouts of the first X-Shooter spectrum.
- `<XSH_OUTFILE_PREFIX>_page01.png`, `_page02.png`, and so on, and `<XSH_OUTFILE_PREFIX>_summary.png`, when `SAVE_FIG = True`. These have the same layout as the SOXS plots. The original offsets are orange and the shifted offsets are red.

The script writes no `reference_lines` file for X-Shooter. The SOXS `_lines.csv` and `_summary.csv` are the same as before, and still hold the X-Shooter control rows.

A new run overwrites files that have the same name. Files from earlier runs that used a different prefix stay in the folder.

## Data sets

Each folder in `data/` holds NIR extracted, merged spectra (`*_NIR_*_EXTRACTED_MERGED.fits`) and the folder `plots_soxs_telluric_offsets/`.

| Folder | Content |
| --- | --- |
| `soxs_extractions_0.17.1/` | Spectra reduced with the tagged release 0.17.1 of `soxspipe`. |
| `soxs_extractions_0.19.0/` | The same exposures, reduced with `soxspipe` 0.19.0. It also holds `_F1` to `_F5` variants of some exposures. |
| `soxs_extractions_0.20.0/` | Spectra reduced with `soxspipe` 0.20.0. This set is the default `SOXS_ROOT`. |
| `xshooter_extractions/` | Archival ESO X-Shooter products. One `SDP_TELL_SLIT_FLUX_MERGE1D_NIR.fits` file in each folder named with a UUID. Files in a `_CorrOn` folder are skipped (`is_in_corron_path`). |
| `tmp/` | Working copies of single spectra. `tmp/hide/` holds intermediate `soxspipe` debug products for one exposure. |

The folders `soxs_extractions_0.17.1/` and `xshooter_extractions/` each hold a `list_spectra_parameters.sh` file. It lists the `DATE-OBS` header of each file with `fitsheader`. The VIS spectra of the three `soxs_extractions_*` sets are in `../soxs_uvvis_analysis/data/`.

## Compare pipeline versions

The three `soxs_extractions_*` folders hold the same standard-star exposures. Each folder has a different version of the pipeline. To compare versions:

1. Set `SOXS_ROOT` to the first folder. Run the script.
2. Set `SOXS_ROOT` to the next folder. Run the script.
3. Compare the median shift in the terminal and the plots in each `plots_soxs_telluric_offsets/` folder.

`soxs_extractions_0.17.1/` holds 12 NIR spectra, `soxs_extractions_0.19.0/` holds 24, and `soxs_extractions_0.20.0/` holds 5. The script keeps only the spectra that match `SOXS_MATCH_STRING`, so the count that it reports can differ between folders.

## Run the tests

The tests use synthetic spectra. Run them from inside this folder:

```bash
conda activate soxspipe
MPLBACKEND=Agg python -m pytest tests/
```

## Known limitation

The core is `CORE_SIGMA_FACTOR` line sigmas wide, so the sidebands start about 2.5σ from the minimum. The script estimates the width of each spectrum. In the `soxs_extractions_0.19.0` and `tmp` data (EG21) the median line sigma is 0.081 to 0.146 nm for the SOXS spectra and 0.073 to 0.126 nm (median 0.093 nm) for the X-Shooter spectra. At 2.5σ a Gaussian line is still about 4 percent of its depth below the continuum, so the fitted continuum can stay slightly low for a broad line.

The wide sidebands remove many pixels. In crowded regions a line can have no usable sideband on one side. The script then uses a flat one-sided continuum when the other side has enough points. In the EG21 run of 2026-10-26 this applied to about 12 to 13 percent of the SOXS lines and 8 percent of the X-Shooter lines. A flat continuum ignores any slope. The bias is about the continuum slope times the distance of the sideband from the minimum (about 0.4 nm⁻¹ × 0.22 nm ≈ 0.09 for a slope of 0.4 per nm), so a one-sided depth is less certain on a sloping spectrum. A line with too few points on both sides gets `no_continuum` (about 2 percent of the X-Shooter lines in that run). Look at the cutouts PDF to check the rejected lines.

## Legacy

`legacy/` holds an older script and its plots. They are superseded. Do not use them.
