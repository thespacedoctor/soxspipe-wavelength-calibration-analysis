#!/usr/bin/env python3
"""*Measure the wavelength offsets of SOXS NIR spectra against HITRAN telluric lines*

The script finds the telluric absorption lines of a HITRAN line list in SOXS standard-star spectra, measures how far each line sits from its HITRAN wavelength, and derives one global shift per spectrum. X-shooter spectra of a telluric standard are measured the same way: they validate the line list and act as a control.

**Usage:**

Edit the USER SETTINGS block below, then run the script from the ``soxs_nir_analysis`` folder:

    python soxs_telluric_wavelength_offsets.py

Tables and plots are written to ``OUTDIR`` (a folder inside ``SOXS_ROOT``). See ``README.md`` for the method.
"""
import re
import warnings
from collections.abc import Callable
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.stats import sigma_clip, sigma_clipped_stats
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import ScalarFormatter
from scipy.optimize import OptimizeWarning, curve_fit

# =========================
# USER SETTINGS
# =========================
# SOXS DATA SET TO ANALYSE. OTHER SETS: data/soxs_extractions_0.17.1, data/soxs_extractions_0.19.0.
SOXS_ROOT = Path("data/soxs_extractions_0.20.0")
# HITRAN TELLURIC LINE LIST (VACUUM NM, ONE LINE PER ROW).
TELL_FILE = Path("reference/telluric_5_lines.dat")
# FOLDER TREE OF ARCHIVAL X-SHOOTER TELLURIC-STANDARD SPECTRA.
XSHOOTER_ROOT = Path("data/xshooter_extractions")

# A SOXS SPECTRUM IS KEPT WHEN ANY OF THESE STRINGS MATCHES ITS OBSERVATION NAME.
SOXS_MATCH_STRING = ["SOXS_LTT3218", "SOXS_Feige110", "SOXS_EG21", "SOXS_GD71"]
# MAXIMUM SLIT WIDTH (ARCSEC) OF SOXS SPECTRA TO USE; NONE DISABLES THE CUT.
# THE WIDTH IS READ FROM SLIT_HEADER_KEYS, THEN THE FILE NAME, THEN THE OBS NAME; WITH NO WIDTH THE SPECTRUM IS KEPT.
MAX_SLIT_WIDTH_ARCSEC = 5.0
# MINIMUM MEDIAN SNR (HEADER KEY ESO QC SNR MEDIAN) OF SOXS SPECTRA TO USE; NONE DISABLES THE CUT.
# A SPECTRUM WITHOUT THE KEY (E.G. SOXSPIPE 0.17.1 PRODUCTS) IS KEPT WITH A WARNING.
MIN_MEDIAN_SNR = 15.0
# MINIMUM NUMBER OF GOOD LINES (ACCEPTED AND NOT CLIPPED, AFTER THE GLOBAL SHIFT) A SOXS SPECTRUM NEEDS TO BE USED.
# A SPECTRUM WITH FEWER IS LISTED AS FAILED; NONE DISABLES THE CUT. THE X-SHOOTER SPECTRA ARE NOT CUT.
MIN_GOOD_LINES = 100
# AN X-SHOOTER SPECTRUM IS KEPT WHEN THIS STRING MATCHES ITS OBSERVATION NAME.
XSHOOTER_MATCH_STRING = "Hip012377_TELL_SLT"
# MAXIMUM NUMBER OF X-SHOOTER SPECTRA TO LOAD.
MAX_XSHOOTER_FILES = 20

# NORMALISE EACH SPECTRUM BY ITS FLUX IN NORM_WAVE_RANGE (NM); NORM_MODE IS "median", "mean" OR "max".
NORMALIZE = True
NORM_MODE = "median"
NORM_WAVE_RANGE = (1671, 1676)

# SHOW_FIG OPENS EACH FIGURE IN A WINDOW; SAVE_FIG WRITES THE PNG PLOTS TO OUTDIR.
SHOW_FIG = True
SAVE_FIG = True
# WRITE A PDF OF PER-LINE CUTOUTS FOR THE FIRST SPECTRUM OF EACH INSTRUMENT.
DIAGNOSTIC_CUTOUTS = True
# WAVELENGTH RANGE (NM) OF THE SPECTRUM OVERVIEW PLOT AND OF ITS ZOOMED PANEL.
TOPPANEL_WAVE_RANGE = (1700, 1850)
OVERVIEW_ZOOM_WINDOW = (1750.0, 1752.0)
# AXIS LIMITS (NM) OF THE OFFSET PLOTS; NONE LETS MATPLOTLIB CHOOSE.
XLIM_NM = None
YLIM_OFFSET_NM = (-0.3, 0.3)

# PRINT PER-FILE DETAIL (SKIPPED FILES, SAVED PATHS) AS WELL AS THE SUMMARY.
VERBOSE = False

# =========================
# ADVANCED SETTINGS (LINE MEASUREMENT)
# =========================
# CHANGE THESE ONLY TO TEST THE METHOD.

# HALF-WIDTH (NM) OF THE SEARCH WINDOW FOR THE FLUX MINIMUM AROUND EACH HITRAN LINE.
SEARCH_HALF_WINDOW_NM = 0.25
# HALF-WIDTH (NM) OF THE NARROWER WINDOW USED IN THE REFINE PASS OF THE GLOBAL SHIFT AND FOR THE SHIFTED OFFSETS.
REFINE_HALF_WINDOW_NM = 0.15
# AN OFFSET MUST BE SMALLER THAN THIS (NM) FOR THE LINE TO BE ACCEPTED.
MAX_OFFSET_TO_ACCEPT_NM = SEARCH_HALF_WINDOW_NM

# FEWEST FLUX POINTS IN A SEARCH WINDOW; FEWER GIVES "too_few_points".
MIN_POINTS_IN_WINDOW = 5
# WINDOW NEVER NARROWER THAN +/- THIS MANY LOCAL PIXEL STEPS.
MIN_HALF_WINDOW_PIXELS = 3
# SAMPLES EITHER SIDE OF THE LINE USED TO ESTIMATE THE LOCAL PIXEL STEP.
PIXEL_STEP_SAMPLES_PER_SIDE = 4
# REFINE EACH MINIMUM WITH A PARABOLA THROUGH THE THREE POINTS AROUND IT.
PARABOLA_REFINE = True
# SMALLEST LINE DEPTH (1 - LOWEST FLUX / CONTINUUM); SHALLOWER GIVES "too_shallow". NONE DISABLES THE TEST.
MIN_DEPTH = 0.05
# LOWEST FLUX / CONTINUUM BELOW THIS GIVES "saturated". NONE DISABLES THE TEST.
MAX_CORE_RATIO = 0.1

# LOCAL CONTINUUM: A STRAIGHT LINE FITTED TO SIDEBANDS OUTSIDE THE LINE CORE, WHICH SCALES WITH THE LINE WIDTH.
# LINE SIGMA (NM) FOR THE FIRST PASS, AND THE FALLBACK WHEN THERE ARE TOO FEW WIDTH FITS.
DEFAULT_LINE_SIGMA_NM = 0.1
# CORE HALF-WIDTH AS A MULTIPLE OF THE LINE SIGMA; THE CORE IS LEFT OUT OF THE CONTINUUM FIT.
CORE_SIGMA_FACTOR = 2.5
# SIDEBAND PIXELS CLOSER THAN THIS MULTIPLE OF THE LINE SIGMA TO ANOTHER HITRAN LINE ARE LEFT OUT.
NEIGHBOUR_MASK_SIGMA_FACTOR = 1.0
# WIDTH (NM) OF EACH SIDEBAND, MEASURED OUTWARD FROM THE CORE EDGE.
SIDEBAND_WIDTH_NM = 0.25
# FEWEST SIDEBAND POINTS FOR A TWO-SIDED FIT, WITH AT LEAST ONE ON EACH SIDE.
MIN_SIDEBAND_POINTS = 3
# FEWEST POINTS ON THE LONGER SIDE FOR A FLAT ONE-SIDED CONTINUUM, WHEN THE OTHER SIDE HAS ONE POINT OR NONE.
MIN_ONE_SIDED_POINTS = 3
# FEWEST POINTS ON EACH SIDE FOR THE SECOND FIT; WITH FEWER, THE FIRST FIT IS KEPT.
MIN_POINTS_PER_SIDE_AFTER_REJECTION = 2
# SIDEBAND POINTS MORE THAN THIS MANY ROBUST SIGMA BELOW THE FIRST FIT ARE REJECTED BEFORE THE SECOND FIT.
CONTINUUM_REJECT_SIGMA = 2.0
# NUMERICAL LIMITS OF THE CONTINUUM FIT; LEAVE AS IS.
CONTINUUM_MIN_SIGMA_FRACTION = 1e-3
CONTINUUM_TOLERANCE = 1e-9

# LINE WIDTH: MEDIAN GAUSSIAN SIGMA OF ISOLATED, MODERATELY DEEP LINES FROM A COARSE FIRST PASS.
# FEWEST GAUSSIAN FITS FOR A WIDTH ESTIMATE; WITH FEWER, DEFAULT_LINE_SIGMA_NM IS USED.
MIN_WIDTH_LINES = 10
# RANGE OF LINE DEPTH FOR A LINE TO COUNT IN THE WIDTH ESTIMATE.
WIDTH_DEPTH_RANGE = (0.2, 0.8)
# HALF-WIDTH (NM) OF THE GAUSSIAN FIT WINDOW; A LINE WITH ANOTHER HITRAN LINE CLOSER THAN THIS IS NOT USED.
WIDTH_FIT_HALF_WINDOW_NM = 0.6
# BOUNDS (NM) ON THE FITTED GAUSSIAN SIGMA.
WIDTH_SIGMA_BOUNDS_NM = (0.02, 0.6)
# FEWEST FLUX POINTS FOR A GAUSSIAN FIT.
MIN_WIDTH_FIT_POINTS = 8
# NUMERICAL LIMITS OF THE GAUSSIAN FIT; LEAVE AS IS.
MIN_GAUSSIAN_AMPLITUDE = 1e-6
SIGMA_BOUND_LOW_FACTOR = 1.01
SIGMA_BOUND_HIGH_FACTOR = 0.99
OTHER_LINE_TOLERANCE_NM = 1e-6

# X-SHOOTER REFERENCE VALIDATION OF THE HITRAN LINE LIST.
# SMALLEST FRACTION OF THE X-SHOOTER SPECTRA COVERING A LINE THAT MUST ACCEPT IT.
MIN_XSH_FRACTION = 0.5
# FEWEST X-SHOOTER SPECTRA FOR VALIDATION; WITH FEWER, ALL HITRAN LINES ARE MEASURED.
MIN_XSH_SPECTRA = 3
# LARGEST ABSOLUTE X-SHOOTER OFFSET (NM) FOR A LINE TO COUNT AS ACCEPTED.
XSH_MAX_OFFSET_NM = 0.05

# OUTLIER CLIPPING OF OFFSETS AGAINST A LOCAL MEDIAN TREND.
# FULL WIDTH (NM) OF THE WAVELENGTH WINDOW FOR THE LOCAL MEDIAN.
CLIP_TREND_WINDOW_NM = 20
# SIGMA LIMIT FOR CLIPPING, ALSO USED FOR THE CLIPPED MEDIAN OF THE GLOBAL SHIFT.
CLIP_SIGMA = 3.0
# FEWEST ACCEPTED LINES FOR A LOCAL MEDIAN; WITH FEWER, CLIPPING USES THE GLOBAL MEDIAN.
MIN_LINES_FOR_TREND = 10
# FEWEST NEIGHBOURS FOR A LOCAL MEDIAN; WITH FEWER, THE LINE USES THE GLOBAL MEDIAN.
MIN_TREND_NEIGHBOURS = 3

# =========================
# INTERNAL CONSTANTS (DO NOT EDIT)
# =========================
OUTDIR = SOXS_ROOT / "plots_soxs_telluric_offsets"
OUTFILE_PREFIX = f"{'_'.join(SOXS_MATCH_STRING)}_telluric_offsets"
XSH_OUTFILE_PREFIX = f"XSHOOTER_{XSHOOTER_MATCH_STRING}_telluric_offsets"

SOXS_FLUX_COL = "FLUX_COUNTS"
SNR_HEADER_KEY = "HIERARCH ESO QC SNR MEDIAN"
SLIT_HEADER_KEYS = ["HIERARCH ESO INS OPTI5 NAME", "HIERARCH ESO INS SLIT NAME", "HIERARCH ESO INS SLIT1 NAME"]
XSHOOTER_FILENAME = "SDP_TELL_SLIT_FLUX_MERGE1D_NIR.fits"
MAD_TO_SIGMA = 1.4826

# NUMBER OF STAGES PRINTED BY MAIN.
N_STAGES = 4

RESULT_COLUMNS = [
    "wmin_nm",
    "offset_nm",
    "depth",
    "core_flux",
    "continuum",
    "core_ratio",
    "continuum_mode",
    "parabola_fallback",
    "ok",
    "reason",
]
LINES_TABLE_COLUMNS = [
    "line_nm",
    "wmin_nm",
    "offset_nm",
    "depth",
    "core_flux",
    "continuum",
    "core_ratio",
    "continuum_mode",
    "parabola_fallback",
    "reason",
    "clipped",
]
CONTINUUM_MODES = ["two_sided", "one_sided"]
LOADER_ERRORS = (OSError, KeyError, ValueError, TypeError)
REASONS = ["ok", "too_few_points", "edge_minimum", "no_continuum", "too_shallow", "saturated", "offset_too_large"]

N_ROWS = 3
N_COLS = 4
PANELS_PER_FIG = N_ROWS * N_COLS

CUTOUT_FLUX_COLOR = "tab:blue"
CUTOUT_CONTINUUM_COLOR = "tab:purple"
CUTOUT_SIDEBAND_COLOR = "tab:cyan"
CUTOUT_CORE_COLOR = "tab:gray"
CUTOUT_HITRAN_COLOR = "tab:orange"
# COLOUR OF THE MINIMUM MARKER AND THE PANEL BORDER FOR EACH LINE STATUS.
CUTOUT_STATUS_COLORS = {"accepted": "tab:green", "clipped": "tab:orange", "rejected": "tab:red"}
CUTOUT_BORDER_WIDTH = 2.0
# FRACTION OF THE CUTOUT PAGE HEIGHT RESERVED FOR THE LEGEND.
CUTOUT_LEGEND_SPACE = 0.04

COLOR_SOXS = "tab:cyan"
COLOR_SOXS_SHIFTED = "tab:blue"
COLOR_XSH = "tab:orange"
COLOR_XSH_SHIFTED = "tab:red"

# PLOT LABEL AND (ORIGINAL, SHIFTED) COLOURS FOR EACH INSTRUMENT.
INSTRUMENT_STYLE = {
    "SOXS": {"label": "SOXS", "colors": (COLOR_SOXS, COLOR_SOXS_SHIFTED)},
    "XSHOOTER": {"label": "X-shooter", "colors": (COLOR_XSH, COLOR_XSH_SHIFTED)},
}


# =========================
# TERMINAL OUTPUT
# =========================
def log_step(stage: int, message: str) -> None:
    """*print a numbered stage header*

    **Key Arguments:**

    - ``stage`` -- the stage number, from 1 to ``N_STAGES``
    - ``message`` -- what the stage does
    """
    print(f"\n[{stage}/{N_STAGES}] {message}")


def log_detail(message: str) -> None:
    """*print an indented detail line, only when ``VERBOSE`` is true*

    **Key Arguments:**

    - ``message`` -- the detail to print
    """
    if VERBOSE:
        print(f"    {message}")


def log_file_counts(label: str, nFiles: int, nKept: int, nFailed: int) -> None:
    """*print one summary line for the file scan of one instrument*

    **Key Arguments:**

    - ``label`` -- the instrument name to print
    - ``nFiles`` -- the number of files found
    - ``nKept`` -- the number of spectra loaded
    - ``nFailed`` -- the number of files that could not be read
    """
    nSkipped = nFiles - nKept - nFailed
    files = "file" if nFiles == 1 else "files"
    print(f"  {label}: {nFiles} {files}, {nKept} kept, {nSkipped} skipped, {nFailed} failed")


def trim_common_suffix(names: list[str]) -> list[str]:
    """*remove the ending that all names share, cut at a "_" or "/" separator, so that the names fit a terminal table*

    **Key Arguments:**

    - ``names`` -- the spectrum names

    **Return:**

    - ``trimmed`` -- the names without their shared ending; a single name, or a list with duplicate names, is returned unchanged

    **Usage:**

        trim_common_suffix(["a/SDP.fits", "b/SDP.fits"])  # ["a", "b"]
    """
    # DUPLICATE NAMES SHARE THEIR WHOLE LENGTH, SO TRIMMING WOULD ONLY HIDE WHAT LITTLE TELLS THEM APART.
    if len(names) < 2 or len(set(names)) < len(names):
        return list(names)

    reversedNames = [name[::-1] for name in names]
    nCommon = 0
    for chars in zip(*reversedNames):
        if len(set(chars)) > 1:
            break
        nCommon += 1

    # CUT THE SHARED ENDING AT ITS FIRST SEPARATOR, SO NO NAME LOSES PART OF A TOKEN.
    suffix = names[0][len(names[0]) - nCommon :]
    cuts = [i for i in (suffix.find("_"), suffix.find("/")) if i >= 0]
    if not cuts:
        return list(names)
    cutLength = nCommon - min(cuts)
    trimmed = [name[: len(name) - cutLength] for name in names]

    return list(names) if any(not name for name in trimmed) else trimmed


# =========================
# BASIC UTILITIES
# =========================
def vac_to_air_um(wave_um):
    # CONVERT VACUUM WAVELENGTHS (UM) TO AIR WAVELENGTHS (UM).
    wave_um = np.asarray(wave_um, dtype=float)

    a = 8.34213e-5
    b1 = 2.406030e-2
    c1 = 130.0
    b2 = 1.5997e-4
    c2 = 38.9

    n = 1.0 + a + wave_um**2 * b1 / (wave_um**2 * c1 - 1.0) + wave_um**2 * b2 / (wave_um**2 * c2 - 1.0)

    return wave_um / n


def load_hitran_air_nm(filepath: Path):
    # LOAD HITRAN LINES IN VACUUM NM AND CONVERT TO AIR NM.
    if not filepath.exists():
        raise FileNotFoundError(f"Missing HITRAN/telluric file: {filepath}")

    lines_nm_vac = np.loadtxt(filepath, dtype=float)
    lines_nm_vac = np.atleast_1d(lines_nm_vac)
    lines_nm_vac = lines_nm_vac[np.isfinite(lines_nm_vac)]

    lines_um_air = vac_to_air_um(lines_nm_vac / 1000.0)
    lines_nm_air = lines_um_air * 1000.0

    return np.unique(lines_nm_air)


def get_header_value(header, keys, default="UNKNOWN"):
    # RETURN FIRST NON-EMPTY HEADER VALUE FROM CANDIDATE KEYS.
    for key in keys:
        if key in header:
            val = str(header[key]).strip()
            if val:
                return val
    return default


def get_date_obs(header):
    # RETURN BEST-AVAILABLE OBSERVATION DATE KEY.
    return get_header_value(
        header,
        ["DATE-OBS", "DATE_OBS", "HIERARCH ESO OBS START", "MJD-OBS"],
        default="UNKNOWN",
    )


def clean_spectrum(wave, flux):
    # FILTER NON-FINITE VALUES, SORT BY WAVELENGTH, AND DROP DUPLICATES.
    wave = np.asarray(wave, dtype=float).ravel()
    flux = np.asarray(flux, dtype=float).ravel()

    good = np.isfinite(wave) & np.isfinite(flux)
    wave = wave[good]
    flux = flux[good]

    order = np.argsort(wave)
    wave = wave[order]
    flux = flux[order]

    wave, idx = np.unique(wave, return_index=True)
    flux = flux[idx]

    return wave, flux


def normalize_flux(wave_nm, flux, filepath):
    # NORMALIZE FLUX WITHIN A CONFIGURED WAVELENGTH WINDOW.
    if not NORMALIZE:
        return flux

    if NORM_WAVE_RANGE is not None:
        wmin, wmax = NORM_WAVE_RANGE
        mask = (wave_nm >= wmin) & (wave_nm <= wmax) & np.isfinite(flux)
    else:
        mask = np.isfinite(flux)

    if np.sum(mask) < 5:
        raise ValueError(f"Not enough points in normalization range {NORM_WAVE_RANGE} for {filepath}")

    if NORM_MODE == "median":
        norm = np.nanmedian(flux[mask])
    elif NORM_MODE == "mean":
        norm = np.nanmean(flux[mask])
    elif NORM_MODE == "max":
        norm = np.nanmax(flux[mask])
    else:
        raise ValueError(f"Unknown NORM_MODE: {NORM_MODE}")

    if not np.isfinite(norm) or norm == 0:
        raise ValueError(f"Invalid normalization value {norm} for {filepath}")

    return flux / norm


def chunks(seq, size):
    # YIELD FIXED-SIZE CHUNKS WITH 1-BASED PAGE INDEX.
    for i in range(0, len(seq), size):
        yield i // size + 1, seq[i : i + size]


# =========================
# READ SOXS
# =========================
def parse_slit_width_from_text(text: str) -> float | None:
    # PARSE "SLIT<WIDTH>" FROM TEXT, E.G. "SLIT1_0" OR "SLIT1.0" GIVE 1.0, "slit5" GIVES 5.0; NONE WHEN ABSENT.
    m = re.search(r"slit[_\-\s]*(\d+)(?:[._](\d+))?", str(text), re.IGNORECASE)
    if not m:
        return None
    return float(f"{m.group(1)}.{m.group(2) or 0}")


def get_slit_width_arcsec(header, filepath: Path | None = None, obs_name: str = "") -> float | None:
    # PARSE THE SLIT WIDTH (ARCSEC) OF ONE EXPOSURE; NONE WHEN UNAVAILABLE.
    # ORDER: SLIT HEADER KEYWORD, THEN FILENAME, THEN OBS NAME. THE OBS NAME COMES LAST
    # BECAUSE IT NAMES THE WHOLE OB AND CAN LIST SEVERAL SLITS (E.G. "..._slit5_slit1_stare_nod").
    slit = get_header_value(header, SLIT_HEADER_KEYS, default="")
    if slit:
        width = parse_slit_width_from_text(str(slit))
        if width is not None:
            return width
        # HEADER VALUE MAY BE A BARE NUMBER WITH NO "SLIT" PREFIX, E.G. "1.0".
        match = re.search(r"(\d+(?:\.\d+)?)", str(slit))
        if match:
            return float(match.group(1))

    if filepath is not None:
        width = parse_slit_width_from_text(filepath.name)
        if width is not None:
            return width

    # AN OBS NAME LISTING MORE THAN ONE DISTINCT SLIT CANNOT NAME THIS EXPOSURE'S SLIT.
    obsWidths = {parse_slit_width_from_text(part) for part in re.findall(r"slit[_\-\s]*\d+(?:[._]\d+)?", obs_name, re.IGNORECASE)}
    return obsWidths.pop() if len(obsWidths) == 1 else None


def get_median_snr(header) -> float | None:
    # RETURN THE PIPELINE'S MEDIAN SNR FROM THE HEADER, OR NONE WHEN MISSING OR NOT FINITE.
    value = header.get(SNR_HEADER_KEY)
    try:
        snr = float(value)
    except (TypeError, ValueError):
        return None
    return snr if np.isfinite(snr) else None


def read_soxs_spectrum(filepath: Path):
    # READ ONE SOXS SPECTRUM AND STANDARDIZE ITS FIELDS.
    with fits.open(filepath) as hdul:
        header = hdul[0].header
        data = hdul[1].data
        colnames = data.columns.names

        # FILTER TO THE TARGET OBSERVATION NAME.
        obs_name = get_header_value(
            header,
            ["HIERARCH ESO OBS NAME", "OBS.NAME", "OBSNAME", "OBJECT"],
        )

        if not any(match.upper() in obs_name.upper() for match in SOXS_MATCH_STRING):
            log_detail(f"SOXS {filepath.name}: skipped, other target ({obs_name})")
            return None

        # SKIP SPECTRA OBSERVED WITH A SLIT WIDER THAN THE MAXIMUM.
        slitWidth = get_slit_width_arcsec(header, filepath, obs_name)
        if MAX_SLIT_WIDTH_ARCSEC is not None:
            # ALWAYS PRINTED, NOT ONLY WHEN VERBOSE: THE SLIT CUT CANNOT BE APPLIED TO THIS SPECTRUM.
            if slitWidth is None:
                print(f"  ! SOXS {filepath.name}: slit width unknown, kept")
            elif slitWidth > MAX_SLIT_WIDTH_ARCSEC:
                log_detail(f"SOXS {filepath.name}: skipped, slit {slitWidth} > {MAX_SLIT_WIDTH_ARCSEC} arcsec")
                return None

        # SKIP SPECTRA WITH A MEDIAN SNR BELOW THE MINIMUM.
        snr = get_median_snr(header)
        if MIN_MEDIAN_SNR is not None:
            # ALWAYS PRINTED, NOT ONLY WHEN VERBOSE: THE SNR CUT CANNOT BE APPLIED TO THIS SPECTRUM.
            if snr is None:
                print(f"  ! SOXS {filepath.name}: median SNR unknown, kept")
            elif snr < MIN_MEDIAN_SNR:
                log_detail(f"SOXS {filepath.name}: skipped, median SNR {snr:.1f} < {MIN_MEDIAN_SNR}")
                return None

        # CHOOSE THE BEST AVAILABLE WAVELENGTH COLUMN.
        if "WAVE" in colnames:
            wave_col = "WAVE"
        elif "wavelengthMean" in colnames:
            wave_col = "wavelengthMean"
        else:
            raise KeyError(f"No WAVE/wavelengthMean column in {filepath}")

        # CHOOSE THE PREFERRED FLUX COLUMN WITH FALLBACK.
        flux_col = SOXS_FLUX_COL
        if flux_col not in colnames:
            flux_col = "extractedFluxOptimal"

        if flux_col not in colnames:
            raise KeyError(f"No {flux_col} column in {filepath}. Columns: {colnames}")

        wave_nm = np.asarray(data[wave_col], dtype=float)
        flux = np.asarray(data[flux_col], dtype=float)
        date_obs = get_date_obs(header)

    wave_nm, flux = clean_spectrum(wave_nm, flux)
    flux = normalize_flux(wave_nm, flux, filepath)

    # LABEL THE OBSERVING MODE FROM THE FILENAME.
    if "STARE" in filepath.name.upper():
        mode = "stare"
    elif "NOD" in filepath.name.upper():
        mode = "nodding"
    else:
        mode = "unknown"

    return {"instrument": "SOXS", "wave": wave_nm, "flux": flux, "date": date_obs, "file": filepath, "mode": mode, "snr": snr}


def try_read(reader: Callable[[Path], dict | None], filepath: Path, instrument: str) -> tuple[dict | None, dict | None]:
    # READ ONE FILE, RECORDING EXPECTED FITS/DATA ERRORS INSTEAD OF RAISING THEM.
    try:
        return reader(filepath), None
    except LOADER_ERRORS as e:
        error = f"{type(e).__name__}: {e}"
        log_detail(f"{instrument} {filepath.name}: failed, {error}")
        return None, {"instrument": instrument, "file": filepath, "error": error}


def find_soxs_spectra() -> tuple[list, list]:
    # SCAN THE SOXS DIRECTORY AND LOAD MATCHING FILES; RETURN (SPECTRA, FAILED FILES).
    files = sorted(set(SOXS_ROOT.glob("*_EXTRACTED_ME*.fits")) | set(SOXS_ROOT.glob("*SOXS_SPECTRUM*.fits")))
    spectra, failures = [], []

    # SKIP KNOWN BAD FILES AND KEEP ONLY READABLE SPECTRA.
    for f in files:
        if "NOTFLAT" in f.name or "ERROR" in f.name:
            log_detail(f"SOXS {f.name}: skipped, NOTFLAT or ERROR in the file name")
            continue

        spec, failure = try_read(read_soxs_spectrum, f, "SOXS")

        if failure is not None:
            failures.append(failure)
        elif spec is not None:
            spectra.append(spec)

    log_file_counts("SOXS", len(files), len(spectra), len(failures))
    return spectra, failures


# =========================
# MINIMUM MEASUREMENT
# =========================
def fit_local_parabola_minimum(x, y) -> tuple:
    # FIT A LOCAL PARABOLA AND RETURN ITS VERTEX AS THE REFINED MINIMUM.
    good = np.isfinite(x) & np.isfinite(y)
    x = np.asarray(x, dtype=float)[good]
    y = np.asarray(y, dtype=float)[good]

    if x.size < 3:
        return np.nan, np.nan, None, None

    # TREAT A RANK-DEFICIENT FIT (RankWarning) AS A FAILED FIT.
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error", np.exceptions.RankWarning)
            a, b, c0 = np.polyfit(x, y, 2)
    except (np.linalg.LinAlgError, ValueError, np.exceptions.RankWarning):
        return np.nan, np.nan, None, None

    if not np.isfinite(a) or a <= 0:
        return np.nan, np.nan, None, None

    x0 = -b / (2.0 * a)
    y0 = a * x0**2 + b * x0 + c0

    xfit = np.linspace(np.nanmin(x), np.nanmax(x), 50)
    yfit = a * xfit**2 + b * xfit + c0
    return x0, y0, xfit, yfit


def refine_minimum_position(w, f, i0: int) -> tuple[float, bool]:
    # REFINE THE DISCRETE MINIMUM WITH A 3-POINT PARABOLA; RETURN (POSITION, FELL_BACK_TO_SAMPLE).
    xloc = w[i0 - 1 : i0 + 2]
    yloc = f[i0 - 1 : i0 + 2]
    xfit, _, _, _ = fit_local_parabola_minimum(xloc, yloc)

    if np.isfinite(xfit) and xloc.min() <= xfit <= xloc.max():
        return float(xfit), False
    return float(w[i0]), True


def classify_minimum(
    i0: int,
    n_points: int,
    continuum: float,
    core_ratio: float,
    offset_nm: float,
    min_depth: float | None,
    max_core_ratio: float | None,
    max_offset_nm: float,
) -> str:
    # RETURN THE FIRST FAILED CHECK, OR "ok" WHEN THE MINIMUM IS A TRUSTWORTHY LINE.
    # THE ORDER MATTERS: A LATER CHECK ONLY RUNS WHEN THE EARLIER ONES PASS, AND THE DEPTH AND SATURATION
    # CHECKS NEED A CONTINUUM, SO NO_CONTINUUM MUST COME BEFORE THEM. EDGE_MINIMUM NEEDS NO CONTINUUM.
    if i0 == 0 or i0 == n_points - 1:
        return "edge_minimum"

    if not np.isfinite(continuum):
        return "no_continuum"

    if min_depth is not None and 1.0 - core_ratio < min_depth:
        return "too_shallow"

    if max_core_ratio is not None and core_ratio < max_core_ratio:
        return "saturated"

    if not np.isfinite(offset_nm) or abs(offset_nm) >= max_offset_nm:
        return "offset_too_large"

    return "ok"


def core_ratio(core_flux: float, continuum: float) -> float:
    # LOWEST FLUX DIVIDED BY THE CONTINUUM (NAN WITHOUT A CONTINUUM).
    return core_flux / continuum if np.isfinite(continuum) else np.nan


def minimum_result(
    reason: str,
    wmin_nm: float = np.nan,
    offset_nm: float = np.nan,
    core_flux: float = np.nan,
    continuum: float = np.nan,
    parabola_fallback: bool = False,
    continuum_mode: str = "none",
) -> dict:
    # ASSEMBLE ONE PER-LINE MEASUREMENT RECORD; DEPTH AND CORE RATIO FOLLOW FROM THE CORE FLUX AND CONTINUUM.
    coreRatio = core_ratio(core_flux, continuum)

    return {
        "ok": reason == "ok",
        "wmin_nm": wmin_nm,
        "offset_nm": offset_nm,
        "depth": 1.0 - coreRatio,
        "core_flux": core_flux,
        "continuum": continuum,
        "core_ratio": coreRatio,
        "continuum_mode": continuum_mode,
        "parabola_fallback": parabola_fallback,
        "reason": reason,
    }


def extract_window(wave_nm, flux, line_nm: float, half_window_nm: float) -> tuple:
    # RETURN THE FINITE SAMPLES WITHIN +/- HALF_WINDOW_NM OF THE LINE.
    inWindow = (
        np.isfinite(wave_nm)
        & np.isfinite(flux)
        & (wave_nm >= line_nm - half_window_nm)
        & (wave_nm <= line_nm + half_window_nm)
    )
    return wave_nm[inWindow], flux[inWindow]


def local_pixel_step(wave_nm, line_nm: float) -> float:
    # MEDIAN WAVELENGTH SPACING OF THE FINITE SAMPLES NEAREST THE LINE; NAN WITHOUT A POSITIVE SPACING.
    wave = np.asarray(wave_nm, dtype=float)
    finiteWave = np.sort(wave[np.isfinite(wave)])
    if finiteWave.size < 2:
        return np.nan

    centre = int(np.searchsorted(finiteWave, line_nm))
    nearby = finiteWave[max(centre - PIXEL_STEP_SAMPLES_PER_SIDE, 0) : centre + PIXEL_STEP_SAMPLES_PER_SIDE]

    # DUPLICATE WAVELENGTHS GIVE ZERO SPACINGS, WHICH ARE NOT A PIXEL STEP.
    spacings = np.diff(nearby)
    spacings = spacings[spacings > 0]
    return float(np.median(spacings)) if spacings.size else np.nan


def has_both_sides(x: np.ndarray, min_points: int, min_per_side: int = 1) -> bool:
    # TRUE WHEN THERE ARE ENOUGH POINTS WITH ENOUGH ON EACH SIDE OF THE CENTRE.
    return x.size >= min_points and int((x < 0).sum()) >= min_per_side and int((x > 0).sum()) >= min_per_side


def mask_near_lines(wave_nm: np.ndarray, lines_nm: np.ndarray | None, half_width_nm: float) -> np.ndarray:
    # TRUE FOR PIXELS FARTHER THAN HALF_WIDTH_NM FROM EVERY LINE IN LINES_NM.
    keep = np.ones(wave_nm.size, dtype=bool)

    if lines_nm is None or wave_nm.size == 0:
        return keep

    lines_nm = np.asarray(lines_nm, dtype=float)
    nearby = lines_nm[(lines_nm >= wave_nm.min() - half_width_nm) & (lines_nm <= wave_nm.max() + half_width_nm)]

    if nearby.size:
        keep = np.abs(wave_nm[:, None] - nearby[None, :]).min(axis=1) > half_width_nm

    return keep


def select_sideband_points(
    wave_nm,
    flux,
    center_nm: float,
    core_half_width_nm: float,
    sideband_width_nm: float = SIDEBAND_WIDTH_NM,
    masked_lines_nm: np.ndarray | None = None,
    mask_half_width_nm: float | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    # SIDEBAND PIXELS (OFFSET FROM CENTER_NM, FLUX): FROM THE CORE EDGE OUTWARD BY SIDEBAND_WIDTH_NM ON EACH SIDE.
    wave_nm = np.asarray(wave_nm, dtype=float)
    y = np.asarray(flux, dtype=float)
    x = wave_nm - center_nm
    maskHalf = core_half_width_nm if mask_half_width_nm is None else mask_half_width_nm

    # DROP NON-FINITE PIXELS, THE CORE, THE OUTER EDGE, AND PIXELS CLOSE TO OTHER HITRAN LINES.
    usable = np.isfinite(x) & np.isfinite(y) & (np.abs(x) > core_half_width_nm)
    usable &= np.abs(x) <= core_half_width_nm + sideband_width_nm
    usable &= mask_near_lines(wave_nm, masked_lines_nm, maskHalf)

    return x[usable], y[usable]


def fit_line_with_rejection(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    # STRAIGHT-LINE FIT WITH ONE REJECTION PASS; RETURN (SLOPE, INTERCEPT AT X = 0).
    slope, intercept = np.polyfit(x, y, 1)

    # DROP POINTS FAR BELOW THE FIT (BLENDED ABSORPTION) AND REFIT IF ENOUGH REMAIN ON BOTH SIDES.
    resid = y - (intercept + slope * x)
    madSigma = MAD_TO_SIGMA * np.median(np.abs(resid - np.median(resid)))
    sigma = max(madSigma, CONTINUUM_MIN_SIGMA_FRACTION * abs(intercept))
    keep = resid >= -(CONTINUUM_REJECT_SIGMA * sigma + CONTINUUM_TOLERANCE * np.median(np.abs(y)))
    if not keep.all() and has_both_sides(x[keep], MIN_SIDEBAND_POINTS, MIN_POINTS_PER_SIDE_AFTER_REJECTION):
        slope, intercept = np.polyfit(x[keep], y[keep], 1)

    return float(slope), float(intercept)


def one_sided_continuum(y: np.ndarray) -> float:
    # FLAT CONTINUUM FROM ONE SIDEBAND: THE MEDIAN AFTER ONE PASS THAT DROPS POINTS FAR BELOW IT.
    median = float(np.median(y))
    sigma = max(MAD_TO_SIGMA * np.median(np.abs(y - median)), CONTINUUM_MIN_SIGMA_FRACTION * abs(median))
    keep = y >= median - (CONTINUUM_REJECT_SIGMA * sigma + CONTINUUM_TOLERANCE * abs(median))

    if not keep.all() and keep.sum() >= MIN_ONE_SIDED_POINTS:
        return float(np.median(y[keep]))

    return median


def sideband_continuum(x: np.ndarray, y: np.ndarray) -> tuple[float, str]:
    # CONTINUUM AT X = 0 AND ITS MODE: ONE-SIDED WHEN ONE SIDE HAS 0-1 POINTS AND THE OTHER ENOUGH, ELSE TWO-SIDED.
    left, right = y[x < 0], y[x > 0]
    short, long = sorted((left, right), key=len)

    if short.size <= 1 and long.size >= MIN_ONE_SIDED_POINTS:
        return one_sided_continuum(long), "one_sided"

    if has_both_sides(x, MIN_SIDEBAND_POINTS):
        return fit_line_with_rejection(x, y)[1], "two_sided"

    return np.nan, "none"


def sideband_points_at_minimum(
    wave_nm,
    flux,
    wmin_nm: float,
    core_half_width_nm: float,
    sideband_width_nm: float = SIDEBAND_WIDTH_NM,
    masked_lines_nm: np.ndarray | None = None,
    mask_half_width_nm: float | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    # SIDEBAND PIXELS (OFFSET FROM THE MINIMUM, FLUX) THAT THE CONTINUUM FIT USES.
    reach = core_half_width_nm + sideband_width_nm
    w, f = extract_window(wave_nm, flux, wmin_nm, reach)
    return select_sideband_points(
        w, f, wmin_nm, core_half_width_nm, sideband_width_nm, masked_lines_nm, mask_half_width_nm
    )


def continuum_at_minimum(
    wave_nm,
    flux,
    wmin_nm: float,
    core_half_width_nm: float,
    sideband_width_nm: float = SIDEBAND_WIDTH_NM,
    masked_lines_nm: np.ndarray | None = None,
    mask_half_width_nm: float | None = None,
) -> tuple[float, str]:
    # SIDEBAND CONTINUUM AND ITS MODE AT THE MINIMUM: THE CORE AND THE SIDEBANDS ARE BOTH CENTRED ON THE MINIMUM.
    x, y = sideband_points_at_minimum(
        wave_nm, flux, wmin_nm, core_half_width_nm, sideband_width_nm, masked_lines_nm, mask_half_width_nm
    )
    continuum, mode = sideband_continuum(x, y)

    # A NAN CONTINUUM FAILS THE > 0 TEST, SO IT ALSO MAPS TO NONE.
    return (continuum, mode) if continuum > 0 else (np.nan, "none")


def find_local_minimum_near_line(
    wave_nm,
    flux,
    line_nm: float,
    half_window_nm: float = SEARCH_HALF_WINDOW_NM,
    min_points: int = MIN_POINTS_IN_WINDOW,
    parabola_refine: bool = PARABOLA_REFINE,
    min_depth: float | None = MIN_DEPTH,
    max_core_ratio: float | None = MAX_CORE_RATIO,
    max_offset_nm: float = MAX_OFFSET_TO_ACCEPT_NM,
    line_sigma_nm: float = DEFAULT_LINE_SIGMA_NM,
    sideband_width_nm: float = SIDEBAND_WIDTH_NM,
    other_lines_nm: np.ndarray | None = None,
) -> dict:
    # AT COARSE SAMPLING THE REFINE WINDOW CANNOT BE NARROWER THAN +/- 3 PIXELS WITHOUT FAILING MIN_POINTS_IN_WINDOW,
    # SO IT IS FLOORED ON PURPOSE. THE WIDENING IS CAPPED AT MAX_OFFSET_NM AND NEVER SHRINKS THE CALLER'S WINDOW.
    pixelStep = local_pixel_step(wave_nm, line_nm)
    if np.isfinite(pixelStep):
        widenedHalfWindow = MIN_HALF_WINDOW_PIXELS * pixelStep
        half_window_nm = min(max(half_window_nm, widenedHalfWindow), max(half_window_nm, max_offset_nm))
    w, f = extract_window(wave_nm, flux, line_nm, half_window_nm)
    if w.size < min_points:
        return minimum_result("too_few_points")

    # START FROM THE LOWEST DISCRETE SAMPLE.
    i0 = int(np.nanargmin(f))
    coreFlux = float(f[i0])

    # REFINE ONLY INTERIOR MINIMA.
    wmin, isFallback = float(w[i0]), False
    if parabola_refine and 1 <= i0 <= w.size - 2:
        wmin, isFallback = refine_minimum_position(w, f, i0)

    # MEASURE THE CORE AGAINST THE LOCAL CONTINUUM; THE CORE IS A FIXED NUMBER OF LINE SIGMAS WIDE.
    coreHalfWidth = CORE_SIGMA_FACTOR * line_sigma_nm
    maskHalfWidth = NEIGHBOUR_MASK_SIGMA_FACTOR * line_sigma_nm
    continuum, mode = continuum_at_minimum(
        wave_nm, flux, wmin, coreHalfWidth, sideband_width_nm, other_lines_nm, maskHalfWidth
    )
    offset = wmin - line_nm
    coreRatio = core_ratio(coreFlux, continuum)
    reason = classify_minimum(i0, w.size, continuum, coreRatio, offset, min_depth, max_core_ratio, max_offset_nm)

    return minimum_result(reason, wmin, offset, coreFlux, continuum, isFallback, mode)


# =========================
# LINE WIDTH
# =========================
def gaussian_with_slope(u, c0, c1, amplitude, centre, sigma):
    # LINEAR CONTINUUM MINUS A GAUSSIAN ABSORPTION LINE.
    return c0 + c1 * u - amplitude * np.exp(-0.5 * ((u - centre) / sigma) ** 2)


def fit_gaussian_line(wave_nm, flux, wmin_nm: float, half_window_nm: float = WIDTH_FIT_HALF_WINDOW_NM) -> dict | None:
    # FIT A GAUSSIAN PLUS LINEAR CONTINUUM AROUND THE MINIMUM; RETURN SIGMA AND FRACTIONAL DEPTH, OR NONE.
    w, f = extract_window(wave_nm, flux, wmin_nm, half_window_nm)

    if w.size < MIN_WIDTH_FIT_POINTS:
        return None

    u = w - wmin_nm
    level = float(np.percentile(f, 90))
    lowSigma, highSigma = WIDTH_SIGMA_BOUNDS_NM
    p0 = [level, 0.0, max(level - float(f.min()), MIN_GAUSSIAN_AMPLITUDE), 0.0, DEFAULT_LINE_SIGMA_NM]
    bounds = ([-np.inf, -np.inf, 0.0, -0.1, lowSigma], [np.inf, np.inf, np.inf, 0.1, highSigma])

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", OptimizeWarning)
            popt, _ = curve_fit(gaussian_with_slope, u, f, p0=p0, bounds=bounds, maxfev=2000)
    except (RuntimeError, ValueError):
        return None

    c0, c1, amplitude, centre, sigma = popt
    continuum = c0 + c1 * centre

    # A SIGMA AT A BOUND OR A NON-POSITIVE CONTINUUM MEANS THE FIT DID NOT FIND A LINE.
    atBound = sigma <= lowSigma * SIGMA_BOUND_LOW_FACTOR or sigma >= highSigma * SIGMA_BOUND_HIGH_FACTOR
    if continuum <= 0 or atBound:
        return None

    return {"sigma_nm": float(sigma), "depth": float(amplitude / continuum)}


def estimate_line_sigma(
    wave_nm,
    flux,
    lines_nm,
    all_lines_nm: np.ndarray | None = None,
    min_lines: int = MIN_WIDTH_LINES,
    depth_range: tuple[float, float] = WIDTH_DEPTH_RANGE,
) -> dict:
    # MEDIAN GAUSSIAN SIGMA OF ISOLATED, MODERATELY DEEP, TWO-SIDED LINES ACCEPTED IN A COARSE PASS WITH THE DEFAULT
    # WIDTH. THE COARSE PASS HAS NO OFFSET ESTIMATE YET, SO ITS NEIGHBOUR MASK USES THE HITRAN POSITIONS UNSHIFTED.
    # ALSO RETURNS THE COARSE MEDIAN OFFSET, WHICH LATER PASSES USE TO ALIGN THE NEIGHBOUR MASK.
    allLines = np.asarray(lines_nm if all_lines_nm is None else all_lines_nm, dtype=float)
    coarse = measure_offsets_for_spectrum(wave_nm, flux, lines_nm, mask_lines_nm=allLines)
    accepted = coarse.loc[coarse["ok"]]
    medianOffset = clipped_median(accepted["offset_nm"])
    sigmas, nFailed = [], 0

    # A ONE-SIDED CONTINUUM IS FLAT, SO SLOPED LINES WOULD BIAS THE WIDTH: LEAVE THOSE LINES OUT.
    for row in accepted.loc[accepted["continuum_mode"] == "two_sided"].itertuples():
        others = allLines[np.abs(allLines - row.line_nm) > OTHER_LINE_TOLERANCE_NM]

        # SKIP LINES WITH ANOTHER HITRAN LINE INSIDE THE FIT WINDOW.
        if np.any(np.abs(others - row.line_nm) <= WIDTH_FIT_HALF_WINDOW_NM):
            continue

        fit = fit_gaussian_line(wave_nm, flux, row.wmin_nm)
        if fit is None:
            nFailed += 1
        elif depth_range[0] <= fit["depth"] <= depth_range[1]:
            sigmas.append(fit["sigma_nm"])

    sigmaMad = MAD_TO_SIGMA * float(np.median(np.abs(sigmas - np.median(sigmas)))) if sigmas else np.nan
    sigma = float(np.median(sigmas)) if len(sigmas) >= min_lines else DEFAULT_LINE_SIGMA_NM

    return {
        "sigma_nm": sigma,
        "n_fits": len(sigmas),
        "n_failed_fits": nFailed,
        "sigma_mad_nm": sigmaMad,
        "median_offset_nm": medianOffset if np.isfinite(medianOffset) else 0.0,
    }


# =========================
# STATS AND CLIPPING
# =========================
def robust_stats(values: np.ndarray | list) -> dict:
    # RETURN N, MEDIAN AND 1.4826 * MAD OF THE FINITE VALUES.
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]

    if values.size == 0:
        return {"n": 0, "median": np.nan, "sigma": np.nan}

    median = float(np.median(values))
    sigma = float(MAD_TO_SIGMA * np.median(np.abs(values - median)))

    return {"n": int(values.size), "median": median, "sigma": sigma}


def clipped_median(values: np.ndarray | list, sigma: float = CLIP_SIGMA) -> float:
    # RETURN THE SIGMA-CLIPPED MEDIAN OF THE FINITE VALUES (NAN WHEN EMPTY).
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]

    if values.size == 0:
        return np.nan

    _, median, _ = sigma_clipped_stats(values, sigma=sigma, maxiters=5, cenfunc="median", stdfunc="mad_std")

    return float(median)


def local_median_trend(lines_nm: np.ndarray, offsets: np.ndarray, window_nm: float) -> np.ndarray:
    # MEDIAN OFFSET OF THE OTHER LINES WITHIN +/- HALF THE WINDOW (WAVELENGTH, NOT INDEX).
    lines_nm = np.asarray(lines_nm, dtype=float)
    offsets = np.asarray(offsets, dtype=float)
    near = (np.abs(lines_nm[:, None] - lines_nm[None, :]) <= 0.5 * window_nm) & ~np.eye(lines_nm.size, dtype=bool)
    globalMedian = np.median(offsets)

    # TOO FEW LOCAL NEIGHBOURS FALL BACK TO THE GLOBAL MEDIAN.
    return np.array([np.median(offsets[row]) if row.sum() >= MIN_TREND_NEIGHBOURS else globalMedian for row in near])


def flag_outliers(
    df: pd.DataFrame, trend_window_nm: float = CLIP_TREND_WINDOW_NM, sigma: float = CLIP_SIGMA
) -> np.ndarray:
    # FLAG ACCEPTED LINES THAT DEVIATE FROM THE LOCAL TREND; REJECTED ROWS ARE NEVER FLAGGED.
    outliers = np.zeros(len(df), dtype=bool)
    okIdx = np.flatnonzero(df["ok"].to_numpy(dtype=bool))

    if okIdx.size == 0:
        return outliers

    lines = df["line_nm"].to_numpy(dtype=float)[okIdx]
    offsets = df["offset_nm"].to_numpy(dtype=float)[okIdx]

    # FALL BACK TO A GLOBAL MEDIAN WHEN TOO FEW LINES DEFINE A TREND.
    if okIdx.size >= MIN_LINES_FOR_TREND:
        trend = local_median_trend(lines, offsets, trend_window_nm)
    else:
        trend = np.full(offsets.size, np.median(offsets))

    clipped = sigma_clip(offsets - trend, sigma=sigma, maxiters=5, cenfunc="median", stdfunc="mad_std")
    outliers[okIdx] = np.ma.getmaskarray(clipped)

    return outliers


def add_clip_flags(df: pd.DataFrame) -> pd.DataFrame:
    # RETURN A COPY OF THE RESULTS WITH A BOOLEAN "clipped" COLUMN.
    return df.assign(clipped=flag_outliers(df))


def good_mask(df: pd.DataFrame) -> pd.Series:
    # ACCEPTED AND NOT CLIPPED.
    return df["ok"].astype(bool) & ~df["clipped"].astype(bool)


def good_offsets(df: pd.DataFrame) -> np.ndarray:
    # OFFSETS OF ACCEPTED, UNCLIPPED LINES.
    return df.loc[good_mask(df), "offset_nm"].to_numpy(dtype=float)


def reject_counts(df: pd.DataFrame) -> dict:
    # COUNT LINES BY OUTCOME REASON, INCLUDING ZEROS FOR REASONS THAT NEVER OCCURRED.
    counts = df["reason"].value_counts()
    return {reason: int(counts.get(reason, 0)) for reason in REASONS}


# =========================
# GLOBAL SHIFT
# =========================
def derive_global_shift(
    wave_nm,
    flux,
    lines_nm,
    search_half_window_nm: float = SEARCH_HALF_WINDOW_NM,
    refine_half_window_nm: float = REFINE_HALF_WINDOW_NM,
    line_sigma_nm: float = DEFAULT_LINE_SIGMA_NM,
    mask_lines_nm: np.ndarray | None = None,
    mask_offset_nm: float = 0.0,
) -> dict:
    # COARSE PASS: SHIFT = -(SIGMA-CLIPPED MEDIAN OF ACCEPTED PER-LINE OFFSETS); MASK_OFFSET_NM ALIGNS THE MASK.
    coarse = measure_offsets_for_spectrum(
        wave_nm, flux, lines_nm, search_half_window_nm, line_sigma_nm, mask_lines_nm, mask_offset_nm
    )
    coarseShift = -clipped_median(coarse.loc[coarse["ok"], "offset_nm"])

    if not np.isfinite(coarseShift):
        raise ValueError("No accepted line offsets to derive a global shift")

    # REFINE PASS: REMEASURE ON THE SHIFTED AXIS (DATA LINES NOW AT HITRAN POSITIONS) WITH A NARROWER WINDOW.
    refined = add_clip_flags(
        measure_offsets_for_spectrum(
            wave_nm + coarseShift, flux, lines_nm, refine_half_window_nm, line_sigma_nm, mask_lines_nm
        )
    )
    good = good_offsets(refined)

    if good.size == 0:
        raise ValueError("No accepted line offsets after the coarse shift")

    return {
        "shift_nm": float(coarseShift - clipped_median(good)),
        "n_lines": int(good.size),
        "robust_sigma_nm": robust_stats(good)["sigma"],
    }


# =========================
# MEASURE ALL HITRAN OFFSETS
# =========================
def neighbour_lines(line_nm: float, mask_lines_nm: np.ndarray | None, mask_offset_nm: float) -> np.ndarray | None:
    # THE OTHER HITRAN LINES, MOVED TO WHERE THE DATA SHOWS THEM; NONE WITHOUT A MASK LIST.
    if mask_lines_nm is None:
        return None
    return mask_lines_nm[np.abs(mask_lines_nm - line_nm) > OTHER_LINE_TOLERANCE_NM] + mask_offset_nm


def measure_offsets_for_spectrum(
    wave_nm,
    flux,
    lines_nm,
    half_window_nm: float = SEARCH_HALF_WINDOW_NM,
    line_sigma_nm: float = DEFAULT_LINE_SIGMA_NM,
    mask_lines_nm: np.ndarray | None = None,
    mask_offset_nm: float = 0.0,
) -> pd.DataFrame:
    # MEASURE OFFSETS FOR ALL HITRAN LINES INSIDE THE SPECTRAL COVERAGE; MASK_LINES_NM IS THE FULL LINE LIST.
    # MASK_OFFSET_NM IS THE KNOWN OFFSET OF THE DATA FROM HITRAN: THE MASKED POSITIONS ARE HITRAN + MASK_OFFSET_NM.
    wave_nm = np.asarray(wave_nm, dtype=float)
    flux = np.asarray(flux, dtype=float)
    lines_nm = np.asarray(lines_nm, dtype=float)
    mask_lines_nm = None if mask_lines_nm is None else np.asarray(mask_lines_nm, dtype=float)

    if wave_nm.size == 0:
        lines_here = np.array([])
    else:
        lines_here = lines_nm[(lines_nm >= np.nanmin(wave_nm)) & (lines_nm <= np.nanmax(wave_nm))]

    # MEASURE EACH LINE INDEPENDENTLY.
    rows = []
    for line_nm in lines_here:
        others = neighbour_lines(line_nm, mask_lines_nm, mask_offset_nm)
        result = find_local_minimum_near_line(
            wave_nm, flux, line_nm, half_window_nm=half_window_nm, line_sigma_nm=line_sigma_nm, other_lines_nm=others
        )
        rows.append({"line_nm": line_nm, **result})

    return pd.DataFrame(rows, columns=["line_nm"] + RESULT_COLUMNS).astype({"line_nm": float, "ok": bool})


# =========================
# REFERENCE VALIDATION
# =========================
def validate_reference_lines(
    results: list,
    lines_nm: np.ndarray,
    min_fraction: float = MIN_XSH_FRACTION,
    max_offset_nm: float = XSH_MAX_OFFSET_NM,
    min_spectra: int = MIN_XSH_SPECTRA,
) -> pd.DataFrame:
    # KEEP LINES THAT X-SHOOTER MEASURES CLEANLY (ACCEPTED, UNCLIPPED) NEAR ZERO IN ENOUGH SPECTRA.
    lines = np.asarray(lines_nm, dtype=float)
    table = pd.DataFrame({"line_nm": lines})

    # TOO FEW REFERENCE SPECTRA: VALIDATION IS UNAVAILABLE, NO LINE IS MARKED VALID.
    if len(results) < min_spectra:
        return table.assign(
            n_measured=0,
            n_accepted=0,
            fraction=np.nan,
            median_offset_nm=np.nan,
            is_valid=False,
            validation_available=False,
        )

    offsets = np.full((len(results), lines.size), np.nan)
    measured = np.zeros((len(results), lines.size), dtype=bool)
    for i, df in enumerate(results):
        byLine = df.set_index("line_nm")
        offsets[i] = byLine["offset_nm"].where(good_mask(byLine)).reindex(lines).to_numpy(dtype=float)
        measured[i] = pd.Index(lines).isin(byLine.index)

    accepted = np.isfinite(offsets) & (np.abs(offsets) < max_offset_nm)
    nMeasured = measured.sum(axis=0)
    nAccepted = accepted.sum(axis=0)
    fraction = np.divide(nAccepted, nMeasured, out=np.zeros(lines.size), where=nMeasured > 0)
    medians = pd.DataFrame(np.where(accepted, offsets, np.nan)).median(axis=0, skipna=True).to_numpy()

    return table.assign(
        n_measured=nMeasured,
        n_accepted=nAccepted,
        fraction=fraction,
        median_offset_nm=medians,
        is_valid=(nAccepted > 0) & (fraction >= min_fraction),
        validation_available=True,
    )


def select_measurement_lines(validation: pd.DataFrame) -> np.ndarray:
    # USE THE VALIDATED LINES, OR EVERY LINE WHEN VALIDATION IS UNAVAILABLE.
    if validation["validation_available"].all():
        return validation.loc[validation["is_valid"], "line_nm"].to_numpy(dtype=float)
    return validation["line_nm"].to_numpy(dtype=float)


def differential_offsets(df: pd.DataFrame, reference: pd.DataFrame) -> pd.Series:
    # OFFSET MINUS THE MEDIAN X-SHOOTER OFFSET OF THE SAME LINE (NAN WHEN NO REFERENCE).
    referenceByLine = reference.set_index("line_nm")["median_offset_nm"]
    return df["offset_nm"] - df["line_nm"].map(referenceByLine)


def measure_spectra(spectra: list, lines_nm: np.ndarray) -> tuple[list, list]:
    # ESTIMATE THE LINE WIDTH, THEN MEASURE AND CLIP-FLAG EVERY SPECTRUM ON ITS UNSHIFTED WAVELENGTH AXIS.
    results, sigmas = [], []

    for s in spectra:
        info = estimate_line_sigma(s["wave"], s["flux"], lines_nm)
        measured = measure_offsets_for_spectrum(
            s["wave"],
            s["flux"],
            lines_nm,
            line_sigma_nm=info["sigma_nm"],
            mask_lines_nm=lines_nm,
            mask_offset_nm=info["median_offset_nm"],
        )
        results.append(add_clip_flags(measured))
        sigmas.append(info)

    return results, sigmas


def spectrum_name(spec: dict, instrument: str) -> str:
    # X-SHOOTER FILE NAMES REPEAT ACROSS FOLDERS, SO THEY CARRY THE FOLDER NAME; SOXS NAMES ARE UNIQUE.
    return xshooter_name(spec) if instrument == "XSHOOTER" else spec["file"].name


def build_analysis_results(
    spectra: list,
    lines_nm: np.ndarray,
    validation: pd.DataFrame,
    all_lines_nm: np.ndarray | None = None,
    instrument: str = "SOXS",
    min_good_lines: int | None = None,
) -> tuple[list, list]:
    # COLLECT ORIGINAL AND SHIFTED OFFSETS PER SPECTRUM OF ONE INSTRUMENT; RETURN (RESULTS, FAILED SPECTRA).
    # ALL_LINES_NM IS THE FULL HITRAN LIST, USED TO MASK NEIGHBOURING LINES OUT OF THE SIDEBANDS.
    # A SPECTRUM WITH FEWER THAN MIN_GOOD_LINES GOOD LINES IN THE GLOBAL SHIFT IS RECORDED AS FAILED.
    results, failures = [], []
    allLines = np.asarray(lines_nm if all_lines_nm is None else all_lines_nm, dtype=float)

    for s in spectra:
        sigmaInfo = estimate_line_sigma(s["wave"], s["flux"], lines_nm, allLines)
        sigma = sigmaInfo["sigma_nm"]

        try:
            shiftInfo = derive_global_shift(
                s["wave"],
                s["flux"],
                lines_nm,
                line_sigma_nm=sigma,
                mask_lines_nm=allLines,
                mask_offset_nm=sigmaInfo["median_offset_nm"],
            )
            if min_good_lines is not None and shiftInfo["n_lines"] < min_good_lines:
                raise ValueError(f"too few good lines ({shiftInfo['n_lines']} < {min_good_lines})")
        except ValueError as e:
            log_detail(f"{instrument} {spectrum_name(s, instrument)}: global shift failed, {e}")
            failures.append({"instrument": instrument, "file": s["file"], "error": str(e)})
            continue

        # MEASURE THE SHIFTED SPECTRUM WITH THE SAME WINDOW AS THE SHIFT ESTIMATOR (REFINE PASS).
        # THE UNSHIFTED DATA LINES SIT AT HITRAN MINUS THE SHIFT, SO THE NEIGHBOUR MASK MOVES BY -SHIFT.
        original = add_clip_flags(
            measure_offsets_for_spectrum(
                s["wave"],
                s["flux"],
                lines_nm,
                line_sigma_nm=sigma,
                mask_lines_nm=allLines,
                mask_offset_nm=-shiftInfo["shift_nm"],
            )
        )
        shifted = add_clip_flags(
            measure_offsets_for_spectrum(
                s["wave"] + shiftInfo["shift_nm"], s["flux"], lines_nm, REFINE_HALF_WINDOW_NM, sigma, allLines
            )
        )

        results.append(
            {
                "instrument": instrument,
                "name": spectrum_name(s, instrument),
                "date": s.get("date", "UNKNOWN"),
                "file": s["file"],
                "wave": s["wave"],
                "flux": s["flux"],
                "shift_nm": shiftInfo["shift_nm"],
                "shift_info": shiftInfo,
                "sigma_info": sigmaInfo,
                "all_lines_nm": allLines,
                "results_original": original,
                "results_shifted": shifted,
                "differential_original": differential_offsets(original, validation),
                "differential_shifted": differential_offsets(shifted, validation),
            }
        )

    return results, failures


def rebase_differentials_on_shifted_median(results: list, lines_nm: np.ndarray) -> list:
    # RECOMPUTE THE DIFFERENTIALS AGAINST THE PER-LINE MEDIAN OF THE SHIFTED SPECTRA OF THE SAME SET.
    # FOR X-SHOOTER, THE VALIDATION MEDIAN COMES FROM THE UNSHIFTED SPECTRA, SO THE COMMON SHIFT WOULD
    # STAY IN EVERY SHIFTED DIFFERENTIAL; AGAINST THE SHIFTED MEDIAN THEY SHOW THE SCATTER BETWEEN SPECTRA.
    reference = validate_reference_lines([res["results_shifted"] for res in results], lines_nm, min_spectra=1)
    return [
        {
            **res,
            "differential_original": differential_offsets(res["results_original"], reference),
            "differential_shifted": differential_offsets(res["results_shifted"], reference),
        }
        for res in results
    ]


# =========================
# READ XSHOOTER
# =========================
def read_xshooter_spectrum(filepath: Path):
    # READ ONE XSHOOTER SPECTRUM AND STANDARDIZE ITS FIELDS.
    with fits.open(filepath) as hdul:
        obs_name = "UNKNOWN"
        date_obs = "UNKNOWN"

        # SEARCH ALL HDUS FOR THE BEST METADATA.
        for hdu in hdul:
            header = hdu.header

            candidate_obs_name = get_header_value(
                header,
                [
                    "HIERARCH ESO OBS NAME",
                    "OBS.NAME",
                    "OBSNAME",
                    "OBJECT",
                    "HIERARCH ESO OBS TARG NAME",
                ],
            )

            if candidate_obs_name != "UNKNOWN":
                obs_name = candidate_obs_name

            candidate_date = get_date_obs(header)
            if candidate_date != "UNKNOWN":
                date_obs = candidate_date

            if obs_name != "UNKNOWN" and date_obs != "UNKNOWN":
                break

        if XSHOOTER_MATCH_STRING.upper() not in obs_name.upper():
            log_detail(f"X-shooter {filepath.parent.name}/{filepath.name}: skipped, other target ({obs_name})")
            return None

        # IDENTIFY THE TABLE HDU AND ITS KEY COLUMNS.
        table_idx = find_flux_table_hdu(hdul)
        data = hdul[table_idx].data
        colnames = data.columns.names

        wave_col = find_column(colnames, ["WAVE", "WAVELENGTH", "LAMBDA", "WL"])
        flux_col = find_column(colnames, ["FLUX", "FLUX_REDUCED", "SCI_FLUX", "F"])

        if wave_col is None:
            raise KeyError(f"No wavelength column in {filepath}. Columns: {colnames}")

        if flux_col is None:
            raise KeyError(f"No flux column in {filepath}. Columns: {colnames}")

        wave = np.asarray(data[wave_col], dtype=float)
        flux = np.asarray(data[flux_col], dtype=float)

    # CONVERT MICRONS TO NM WHEN NEEDED.
    if np.nanmedian(wave) < 10:
        wave_nm = wave * 1000.0
    else:
        wave_nm = wave

    wave_nm, flux = clean_spectrum(wave_nm, flux)
    flux = normalize_flux(wave_nm, flux, filepath)

    return {
        "instrument": "XSHOOTER",
        "wave": wave_nm,
        "flux": flux,
        "date": date_obs,
        "file": filepath,
    }


def is_in_corron_path(path: Path):
    # EXCLUDE FILES UNDER _CORRON DIRECTORIES.
    return any(part.endswith("_CorrOn") for part in path.parts)


def find_column(colnames, candidates):
    # FIND A COLUMN BY EXACT OR PARTIAL NAME MATCH.
    upper_map = {c.upper(): c for c in colnames}

    for candidate in candidates:
        if candidate.upper() in upper_map:
            return upper_map[candidate.upper()]

    for c in colnames:
        cu = c.upper()
        for candidate in candidates:
            if candidate.upper() in cu:
                return c

    return None


def find_flux_table_hdu(hdul):
    # RETURN THE FIRST BINTABLE HDU INDEX.
    for idx, hdu in enumerate(hdul):
        if isinstance(hdu, fits.BinTableHDU):
            return idx
    raise ValueError("No BinTableHDU found")


def find_xshooter_spectra() -> tuple[list, list]:
    # SCAN THE XSHOOTER TREE AND LOAD MATCHING FILES; RETURN (SPECTRA, FAILED FILES).
    files = sorted(XSHOOTER_ROOT.glob(f"**/{XSHOOTER_FILENAME}"))
    spectra, failures = [], []

    # ENFORCE THE FILE LIMIT AND SKIP EXCLUDED PATHS.
    for f in files:
        if len(spectra) >= MAX_XSHOOTER_FILES:
            log_detail(f"X-shooter: reached MAX_XSHOOTER_FILES ({MAX_XSHOOTER_FILES}), remaining files skipped")
            break

        if is_in_corron_path(f):
            log_detail(f"X-shooter {f.parent.name}/{f.name}: skipped, _CorrOn folder")
            continue

        spec, failure = try_read(read_xshooter_spectrum, f, "XSHOOTER")

        if failure is not None:
            failures.append(failure)
        elif spec is not None:
            spectra.append(spec)

    log_file_counts("X-shooter", len(files), len(spectra), len(failures))
    return spectra, failures


# =========================
# PLOTS
# =========================
def format_axes_no_scientific(ax):
    # DISABLE SCIENTIFIC AXIS LABEL FORMATTING.
    formatter = ScalarFormatter(useOffset=False)
    formatter.set_scientific(False)
    ax.xaxis.set_major_formatter(formatter)
    ax.yaxis.set_major_formatter(formatter)



def apply_plot_style():
    # APPLY GLOBAL MATPLOTLIB STYLE FOR CONSISTENT FIGURES.
    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.labelsize": 9,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "legend.fontsize": 8,
        }
    )


def make_axes_grid(n_rows: int = N_ROWS, n_cols: int = N_COLS):
    # CREATE A FIXED-SIZE GRID OF SUBPLOTS.
    fig, axes = plt.subplots(
        n_rows,
        n_cols,
        figsize=(4.5 * n_cols, 3.0 * n_rows),
        squeeze=False,
    )
    return fig, axes.ravel()


def panel_title(res):
    # FORMAT PANEL TITLE WITH INSTRUMENT, DATE, SHIFT, AND FILE NAME.
    label = INSTRUMENT_STYLE[res["instrument"]]["label"]
    return f"{label}: {res['date']} | shift={res['shift_nm']:+.4f} nm\n" f"{res['name']}"


def add_offset_stats_box(ax, label: str, offsets, y_pos: float = 0.98, color: str = "black") -> None:
    # ADD A SMALL ROBUST-STATS SUMMARY BOX (MEDIAN AND 1.4826*MAD) TO A PANEL.
    stats = robust_stats(offsets)

    if stats["n"] == 0:
        txt = f"{label}: N=0"
    else:
        txt = f"{label}: N={stats['n']}, med={stats['median']:+.4f}, σ={stats['sigma']:.4f} nm"

    ax.text(
        0.02,
        y_pos,
        txt,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=6.5,
        color=color,
        bbox={"boxstyle": "round", "facecolor": "white", "alpha": 0.75},
    )


def plot_offsets_series(
    ax, df: pd.DataFrame, marker: str, color: str, label: str | None, alpha: float = 0.8, linestyle: str = "-"
) -> None:
    # PLOT THE ACCEPTED, UNCLIPPED OFFSETS OF ONE MEASUREMENT SET.
    good = df.loc[good_mask(df)]
    if len(good.index):
        ax.plot(
            good["line_nm"],
            good["offset_nm"],
            marker=marker,
            linestyle=linestyle,
            lw=0.8,
            ms=3,
            color=color,
            alpha=alpha,
            label=label,
        )


def plot_offset_grid(all_results: list, instrument: str = "SOXS", prefix: str | None = None) -> list:
    # PLOT PER-SPECTRUM OFFSETS IN PAGINATED GRIDS; RETURN THE PATHS WRITTEN.
    prefix = OUTFILE_PREFIX if prefix is None else prefix
    label = INSTRUMENT_STYLE[instrument]["label"]
    colorOriginal, colorShifted = INSTRUMENT_STYLE[instrument]["colors"]
    apply_plot_style()
    OUTDIR.mkdir(parents=True, exist_ok=True)
    written = []

    # DRAW ONE PAGE OF PANELS AT A TIME.
    for page, page_results in chunks(all_results, PANELS_PER_FIG):
        fig, axes = make_axes_grid()

        # POPULATE EACH PANEL WITH ORIGINAL AND SHIFTED OFFSETS.
        for i, (ax, res) in enumerate(zip(axes, page_results)):
            row = i // N_COLS
            col = i % N_COLS

            is_left = col == 0
            is_bottom = row == N_ROWS - 1

            r_orig = res["results_original"]
            r_shift = res["results_shifted"]

            plot_offsets_series(ax, r_orig, "x", colorOriginal, f"{label} original - HITRAN", alpha=0.75)
            plot_offsets_series(ax, r_shift, "o", colorShifted, f"{label} shifted - HITRAN", alpha=0.85)

            add_offset_stats_box(ax, "original", good_offsets(r_orig), y_pos=0.98, color=colorOriginal)
            add_offset_stats_box(ax, "shifted", good_offsets(r_shift), y_pos=0.88, color=colorShifted)

            ax.axhline(0.0, color="black", ls="--", lw=0.7)

            if XLIM_NM is not None:
                ax.set_xlim(*XLIM_NM)

            if YLIM_OFFSET_NM is not None:
                ax.set_ylim(*YLIM_OFFSET_NM)

            ax.set_title(panel_title(res).replace(".fits", ""), fontsize=6)

            if is_left:
                ax.set_ylabel("Offset to HITRAN [nm]")
            else:
                ax.set_ylabel("")
                ax.set_yticklabels([])

            if is_bottom:
                ax.set_xlabel("HITRAN wavelength [nm]")
            else:
                ax.set_xlabel("")
                ax.set_xticklabels([])

            ax.grid(alpha=0.2)

        # HIDE ANY UNUSED PANELS ON THE LAST PAGE.
        for ax in axes[len(page_results) :]:
            ax.axis("off")

        axes[0].legend(fontsize=7, loc="best")

        fig.suptitle(
            f"{label} telluric-line wavelength offsets w.r.t. HITRAN",
            fontsize=13,
        )

        fig.tight_layout()

        if SAVE_FIG:
            out = OUTDIR / f"{prefix}_page{page:02d}.png"
            fig.savefig(out, dpi=200)
            log_detail(f"saved {out}")
            written.append(out)

        if SHOW_FIG:
            plt.show()
        else:
            plt.close(fig)

    return written


def plot_summary_offset_vs_wavelength(all_results: list, instrument: str = "SOXS", prefix: str | None = None) -> list:
    # PLOT ALL OFFSETS (TOP) AND MINUS-XSHOOTER-MEDIAN DIFFERENTIALS (BOTTOM) IN ONE SUMMARY FIGURE; RETURN THE PATHS WRITTEN.
    # FOR X-SHOOTER THE RESULTS CARRY DIFFERENTIALS AGAINST THE SHIFTED X-SHOOTER MEDIAN
    # (SEE REBASE_DIFFERENTIALS_ON_SHIFTED_MEDIAN), SO THE LOWER PANEL SHOWS THE SCATTER BETWEEN SPECTRA.
    prefix = OUTFILE_PREFIX if prefix is None else prefix
    label = INSTRUMENT_STYLE[instrument]["label"]
    colorOriginal, colorShifted = INSTRUMENT_STYLE[instrument]["colors"]
    apply_plot_style()
    written = []

    fig, (ax, axDiff) = plt.subplots(2, 1, figsize=(13, 9), sharex=True)

    # OVERPLOT THE ORIGINAL AND SHIFTED MEASUREMENTS.
    for res in all_results:
        plot_offsets_series(ax, res["results_original"], "x", colorOriginal, None, alpha=0.35, linestyle="none")
        plot_offsets_series(ax, res["results_shifted"], "o", colorShifted, None, alpha=0.45, linestyle="none")

        shifted = res["results_shifted"]
        good = good_mask(shifted)
        axDiff.plot(
            shifted.loc[good, "line_nm"],
            res["differential_shifted"][good],
            marker="o",
            linestyle="none",
            ms=3,
            color=colorShifted,
            alpha=0.45,
        )

    ax.axhline(0.0, color="black", ls="--", lw=0.8)
    axDiff.axhline(0.0, color="black", ls="--", lw=0.8)

    # BUILD A CLEAN LEGEND WITH PROXY ARTISTS.
    handles = [
        Line2D([], [], color=colorOriginal, marker="x", ls="none", label=f"{label} original"),
        Line2D([], [], color=colorShifted, marker="o", ls="none", label=f"{label} shifted"),
    ]

    ax.legend(handles=handles, frameon=False)
    ax.set_ylabel("Measured minimum − HITRAN [nm]")
    ax.set_title(f"{label} telluric-line offsets")
    axDiff.set_xlabel("HITRAN air wavelength [nm]")
    axDiff.set_ylabel(f"Shifted {label} − X-shooter median [nm]")
    axDiff.set_title("Differential offsets (validated lines)")

    for a in (ax, axDiff):
        a.grid(alpha=0.25)
        if XLIM_NM is not None:
            a.set_xlim(*XLIM_NM)
        if YLIM_OFFSET_NM is not None:
            a.set_ylim(*YLIM_OFFSET_NM)

    fig.tight_layout()

    if SAVE_FIG:
        OUTDIR.mkdir(parents=True, exist_ok=True)
        out = OUTDIR / f"{prefix}_summary.png"
        fig.savefig(out, dpi=200)
        log_detail(f"saved {out}")
        written.append(out)

    if SHOW_FIG:
        plt.show()
    else:
        plt.close(fig)

    return written


def show_spectra_and_reference_line(soxs_spectra, xsh_spectra, tell_nm_air, plot=True):
    """PLOT AN EXAMPLE SOXS SPECTRUM AND MARK HITRAN REFERENCE LINES.

    Parameters
    - soxs_spectra: LIST OF SOXS SPECTRA DICTS
    - xsh_spectra: LIST OF XSHOOTER SPECTRA DICTS
    - tell_nm_air: HITRAN REFERENCE LINES
    - plot: IF TRUE SHOW FIGURE, ELSE CLOSE IT
    """

    apply_plot_style()
    # CREATE THE OVERVIEW AND ZOOM PANELS.
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 6), sharex=False)

    # DEFINE THE ZOOM WINDOW.
    x_zoom_min, x_zoom_max = OVERVIEW_ZOOM_WINDOW

    # DRAW ALL HITRAN REFERENCE LINES.
    for i, tn in enumerate(np.atleast_1d(tell_nm_air)):
        if i == 0:
            ax1.axvline(tn, color="tab:green", linestyle="-", lw=1.5, label="HITRAN line", alpha=0.3)
            ax2.axvline(tn, color="tab:green", linestyle="-", lw=1.5, alpha=0.3)
        else:
            ax1.axvline(tn, color="tab:green", linestyle="-", lw=1.5, alpha=0.3)
            ax2.axvline(tn, color="tab:green", linestyle="-", lw=1.5, alpha=0.3)

    # OVERPLOT THE XSHOOTER SPECTRA.
    for idx, spec in enumerate(xsh_spectra):
        wave = np.asarray(spec.get("wave", []), dtype=float)
        flux = np.asarray(spec.get("flux", []), dtype=float)

        label = "XSHOOTER spectrum" if idx == 0 else None
        ax1.plot(wave, flux, color="tab:orange", lw=0.8, label=label, alpha=0.5)
        ax2.plot(wave, flux, color="tab:orange", lw=0.8, alpha=0.5)

    stare = False
    nod = False
    # OVERPLOT THE SOXS SPECTRA BY OBSERVING MODE.
    for spec in soxs_spectra:
        wave = np.asarray(spec.get("wave", []), dtype=float)
        flux = np.asarray(spec.get("flux", []), dtype=float)
        mode = spec.get("mode")

        if mode == "stare":
            color = "tab:blue"
            if not stare:
                label = "SOXS stare"
                stare = True
            else:
                label = None
        else:
            color = "tab:red"
            if not nod:
                label = "SOXS nodding"
                nod = True
            else:
                label = None

        ax1.plot(wave, flux, color=color, lw=0.8, label=label)
        ax2.plot(wave, flux, color=color, lw=0.8)

    # HIGHLIGHT THE ZOOM WINDOW ON THE OVERVIEW PANEL.
    ax1.axvspan(x_zoom_min, x_zoom_max, color="lightgrey", alpha=0.5, zorder=0)

    # MATCH THE ZOOM PANEL BACKGROUND TO THE HIGHLIGHT.
    ax2.patch.set_facecolor("lightgrey")
    ax2.patch.set_alpha(0.5)

    # SET LABELS AND VIEW LIMITS.
    ax2.set_xlabel("Wavelength [nm]")
    ax1.set_ylabel("Flux / Median")
    ax2.set_ylabel("Flux / Median")

    # CHOOSE A DATE LABEL FROM THE AVAILABLE SPECTRA.
    date_str = ""
    if len(soxs_spectra) > 0:
        date_str = soxs_spectra[0].get("date", "")
    elif len(xsh_spectra) > 0:
        date_str = xsh_spectra[0].get("date", "")
    ax1.set_title(f"Example SOXS spectrum: {date_str}")
    ax1.set_xlim(TOPPANEL_WAVE_RANGE[0], TOPPANEL_WAVE_RANGE[1])
    ax1.set_ylim(0, 2.0)
    ax2.set_xlim(x_zoom_min, x_zoom_max)
    ax2.set_ylim(0.2, 1.5)

    format_axes_no_scientific(ax1)
    format_axes_no_scientific(ax2)

    ax1.legend(loc="best")
    fig.tight_layout()

    if plot:
        plt.show()
    else:
        plt.close(fig)


# =========================
# DIAGNOSTIC CUTOUTS
# =========================
def cutout_sideband_points(
    wave_nm,
    flux,
    row: dict,
    line_sigma_nm: float = DEFAULT_LINE_SIGMA_NM,
    mask_lines_nm: np.ndarray | None = None,
    mask_offset_nm: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    # THE SIDEBAND PIXELS (OFFSET FROM THE MINIMUM, FLUX) THE MEASUREMENT USED FOR THIS ROW; EMPTY WITHOUT A MINIMUM.
    if not np.isfinite(row["wmin_nm"]):
        return np.array([]), np.array([])

    return sideband_points_at_minimum(
        wave_nm,
        flux,
        row["wmin_nm"],
        CORE_SIGMA_FACTOR * line_sigma_nm,
        SIDEBAND_WIDTH_NM,
        neighbour_lines(row["line_nm"], mask_lines_nm, mask_offset_nm),
        NEIGHBOUR_MASK_SIGMA_FACTOR * line_sigma_nm,
    )


def cutout_status(row: dict) -> str:
    # "rejected", "clipped" OR "accepted"; A REJECTED LINE IS NEVER REPORTED AS CLIPPED.
    if not row["ok"]:
        return "rejected"
    return "clipped" if row["clipped"] else "accepted"


def plot_line_cutout(
    ax,
    wave_nm: np.ndarray,
    flux: np.ndarray,
    row: dict,
    half_window_nm: float = SEARCH_HALF_WINDOW_NM,
    line_sigma_nm: float = DEFAULT_LINE_SIGMA_NM,
    mask_lines_nm: np.ndarray | None = None,
    mask_offset_nm: float = 0.0,
) -> None:
    # DRAW THE FLUX AROUND ONE LINE WITH THE MINIMUM, THE CONTINUUM, THE SIDEBAND POINTS AND THE CORE.
    coreHalfWidth = CORE_SIGMA_FACTOR * line_sigma_nm
    offset = row["offset_nm"] if np.isfinite(row["offset_nm"]) else 0.0
    halfWidth = max(half_window_nm, abs(offset) + coreHalfWidth + SIDEBAND_WIDTH_NM)

    statusKey = cutout_status(row)
    statusColor = CUTOUT_STATUS_COLORS[statusKey]
    for spine in ax.spines.values():
        spine.set_edgecolor(statusColor)
        spine.set_linewidth(CUTOUT_BORDER_WIDTH)

    near = np.abs(wave_nm - row["line_nm"]) <= halfWidth
    ax.plot(wave_nm[near], flux[near], "o-", ms=3, lw=1, color=CUTOUT_FLUX_COLOR)
    ax.axvline(row["line_nm"], color=CUTOUT_HITRAN_COLOR, ls="--", lw=1)

    if np.isfinite(row["wmin_nm"]):
        draw_cutout_measurement(ax, wave_nm, flux, row, coreHalfWidth, line_sigma_nm, mask_lines_nm, mask_offset_nm)
        ax.plot(row["wmin_nm"], np.interp(row["wmin_nm"], wave_nm[near], flux[near]), "x", ms=8, mew=2, color=statusColor)

    ax.set_xlim(row["line_nm"] - halfWidth, row["line_nm"] + halfWidth)
    status = {"rejected": row["reason"], "clipped": "clipped", "accepted": "ok"}[statusKey]
    detail = f"offset={row['offset_nm']:+.3f} depth={row['depth']:.2f} ratio={row['core_ratio']:.2f}"
    ax.set_title(f"{row['line_nm']:.3f} nm: {status}\n{detail}", fontsize=7)
    format_axes_no_scientific(ax)


def draw_cutout_measurement(
    ax,
    wave_nm,
    flux,
    row: dict,
    core_half_width_nm: float,
    line_sigma_nm: float,
    mask_lines_nm: np.ndarray | None,
    mask_offset_nm: float,
) -> None:
    # SHADE THE CORE, MARK THE SIDEBAND PIXELS USED, AND DRAW THE CONTINUUM ACROSS THE SIDEBAND EXTENT.
    wmin = row["wmin_nm"]
    reach = core_half_width_nm + SIDEBAND_WIDTH_NM
    ax.axvspan(wmin - core_half_width_nm, wmin + core_half_width_nm, color=CUTOUT_CORE_COLOR, alpha=0.2, lw=0)

    x, y = cutout_sideband_points(wave_nm, flux, row, line_sigma_nm, mask_lines_nm, mask_offset_nm)
    ax.plot(wmin + x, y, "s", ms=4, mfc="none", mec=CUTOUT_SIDEBAND_COLOR, mew=1)

    if np.isfinite(row["continuum"]):
        ax.plot([wmin - reach, wmin + reach], [row["continuum"]] * 2, "-", lw=1.2, color=CUTOUT_CONTINUUM_COLOR)


def add_cutout_legend(fig: Figure) -> None:
    # ONE FIGURE-LEVEL LEGEND EXPLAINING EVERY CUTOUT ELEMENT.
    handles = [
        Line2D([], [], marker="o", ms=3, lw=1, color=CUTOUT_FLUX_COLOR, label="Flux samples"),
        Line2D([], [], ls="--", lw=1, color=CUTOUT_HITRAN_COLOR, label="HITRAN line"),
        *[
            Line2D([], [], marker="x", ls="none", ms=8, mew=2, color=color, label=f"{status.capitalize()}: minimum and border")
            for status, color in CUTOUT_STATUS_COLORS.items()
        ],
        Line2D([], [], lw=1.2, color=CUTOUT_CONTINUUM_COLOR, label="Continuum"),
        Line2D([], [], marker="s", ls="none", ms=4, mfc="none", mec=CUTOUT_SIDEBAND_COLOR, label="Sideband points used"),
        Patch(color=CUTOUT_CORE_COLOR, alpha=0.2, label="Core region"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), fontsize=7, frameon=False)


def build_cutout_page(
    wave_nm,
    flux,
    rows: list,
    nRows: int,
    nCols: int,
    half_window_nm: float = SEARCH_HALF_WINDOW_NM,
    line_sigma_nm: float = DEFAULT_LINE_SIGMA_NM,
    mask_lines_nm: np.ndarray | None = None,
    mask_offset_nm: float = 0.0,
):
    # ONE PAGE OF CUTOUT PANELS WITH A SINGLE LEGEND; THE CALLER SAVES AND CLOSES THE FIGURE.
    fig, axes = make_axes_grid(nRows, nCols)
    for ax, row in zip(axes, rows):
        plot_line_cutout(ax, wave_nm, flux, row, half_window_nm, line_sigma_nm, mask_lines_nm, mask_offset_nm)
    for ax in axes[len(rows) :]:
        ax.axis("off")

    add_cutout_legend(fig)
    fig.tight_layout(rect=(0, CUTOUT_LEGEND_SPACE, 1, 1))
    return fig


def write_diagnostic_cutouts(
    wave_nm,
    flux,
    df: pd.DataFrame,
    path: Path,
    half_window_nm: float = SEARCH_HALF_WINDOW_NM,
    panels_per_page: int = PANELS_PER_FIG,
    line_sigma_nm: float = DEFAULT_LINE_SIGMA_NM,
    mask_lines_nm: np.ndarray | None = None,
    mask_offset_nm: float = 0.0,
) -> int:
    # WRITE A MULTI-PAGE PDF OF CUTOUTS FOR EVERY LINE IN LINE ORDER; RETURN THE PANEL COUNT.
    wave_nm = np.asarray(wave_nm, dtype=float)
    flux = np.asarray(flux, dtype=float)

    # LINES WITH NO SAMPLES IN THE WINDOW HAVE NOTHING TO SHOW.
    shown = df.loc[df["reason"] != "too_few_points"].sort_values("line_nm", kind="stable")

    if shown.empty:
        return 0

    apply_plot_style()
    nCols = min(N_COLS, panels_per_page)
    nRows = int(np.ceil(panels_per_page / nCols))
    path.parent.mkdir(parents=True, exist_ok=True)

    with PdfPages(path) as pdf:
        for _, pageRows in chunks(list(shown.to_dict("records")), panels_per_page):
            fig = build_cutout_page(
                wave_nm, flux, pageRows, nRows, nCols, half_window_nm, line_sigma_nm, mask_lines_nm, mask_offset_nm
            )
            pdf.savefig(fig)
            plt.close(fig)

    log_detail(f"saved {path}")
    return len(shown)


# =========================
# TABLES
# =========================
def build_lines_table(
    spectrum: str, instrument: str, version: str, df: pd.DataFrame, differential: pd.Series | None = None
) -> pd.DataFrame:
    # ONE ROW PER MEASURED LINE FOR THE LINES CSV.
    table = df[LINES_TABLE_COLUMNS].copy()
    table.insert(0, "version", version)
    table.insert(0, "instrument", instrument)
    table.insert(0, "spectrum", spectrum)
    table["differential_nm"] = np.nan if differential is None else differential.to_numpy()

    return table


def stats_columns(prefix: str, values: np.ndarray | list) -> dict:
    # MEDIAN AND ROBUST SIGMA COLUMNS FOR ONE SERIES.
    stats = robust_stats(values)
    return {f"median_{prefix}_nm": stats["median"], f"sigma_{prefix}_nm": stats["sigma"]}


def build_summary_row(
    spectrum: str,
    instrument: str,
    original: pd.DataFrame,
    shifted: pd.DataFrame | None,
    shift_info: dict | None,
    differential_original: pd.Series | None = None,
    differential_shifted: pd.Series | None = None,
    sigma_info: dict | None = None,
) -> dict:
    # ONE ROW PER SPECTRUM FOR THE SUMMARY CSV (SHIFT, LINE WIDTH, STATS AND REJECT COUNTS).
    row = {
        "spectrum": spectrum,
        "instrument": instrument,
        "status": "ok",
        "error": "",
        "line_sigma_nm": np.nan if sigma_info is None else sigma_info["sigma_nm"],
        "n_width_fits": 0 if sigma_info is None else sigma_info["n_fits"],
        "n_width_failed": 0 if sigma_info is None else sigma_info["n_failed_fits"],
        "line_sigma_mad_nm": np.nan if sigma_info is None else sigma_info["sigma_mad_nm"],
        "shift_nm": np.nan if shift_info is None else shift_info["shift_nm"],
        "n_lines": 0 if shift_info is None else shift_info["n_lines"],
        "n_measured": len(original),
        "n_ok": int(original["ok"].sum()),
        "n_good_original": len(good_offsets(original)),
        "n_good_shifted": np.nan if shifted is None else len(good_offsets(shifted)),
    }
    row.update(stats_columns("original", good_offsets(original)))
    row.update(stats_columns("shifted", [] if shifted is None else good_offsets(shifted)))

    diffSets = (("diff_original", original, differential_original), ("diff_shifted", shifted, differential_shifted))
    for name, df, diff in diffSets:
        values = [] if diff is None else diff[good_mask(df)].to_numpy()
        row.update(stats_columns(name, values))

    row.update({f"reason_{reason}": count for reason, count in reject_counts(original).items()})
    row.update({f"mode_{mode}": int((original["continuum_mode"] == mode).sum()) for mode in CONTINUUM_MODES})

    return row


def build_failed_row(instrument: str, failure: dict) -> dict:
    # ONE SUMMARY ROW FOR A FILE THAT COULD NOT BE READ OR MEASURED.
    file = Path(failure["file"])
    return {
        "spectrum": f"{file.parent.name}/{file.name}",
        "instrument": instrument,
        "status": "failed",
        "error": failure["error"],
    }


def write_tables(
    lines_table: pd.DataFrame,
    summary_table: pd.DataFrame,
    validation: pd.DataFrame | None = None,
    prefix: str | None = None,
) -> list:
    # WRITE THE LINES AND SUMMARY CSVS, AND THE REFERENCE-LINE VALIDATION CSV WHEN GIVEN; RETURN THE PATHS WRITTEN.
    prefix = OUTFILE_PREFIX if prefix is None else prefix
    OUTDIR.mkdir(parents=True, exist_ok=True)

    tables = [("lines", lines_table), ("summary", summary_table)]
    if validation is not None:
        tables.append(("reference_lines", validation))

    written = []
    for suffix, table in tables:
        out = OUTDIR / f"{prefix}_{suffix}.csv"
        table.to_csv(out, index=False)
        log_detail(f"saved {out}")
        written.append(out)

    return written


# =========================
# MAIN
# =========================
def xshooter_name(spec: dict) -> str:
    # X-SHOOTER FILE NAMES REPEAT ACROSS DIRECTORIES, SO PREFIX THE PARENT FOLDER.
    return f"{spec['file'].parent.name}/{spec['file'].name}"


def assemble_tables(
    all_results: list,
    xshooter: list,
    xsh_results: list,
    failures: list | None = None,
    xsh_sigmas: list | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    # BUILD THE LINES AND SUMMARY TABLES FOR THE ANALYSED SPECTRA (ORIGINAL AND SHIFTED),
    # THE X-SHOOTER VALIDATION MEASUREMENTS (CONTROL) AND FAILED FILES.
    lines, summary = [], []

    for res in all_results:
        original, shifted = res["results_original"], res["results_shifted"]
        instrument = res["instrument"]
        lines.append(build_lines_table(res["name"], instrument, "original", original, res["differential_original"]))
        lines.append(build_lines_table(res["name"], instrument, "shifted", shifted, res["differential_shifted"]))
        summary.append(
            build_summary_row(
                res["name"],
                instrument,
                original,
                shifted,
                res["shift_info"],
                res["differential_original"],
                res["differential_shifted"],
                res["sigma_info"],
            )
        )

    sigmas = xsh_sigmas or [None] * len(xshooter)
    for spec, df, sigmaInfo in zip(xshooter, xsh_results, sigmas):
        lines.append(build_lines_table(xshooter_name(spec), "XSHOOTER", "original", df))
        summary.append(build_summary_row(xshooter_name(spec), "XSHOOTER", df, None, None, sigma_info=sigmaInfo))

    summary.extend(build_failed_row(f["instrument"], f) for f in failures or [])

    # A RUN WHERE EVERY SPECTRUM FAILED HAS NO LINE ROWS, ONLY FAILED SUMMARY ROWS.
    if not lines:
        emptyColumns = ["spectrum", "instrument", "version", *LINES_TABLE_COLUMNS, "differential_nm"]
        return pd.DataFrame(columns=emptyColumns), pd.DataFrame(summary)

    return pd.concat(lines, ignore_index=True), pd.DataFrame(summary)


def print_settings_header() -> None:
    # PRINT THE SETTINGS THAT DEFINE THIS RUN, SO THE LOG RECORDS WHAT WAS ANALYSED.
    slitCut = "none" if MAX_SLIT_WIDTH_ARCSEC is None else f"<= {MAX_SLIT_WIDTH_ARCSEC} arcsec"
    snrCut = "none" if MIN_MEDIAN_SNR is None else f">= {MIN_MEDIAN_SNR}"
    print("SOXS NIR telluric wavelength offsets")
    print(f"  SOXS data:      {SOXS_ROOT}")
    linesCut = "none" if MIN_GOOD_LINES is None else f">= {MIN_GOOD_LINES}"
    print(f"  SOXS targets:   {', '.join(SOXS_MATCH_STRING)} (slit {slitCut}, median SNR {snrCut}, good lines {linesCut})")
    print(f"  X-shooter data: {XSHOOTER_ROOT} ({XSHOOTER_MATCH_STRING}, max {MAX_XSHOOTER_FILES} files)")
    print(f"  Line list:      {TELL_FILE}")
    print(f"  Output:         {OUTDIR}")


def print_validation_report(validation: pd.DataFrame, xsh_results: list, xsh_sigmas: list | None = None) -> None:
    # PRINT THE VALIDATION COUNT, THE X-SHOOTER CONTROL STATS AND THE X-SHOOTER LINE WIDTH.
    if validation["validation_available"].all():
        nValid = int(validation["is_valid"].sum())
        print(f"  {nValid} of {len(validation)} HITRAN lines validated")
    else:
        print(
            f"  ! Only {len(xsh_results)} usable X-shooter spectra (need {MIN_XSH_SPECTRA}). "
            "Validation unavailable: all HITRAN lines are measured and the differential is skipped."
        )

    if xsh_results:
        control = robust_stats(np.concatenate([good_offsets(df) for df in xsh_results]))
        print(
            f"  X-shooter control offsets: median {control['median']:+.4f} nm, "
            f"σ {control['sigma']:.4f} nm (N={control['n']})"
        )

    if xsh_sigmas:
        widths = [info["sigma_nm"] for info in xsh_sigmas]
        print(f"  X-shooter line σ: median {np.median(widths):.3f} nm (range {min(widths):.3f} to {max(widths):.3f})")


def print_shift_report(all_results: list) -> None:
    # PRINT ONE TABLE ROW PER SPECTRUM (GLOBAL SHIFT AND OFFSET STATS), THEN THE MEDIAN AND SPREAD OF THE SHIFTS.
    if not all_results:
        return

    names = trim_common_suffix([res["name"] for res in all_results])
    nameWidth = max(len("spectrum"), *(len(name) for name in names))
    pad = " " * (nameWidth + 2)

    print(f"  {pad}{'':16}  {'line':>6}  {'':>5}  {'global':>8}  {'':>4}  {'original':^16}  {'after shift':^16}")
    print(
        f"  {'spectrum':<{nameWidth}}  {'date':<16}  {'σ':>6}  {'fits':>5}  {'shift':>8}  {'N':>4}  "
        f"{'median':>8}  {'σ':>6}  {'median':>8}  {'σ':>6}"
    )
    for name, res in zip(names, all_results):
        orig = robust_stats(good_offsets(res["results_original"]))
        shifted = robust_stats(good_offsets(res["results_shifted"]))
        print(
            f"  {name:<{nameWidth}}  {str(res['date'])[:16]:<16}  {res['sigma_info']['sigma_nm']:6.3f}  "
            f"{res['sigma_info']['n_fits']:5d}  {res['shift_nm']:+8.4f}  {res['shift_info']['n_lines']:4d}  "
            f"{orig['median']:+8.4f}  {orig['sigma']:6.4f}  {shifted['median']:+8.4f}  {shifted['sigma']:6.4f}"
        )

    shifts = [res["shift_nm"] for res in all_results]
    print(f"  All values in nm. Median global shift {np.median(shifts):+.4f} nm, std {np.std(shifts):.4f} nm")


def print_failures(failures: list) -> None:
    # LIST EVERY FILE THAT FAILED TO LOAD OR TO GIVE A GLOBAL SHIFT.
    if not failures:
        return

    print(f"\n{len(failures)} failed file(s):")
    for failure in failures:
        print(f"  {failure['instrument']} {failure['file']}: {failure['error']}")


def write_instrument_plots(results: list, instrument: str, prefix: str) -> list:
    # WRITE THE CUTOUTS PDF (FIRST SPECTRUM), THE GRID PAGES AND THE SUMMARY FIGURE OF ONE INSTRUMENT; RETURN THE PATHS WRITTEN.
    written = []
    if DIAGNOSTIC_CUTOUTS:
        first = results[0]
        cutoutPath = OUTDIR / f"{prefix}_cutouts.pdf"
        nPanels = write_diagnostic_cutouts(
            first["wave"],
            first["flux"],
            first["results_original"],
            cutoutPath,
            line_sigma_nm=first["sigma_info"]["sigma_nm"],
            mask_lines_nm=first["all_lines_nm"],
            mask_offset_nm=-first["shift_nm"],
        )
        if nPanels:
            written.append(cutoutPath)

    written.extend(plot_offset_grid(results, instrument, prefix))
    written.extend(plot_summary_offset_vs_wavelength(results, instrument, prefix))
    return written


def main() -> None:
    print_settings_header()

    log_step(1, "Loading the line list and spectra")
    tell_nm_air = load_hitran_air_nm(TELL_FILE)
    print(f"  HITRAN: {tell_nm_air.size} lines (air wavelengths)")
    soxs, soxsFailures = find_soxs_spectra()
    xshooter, xshFailures = find_xshooter_spectra()

    if SHOW_FIG:
        show_spectra_and_reference_line(soxs, xshooter, tell_nm_air, plot=True)

    # VALIDATE THE LINE LIST AGAINST THE X-SHOOTER REFERENCE SPECTRA.
    log_step(2, "Validating HITRAN lines against X-shooter")
    xsh_results, xsh_sigmas = measure_spectra(xshooter, tell_nm_air)
    validation = validate_reference_lines(xsh_results, tell_nm_air)
    measurement_lines = select_measurement_lines(validation)
    print_validation_report(validation, xsh_results, xsh_sigmas)

    # MEASURE ALL LINE OFFSETS AND GLOBAL SHIFTS FOR EACH SOXS SPECTRUM.
    log_step(3, f"Measuring SOXS offsets on {len(measurement_lines)} lines")
    all_results, analysisFailures = build_analysis_results(
        soxs, measurement_lines, validation, tell_nm_air, min_good_lines=MIN_GOOD_LINES
    )
    failures = soxsFailures + xshFailures + analysisFailures
    print_shift_report(all_results)

    # NO SOXS RESULT (E.G. EVERY SPECTRUM CUT BY THE SLIT FILTER) STILL LEAVES THE X-SHOOTER PASS TO RUN.
    written = []
    if all_results:
        lines_table, summary_table = assemble_tables(all_results, xshooter, xsh_results, failures, xsh_sigmas)
        written.extend(write_tables(lines_table, summary_table, validation))
        written.extend(write_instrument_plots(all_results, "SOXS", OUTFILE_PREFIX))
    else:
        print("  No SOXS spectrum gave a result: no SOXS tables or plots written.")

    # REPEAT THE SAME ANALYSIS, TABLES AND PLOTS FOR THE X-SHOOTER SPECTRA ON THE SAME MEASUREMENT LINES.
    log_step(4, "Measuring X-shooter offsets (control)")
    xshAnalysis, xshAnalysisFailures = build_analysis_results(
        xshooter, measurement_lines, validation, tell_nm_air, instrument="XSHOOTER"
    )
    xshAnalysis = rebase_differentials_on_shifted_median(xshAnalysis, measurement_lines)
    print_shift_report(xshAnalysis)

    # THE X-SHOOTER SUMMARY ALSO LISTS THE FILES THAT FAILED TO LOAD, SO EVERY SELECTED FILE IS ACCOUNTED FOR.
    xshAllFailures = xshFailures + xshAnalysisFailures
    if xshAnalysis or xshAllFailures:
        xshLines, xshSummary = assemble_tables(xshAnalysis, [], [], xshAllFailures)
        written.extend(write_tables(xshLines, xshSummary, prefix=XSH_OUTFILE_PREFIX))

    if xshAnalysis:
        written.extend(write_instrument_plots(xshAnalysis, "XSHOOTER", XSH_OUTFILE_PREFIX))
    else:
        print("  No X-shooter spectrum gave a result: no X-shooter plots written.")

    print_failures(failures + xshAnalysisFailures)
    print(f"\nWrote {len(written)} file{'' if len(written) == 1 else 's'} to {OUTDIR}")


if __name__ == "__main__":
    main()
