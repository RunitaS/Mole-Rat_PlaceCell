"""
Theta frequency/power vs. running speed -- v15: v14 with NOTHING smoothed.

v15 (19 Dec 2026, copy of ThetaVsSpeed_v14_RegCorrected.py, user's choice):
  * no Gaussian smoothing of the 0.25 s time bins: SMOOTH_COLUMNS = [], so
    speed AND theta (Frequency, Power, PowerAbsdB) are the unsmoothed bin
    values in every analysis -- the Mobile flag (speed >= 4 cm/s), the dB
    baseline, the Dunn fit, PC_bin, PC_cont and every figure. (v14: speed
    smoothed, theta unsmoothed; v14 of 17 Dec: both smoothed.) The tracking
    position is still cleaned and smoothed before speed is computed
    (_smooth_tracking_position, POS_SMOOTH_SIGMA_SMP), as in every version;
  * a parquet saved with smoothed columns is put back to its <column>_raw
    values (smooth_time_bins);
  * output -> Mobility_v15_Unsmoothed. StndAln_ThetaVsSpeed_v15_Unsmoothed.py
    redoes the analysis from v14's saved parquet.
Everything else is v14's; its description follows.

v14: v13 with 4 cm/s speed bins.

v14 (15 Dec 2026, copy of ThetaVsSpeed_v13_RegCorrected.py), everything else
unchanged:
  * every speed binning uses 4 cm/s: the Dunn per-file fit
    (DUNN_SPEED_BIN_WIDTH_CMS 5 -> 4; bins [4, 8), [8, 12), ... cm/s) -- the
    mixed-model binning (SPEED_BIN_WIDTH_CMS) and PC_bin (pc.SPEED_BIN_CMS)
    were already 4 cm/s;
  * no upper speed cut in the Dunn fit (DUNN_SPEED_UPPER_PCTILE 90 -> None):
    every moving epoch (>= 4 cm/s) is in the fit, the fastest included;
  * sparse-bin rule in the Dunn fit, the PC_bin one (DUNN_MIN_BIN_FRAC = 0.2 %):
    a moving speed bin holding < 0.2 % of the file's moving epochs is left out
    of the fit (drawn blue in the per-file figures);
  * per-file figures (DunnFig3/PerFile/<file>.png) hold three sections: the
    Dunn fit, the PC_bin fit with its stats, and the file's ACG theta epochs
    (frequency vs. peak range, speed in discrete bands, histograms stacked by
    band); see section "Per-file overview figures";
  * output -> Mobility_v11_RegCorrected_4cmsBins (v13's Mobility_v10_RegCorrected
    is kept).
v14 changes of 17 Dec 2026 (user's choices):
  * smoothing for every analysis (section "Smoothing of the time bins",
    smooth_time_bins): speed and theta (Frequency, Power, PowerAbsdB) of the
    0.25 s time bins are Gaussian-smoothed per file (0.3 s sigma, within
    unbroken runs, the place-cell smoothing), and the Dunn fit, PC_bin, PC_cont,
    Mobile, the dB baseline and every figure use the smoothed values
    (unsmoothed: <column>_raw in the parquet). Before, only PC_bin / PC_cont
    were smoothed;
  * (19 Dec 2026, user's choice) theta NOT smoothed any more: SMOOTH_COLUMNS =
    ["Speed"], so the Dunn fit, PC_bin, PC_cont and every figure use the
    unsmoothed Frequency / Power / PowerAbsdB against the smoothed speed; the
    figure text follows SMOOTH_COLUMNS. StndAln_ThetaVsSpeed_v14_UnsmoothedTheta.py
    redoes the figures and stats from the saved parquet;
  * PC_bin / PC_cont follow the regression's speed rules: in the fit if
    smoothed speed >= 4 cm/s (was > 1 cm/s), the regression's upper cut (none;
    was < 90 cm/s), the regression's open-ended 4 cm/s bins from 4 cm/s (were
    from 1 cm/s) and sparse-bin rule on the moving samples. PC_bin still fits
    against the bin centres (the regression: the bins' median speed).

Below: v13's description (its "5 cm/s" bins are 4 cm/s in v14).

v13 (14 Dec 2026, copy of ThetaVsSpeed_v12_Ferret_Mobility.py), everything else
unchanged:
  * every regression line is fitted by one function, wls_linregress, with the
    textbook formulas beta1 = sum((y - ybar)(x - xbar)) / sum((x - xbar)^2) and
    beta0 = ybar - beta1 * xbar, the means being weighted means when weights are
    given;
  * Dunn per-file fit (dunn_fit): weighted least squares, weights = 0.25 s
    epochs in each 5 cm/s speed bin, so bins with few epochs pull the line less
    (v12: unweighted OLS through the bin medians, as the paper);
  * PC_bin was already count-weighted (pc._weighted_linregress, same formulas);
    it now uses wls_linregress. PC_cont fits one point per sample, so it stays
    OLS (all weights 1);
  * output -> Mobility_v10_RegCorrected (v12's Mobility_v9_DunnFig3 is kept).

Below: v12's description.

Recursively finds every Neuralynx .ncs LFP file under ROOT_DIR, pairs it with
the tracking .csv in its own folder, cleans the LFP the same way as
ACG_theta_continuity_TT_Thresholded_EDmin_LFPclean_v3.py (resample -> notch ->
detrend -> low-pass), then band-pass filters to theta and estimates
instantaneous frequency/power using the peak-trough interpolation method of
Dunn et al. 2022 (Nature Communications 13:5905, the ferret theta paper) --
a port of the paper's own implementation
(calculate_peak_trough_signal_parameters.m / findMinMax.m /
clean_peaks_and_troughs.m, Toolbox/Signal-processing/,
https://github.com/slsdunn/theta-paper-code), binned in 0.25 s time bins
(median per bin) against running speed computed from the cleaned tracking
position.

v12 (12 Dec 2026, copy of ThetaVsSpeed_v11_Ferret_Mobility.py). The loading,
cleaning, theta estimation, ACG theta-epoch selection and saturation rejection
are v11's, unchanged, and the per-time-bin parquet has the same columns. Only
the speed-vs-theta analysis is replaced, by the one of Dunn et al. (their Fig.
3c,d,i,j; section "Speed vs. theta: Dunn et al. 2022 Fig. 3 method"): per .ncs
file, an ordinary least-squares line through the median theta frequency /
power (dB) of 5 cm/s speed bins of the moving 0.25 s time bins, with beta1, R^2
and p per file as printed on the paper's panels, files significant at
p < 0.05/k, and the slopes across files described as mean +/- SD (no group
test). Output -> OUTPUT_DIR/DunnFig3. The v11 pooled mixed model and the arena
and session-type comparisons are not run here; their results stay in v11's
folder (Mobility_v8_ACGTheta_v2).
Summary figures over all files (12 Dec 2026; section "Summary figures over all
files") -> OUTPUT_DIR: every file's epochs and OLS line in one Fig. 3-style
panel (DunnFig3_AllFiles*.png), and v11's file-unit figures drawn from the v12
fits (FileSlopes_<measure> with t-test / Wilcoxon / LMM on the slopes; %
positive, both-significant and all-files-significant figures).
StndAln_ThetaVsSpeed_DunnFig3.py runs the v12 analysis on a saved per-time-bin
parquet; StndAln_ThetaVsSpeed_DunnFig3_AllFiles.py only the summary figures.
Place-cell speed-modulation method (14 Dec 2026; section "Speed vs. theta:
place-cell speed-modulation method"): the binned and continuous strategies of
PlaceCell_Main_v22.py's _compute_speed_modulation, per file, without its
shuffle, kept apart -> OUTPUT_DIR/PC_bin and OUTPUT_DIR/PC_cont (per-file
tables + the Dunn-style summary figures of each strategy).
StndAln_ThetaVsSpeed_PCSpeedMod.py runs only this on the saved parquet.

Preprocessing carried over from v11 and earlier versions:
  * Immobility: time bins with running speed below MIN_SPEED_CMS (4 cm/s) are
    kept in the parquet (column Mobile = False) but not fitted (gray in the
    figures).
  * Theta power columns of the parquet: Power (squared peak-trough amplitude,
    uV^2), PowerdB (10*log10(Power / B), B = the session's power while running
    at DB_BASELINE_SPEED_CMS) and PowerRel (% of the REL_POWER_BAND power over
    the ACG theta epochs). The Dunn analysis uses 10*log10(Power) (dB re 1 uV^2),
    the paper's scale; its per-file slope equals that of PowerdB.
  * Copied .ncs files dropped (DROP_DUPLICATE_LFP): within a recording folder,
    files with identical record timestamps / valid-sample counts / samples are
    copies of one signal; only the first in natural name order is analysed.
    The files are read from the list made once by Make_NcsFileList.py
    (NCS_FILE_LIST_CSV) -- no directory walk or file comparison per run.
  * ADC saturation removed (REJECT_SATURATED_BINS), as in
    Figc_ACG_ScalingCorrected_v11_SaturationReject.py: the amplifier clips at
    +/-InputRange, read from each file's own .ncs header (1500 or 1000 uV).
    Clipped samples are found on the raw, repaired native-rate trace, before
    any filtering, and every clipped run is widened by SATURATION_MARGIN_S
    (0.2 s) on both sides, because filtering spreads the clip edges. Every
    0.25 s time bin (BINSIZE) that overlaps a widened run is removed (its
    Frequency/Power are set to NaN and the row is dropped with the other NaN
    bins), and the widened-run samples are left out of the relative-power
    denominator (TotalPower). Per-file counts -> Saturation_summary.xlsx.
  * ACG theta epochs only (v11). The ACG script (ACG_MODULE_NAME,
    Figc_ACG_ScalingCorrected_v12_SaturationReject.py) is imported and its
    process_ncs_for_acg is run on every .ncs file, with its own loading,
    cleaning and epoch rejection. It is used ONLY to find which 1 s epochs are
    theta: an epoch is kept if the ACG tested it and its ED_min reference
    frequency lies in 3-7 Hz (`skipped` False). Every other epoch is dropped:
    non-theta epochs, and epochs the ACG rejected before its test (short
    records, clipping, MAD artifacts, no speed). Frequency, power and speed come
    from this script's own pipeline. ACG epoch k covers [trace start + k s,
    trace start + (k+1) s) of the 1 kHz trace (both scripts load the same
    repaired trace, same start time, same resampling). The 0.25 s time bins are
    laid on that grid -- bin b = [trace start + b * 0.25 s, + 0.25 s], epoch
    b // 4 -- so each theta epoch gives 4 bins, and only the bins of theta
    epochs are kept. Per-file epoch/bin counts -> ACG_ThetaEpochs_summary.xlsx;
    every ACG epoch row (start time, freq_est, theta or not) -> ACG_epochs.parquet.
"""

import os
import re
import textwrap
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import signal
from scipy.ndimage import gaussian_filter1d
from scipy.stats import pearsonr, ttest_1samp, wilcoxon
from scipy.stats import t as t_dist
import statsmodels.formula.api as smf
import matplotlib.pyplot as plt
import matplotlib.patheffects as path_effects

# ---- Timestamp-anchored .ncs loading ----
# ncs_repair.py corrects the partial-record and sample-loss timing error in the
# raw .ncs files (see its header). It sits in this script's folder; the absolute
# path also finds it when running cell-by-cell from another working directory.
import sys
NCS_REPAIR_DIR = r'C:\Runita\NMR\Mole-Rat_PlaceCell\Codes\Theta\Codes\ncsDropCorr'
if NCS_REPAIR_DIR not in sys.path:
    sys.path.insert(0, NCS_REPAIR_DIR)
from ncs_repair import load_repaired_uv, open_ncs, find_runs
import LFP_Preprocess as lfp_pre  # preprocessed .ncs copies: repair, saturation, FS_LFP, notch
from NcsFileList_Utils import listed_ncs_files, listed_copies, natural_key
import importlib


# %% ==================== Configuration ===========================================

# Root directory to search recursively for .ncs files. Every .ncs found
# anywhere under this tree (in any subfolder) is processed, paired with the
# single tracking .csv that lives in the same folder.
ROOT_DIR = r'X:\NMR_group_data\Runita\Analysis\Thesis\Corr_Data_SpkQltyFilt\SpikeQualityFilt\SpikeQualityFilt_v1_PlaceCellData\PC_True_SiSkaggsAdptBin_Final'

# Everything is written here; the Dunn Fig. 3 analysis to OUTPUT_DIR / DunnFig3.
# (v11: Mobility_v8_ACGTheta_v2, same preprocessing; v12: Mobility_v9_DunnFig3,
# same preprocessing, unweighted Dunn fit; v13: Mobility_v10_RegCorrected, 5 cm/s
# Dunn bins.)
OUTPUT_DIR = Path(ROOT_DIR) / 'Results' / 'ThetaVsSpeed' / 'Mobility_v15_Unsmoothed'

# Per-time-bin rows of every analysed file, ACG theta epochs only (all speeds;
# Mobile flags the rows used in the fits).
OUTPUT_PARQUET = str(OUTPUT_DIR / 'ThetaVsSpeed_Mobility_out.parquet')

# ---- ACG theta epochs (see module header) ----
# The ACG script whose process_ncs_for_acg labels each 1 s epoch theta or not
# (module in NCS_REPAIR_DIR, imported, not copied: its own settings apply --
# ACG_FREQ_RANGE 3-7 Hz, EPOCH_SEC, FS_ACG, rejection switches).
ACG_MODULE_NAME = 'Figc_ACG_ScalingCorrected_v12_SaturationReject'
acg = importlib.import_module(ACG_MODULE_NAME)
# Every ACG epoch row of every file (start time, freq_est, theta or not)
ACG_EPOCHS_PARQUET = str(OUTPUT_DIR / 'ACG_epochs.parquet')

# ---- Immobility exclusion ----
# Time bins with running speed below MIN_SPEED_CMS are immobility: kept in the
# output and drawn in EXCLUDED_COLOR on the speed-axis figures, but not used
# in any fit (mixed model or per-session OLS).
MIN_SPEED_CMS = 4.0
EXCLUDED_COLOR = '#B0B0B0'

# ---- Copied LFP files ----
# Some recording folders hold bit-identical copies of one .ncs signal (placed
# so every tetrode had a matched LFP file). True: analyse only the first file
# of each set of copies (natural name order, e.g. CSC1 of CSC1 = CSC4), as
# listed in NCS_FILE_LIST_CSV (made by Make_NcsFileList.py for ROOT_DIR).
# False: every .ncs file under ROOT_DIR (directory walk, copies included).
DROP_DUPLICATE_LFP = True
NCS_FILE_LIST_CSV = r'X:\NMR_group_data\Runita\Analysis\Thesis\Corr_Data_SpkQltyFilt\SpikeQualityFilt\SpikeQualityFilt_v1_PlaceCellData\PC_True_SiSkaggsAdptBin_Final\NcsFileList\Ncs_files_to_analyse.csv'
# Run metadata (all settings, data/script paths) + a copy of this script
# are written here -- see save_run_metadata.
META_DIR = OUTPUT_DIR / 'meta'

# ---- Acquisition (Neuralynx .ncs) ----
NATIVE_FS = 32000  # native .ncs sampling rate (Hz)
# V per ADC count is read from each file's own header (-ADBitVolts, see
# read_ncs_adbitvolts): it follows the recording's InputRange, which differs
# between animals (1500 uV -> 4.58e-8 V, 1000 uV -> 3.05e-8 V), so a single
# hard-coded constant would scale animals' power differently.

# Neuralynx .ncs record format (512 int16 samples per record, 16 kB header skipped)
ncs_dtype = np.dtype([
    ('timestamp'  , '<u8'),
    ('sc_number'  , '<u4'),
    ('cell_number', '<u4'),
    ('params'     , '<u4'),
    ('samples'    , '<i2', (512,)),
])

# ---- ADC saturation (as in Figc_ACG_ScalingCorrected_v11_SaturationReject.py) ----
# The clipping level is each file's own -InputRange header value (uV), never a
# fixed number: 1500 uV for some recordings, 1000 uV for others. Clipped samples
# are stored at ADMaxValue = 32767 counts, so a sample counts as clipped if
# |value| >= InputRange - SATURATION_TOL_STEPS ADC steps (one step = ADBitVolts);
# 1.5 steps flags exactly the +/-32767 rail and is safe against rounding.
REJECT_SATURATED_BINS = True     # True: drop every time bin within SATURATION_MARGIN_S of clipping
SATURATION_TOL_STEPS  = 1.5      # ADC steps below +/-InputRange that still count as clipped
# Each clipped run is widened by this much on both sides before time bins are
# rejected, since filtering spreads the sharp clip edges into neighbouring samples.
SATURATION_MARGIN_S   = 0.2      # s, either side of each clipped run

# ---- 50 Hz line-noise cleaning (European mains) ----
LINE_HARMONICS = [50.0, 100.0, 150.0, 200.0]
NOTCH_Q = 30.0

# ---- Low-pass filtering (restrict the broadband trace to <100 Hz before
# the theta-band filter below, so high-frequency content can't distort peak
# finding) ----
LOWPASS_CUTOFF_HZ = 100.0
LOWPASS_ORDER = 4

# ---- Working sample rate for the cleaned LFP / theta filtering / peak
# finding (the raw .ncs is resampled down to this rate) ----
FS_LFP = 1000

# ---- Theta band-pass (applied after the general LFP cleanup, on top of it) ----
BANDPASS_CUTOFF = (3.0, 7.0)
FILTER_ORDER = 5

# ---- Peak/trough detection for the instantaneous frequency/power estimate
# (see estimate_instantaneous_frequency_power) -- findMinMax.m's hysteresis
# threshold, as a fraction of the band-passed signal's median absolute
# amplitude. Dunn et al.'s own value ("chosen empirically"). ----
PEAK_THRESH_PC = 0.25

# ---- Edge trimming (seconds) -- drops filtfilt edge artifacts from the
# start/end of each cleaned trace ----
TRIM_DUR = 0.25

BINSIZE = 0.25

# Representative value computed for every bin -- both the per-time-bin
# (BINSIZE) aggregation in bin_data and the per-speed-bin aggregation in
# aggregate_by_speed_bin (the values the mixed model is fit on). 'median' or
# 'mean'.
BIN_AGG_METHOD = 'median'

# Speed-binning applied before the mixed model (see aggregate_by_speed_bin):
# with BINSIZE=0.25 s time bins, a session contributes thousands of
# Frequency/Power/Speed points, which are not independent samples of the
# speed relationship and inflate the mixed model's apparent significance.
# Grouping by SPEED_BIN_WIDTH_CMS-wide speed bins ([0,4), [4,8), ... cm/s) and
# taking the median Frequency/Power within each (session, bin) group gives one
# value per speed bin visited per session; the mixed model's predictor is the
# bin center (2, 6, 10, ... cm/s). The same width is used by the Fig. 3
# per-session OLS and the individual-file plots (FIG3_SPEED_BIN_WIDTH_CMS).
SPEED_BIN_WIDTH_CMS = 4.0

# ---- Theta-power normalization (see add_normalized_power) ----
# dB baseline: each session's baseline B is the BIN_AGG_METHOD power of its
# time bins with speed in [lo, hi) cm/s. A fixed speed window every session
# covers keeps the baseline from depending on how much fast running a
# session happens to contain (as a session-wide baseline would). The v8
# window (2-5 cm/s) lies mostly below MIN_SPEED_CMS, so it is moved to the
# slowest mobile speeds, keeping its 3 cm/s width. Per-session coverage is
# written to dB_baseline_coverage.xlsx.
DB_BASELINE_SPEED_CMS = (4.0, 90.0)
# Relative power: band whose total power (mean square of the band-passed
# LFP over the session's ACG theta epochs) is the denominator -- matches NORM_BAND in
# Fig4a_PSD_v2_Simul.py.
REL_POWER_BAND = (1.0, 100.0)
REL_POWER_FILTER_ORDER = 4

# (column, file-name suffix, y-axis label, title, slope unit) per power measure
POWER_MEASURES = [
    ("Power", "", "Theta Power [µV²]",
     "Theta Power vs. Speed (no normalization)", "µV²"),
    ("PowerdB", "_dB",
     f"Theta Power [dB re {DB_BASELINE_SPEED_CMS[0]:g}–{DB_BASELINE_SPEED_CMS[1]:g} cm/s]",
     "Theta Power vs. Speed (dB baseline)", "dB"),
    ("PowerRel", "_Relative",
     f"Relative Theta Power [% of {REL_POWER_BAND[0]:g}–{REL_POWER_BAND[1]:g} Hz power]",
     "Theta Power vs. Speed (relative power)", "%"),
]

# ---- Tracking position cleaning (matches
# ACG_theta_continuity_TT_Thresholded_EDmin_LFPclean_v3.py's
# _smooth_tracking_position): frame-to-frame jumps implying a speed above
# POS_JUMP_THRESH_CMS are tracking artifacts, linearly interpolated over,
# then the x/y traces are Gaussian-smoothed with sigma POS_SMOOTH_SIGMA_SMP
# (in samples). Tracking .csv column layout: UNIX timestamp in us (col A),
# x in cm (col D), y in cm (col E).
POS_JUMP_THRESH_CMS = 90.0
POS_SMOOTH_SIGMA_SMP = 1.0

# Per-animal colors — first 4 colors of matplotlib's Pastel1 palette.
ANIMAL_COLORS = {
    'Fa8477': '#FBB4AE',  # Pastel1[0] red
    'Fa1059': '#B3CDE3',  # Pastel1[1] blue
    'Fa23BD': '#CCEBC5',  # Pastel1[2] green
    'Fa5834': '#DECBE4',  # Pastel1[3] purple
}


def animal_color(label, default='#888888'):
    """ANIMAL_COLORS entry for an animal label, matched on the ID so that e.g.
    'Fa1059', '1059Test' and 'FA1059' all resolve; `default` if no ID matches."""
    label = str(label).upper()
    for animal_id, color in ANIMAL_COLORS.items():
        if animal_id[2:].upper() in label:
            return color
    return default


def ordered_animals(labels):
    """Unique animal labels in ANIMAL_COLORS order (unknown labels last, sorted)."""
    labels = list(pd.unique(pd.Series(labels).dropna()))
    known = [a for a in ANIMAL_COLORS if a in labels]
    return known + sorted(a for a in labels if a not in known)


# %% ==================== .ncs / tracking data import ==============================

def read_ncs_adbitvolts(fpath):
    """V per ADC count, from the '-ADBitVolts' line of the 16 kB .ncs header."""
    with open(fpath, 'rb') as f:
        header = f.read(16 * 1024).decode('latin-1')
    m = re.search(r'-ADBitVolts\s+(\S+)', header)
    if m is None:
        raise ValueError('No -ADBitVolts entry in the .ncs header.')
    return float(m.group(1))

def read_ncs_input_range(fpath):
    """Amplifier input range (uV) from the '-InputRange' line of the .ncs header,
    i.e. the level at which the recorded signal clips. None if the header has no
    InputRange (simulated files), in which case no saturation check is possible."""
    with open(fpath, 'rb') as f:
        header = f.read(16 * 1024).decode('latin-1')
    m = re.search(r'^-InputRange[ \t]+(\S+)', header, flags=re.MULTILINE)
    return float(m.group(1)) if m else None


def saturated_samples(lfp_uv, input_range_uv, ad_bit_volts, tol_steps=SATURATION_TOL_STEPS):
    """Boolean mask of clipped samples of the raw, native-rate trace (uV): those
    within `tol_steps` ADC steps of +/-`input_range_uv`. All False if the file
    has no InputRange."""
    if input_range_uv is None:
        return np.zeros(len(lfp_uv), dtype=bool)
    rail_uv = input_range_uv - tol_steps * ad_bit_volts * 1e6
    return np.abs(lfp_uv) >= rail_uv


def near_clip_mask(sat_native, n_out, fs_native=NATIVE_FS, fs_out=FS_LFP,
                   margin_s=SATURATION_MARGIN_S):
    """`sat_native` (native-rate clipped-sample mask) mapped onto the first
    `n_out` samples of the fs_out trace that clean_lfp returns (an fs_out sample
    is clipped if any of the native samples it covers is), then every clipped
    run widened by `margin_s` on both sides."""
    step = int(round(fs_native / fs_out))
    n_full = -(-len(sat_native) // step) * step
    padded = np.zeros(n_full, dtype=bool)
    padded[:len(sat_native)] = sat_native
    sat = padded.reshape(-1, step).any(axis=1)
    sat = np.pad(sat, (0, max(0, n_out - len(sat))))[:n_out]

    starts, lengths = find_runs(sat)
    margin = int(round(margin_s * fs_out))
    edges = np.zeros(n_out + 1, dtype=np.int64)
    np.add.at(edges, np.clip(starts - margin, 0, n_out), 1)
    np.add.at(edges, np.clip(starts + lengths + margin, 0, n_out), -1)
    return np.cumsum(edges[:-1]) > 0


def load_ncs(fpath):
    """Read a Neuralynx .ncs file.

    Returns
    -------
    lfp             : ndarray  repaired trace in microvolts (uV), on a uniform
                                NATIVE_FS grid (see ncs_repair.py)
    start_timestamp : int      UNIX timestamp (us) of the first sample -- same
                                clock as the tracking .csv.
    ad_bit_volts    : float    V per ADC count (this file's -ADBitVolts)
    """
    ad_bit_volts = read_ncs_adbitvolts(fpath)
    lfp, start_us = load_repaired_uv(fpath, ad_bit_volts)
    return lfp, start_us, ad_bit_volts


def notch_filter(x, fs_hz, freqs, Q=30.0):
    """Zero-phase IIR notch at each frequency in `freqs` (skips freqs >= Nyquist)."""
    y = np.asarray(x, dtype=np.float64)
    nyq = fs_hz / 2.0
    for f0 in freqs:
        if f0 <= 0 or f0 >= nyq:
            continue
        b, a = signal.iirnotch(f0, Q, fs_hz)
        y = signal.filtfilt(b, a, y)
    return y


def detrend_signal(x, dtype='linear'):
    """Remove a polynomial trend (default: linear) from the full LFP trace."""
    return signal.detrend(np.asarray(x, dtype=np.float64), type=dtype)  # type: ignore


def lowpass_filter(x, fs_hz, cutoff_hz, order=4):
    """Zero-phase Butterworth low-pass filter (filtfilt)."""
    nyq = fs_hz / 2.0
    b, a = signal.butter(order, cutoff_hz / nyq, btype='low')
    return signal.filtfilt(b, a, np.asarray(x, dtype=np.float64))


def find_position_file(ncs_path):
    """Return the tracking .csv that lives alongside `ncs_path` (same folder).

    Every session folder holds exactly one tracking .csv shared by all its
    .ncs files. Returns None if none is found; if more than one is present,
    the first (alphabetically) is used.
    """
    folder = os.path.dirname(ncs_path)
    candidates = sorted(
        fn for fn in os.listdir(folder)
        if fn.lower().endswith('.csv'))
    if not candidates:
        return None
    if len(candidates) > 1:
        print(f'    Multiple .csv tracking files in {folder}, '
              f'using: {candidates[0]}')
    return os.path.join(folder, candidates[0])


def _smooth_tracking_position(x_cm, y_cm, t_us,
                              jump_thresh_cms=POS_JUMP_THRESH_CMS,
                              sigma_samples=POS_SMOOTH_SIGMA_SMP):
    """Clean and smooth the x/y tracking position before any downstream use
    (iterative jump removal + Gaussian smoothing)."""
    n = len(x_cm)
    if n < 2:
        return x_cm.copy(), y_cm.copy()

    bad = np.zeros(n, dtype=bool)
    for _ in range(n):
        good_idx = np.where(~bad)[0]
        if len(good_idx) < 2:
            break
        dt_good = np.diff(t_us[good_idx]) * 1e-6
        with np.errstate(invalid='ignore', divide='ignore'):
            step_speed = np.hypot(np.diff(x_cm[good_idx]), np.diff(y_cm[good_idx])) / dt_good
        step_speed[dt_good <= 0] = 0.0

        newly_bad = step_speed > jump_thresh_cms
        if not newly_bad.any():
            break
        bad[good_idx[1:][newly_bad]] = True

    good_idx = np.where(~bad)[0]
    if len(good_idx) == 0 or len(good_idx) == n:
        x_clean, y_clean = x_cm.copy(), y_cm.copy()
    else:
        x_clean = np.interp(t_us, t_us[good_idx], x_cm[good_idx])
        y_clean = np.interp(t_us, t_us[good_idx], y_cm[good_idx])

    x_smooth = gaussian_filter1d(x_clean, sigma=sigma_samples, mode='nearest')
    y_smooth = gaussian_filter1d(y_clean, sigma=sigma_samples, mode='nearest')
    return x_smooth, y_smooth


def _instantaneous_speed(x_cm, y_cm, t_us):
    """Per-frame running speed (cm/s), padded to len(t_us) (repeats last value)."""
    dt_s = np.diff(t_us) * 1e-6
    with np.errstate(invalid='ignore', divide='ignore'):
        speed = np.hypot(np.diff(x_cm), np.diff(y_cm)) / dt_s
    speed[dt_s <= 0] = np.nan
    return np.append(speed, speed[-1])


def compute_velocity_from_position(csv_path):
    """Compute running speed (cm/s) from a tracking .csv.

    Column layout (positional): UNIX timestamp in us (col A), x in cm
    (col D), y in cm (col E). Position is cleaned first (jump removal +
    Gaussian smoothing, see `_smooth_tracking_position`), then speed is the
    frame-to-frame displacement of the cleaned trace divided by the actual
    elapsed time between samples.

    Returns
    -------
    time_us : ndarray   absolute UNIX timestamp of each tracking sample (us)
    speed   : ndarray   running speed (cm/s), same length as time_us
    """
    df = pd.read_csv(csv_path, usecols=[0, 3, 4])
    df.columns = ['time_us', 'x', 'y']
    df = df.sort_values('time_us').reset_index(drop=True)

    time_us = df['time_us'].to_numpy(dtype=np.float64)
    x_cm = df['x'].to_numpy(dtype=np.float64)
    y_cm = df['y'].to_numpy(dtype=np.float64)

    x_smooth, y_smooth = _smooth_tracking_position(x_cm, y_cm, time_us)
    speed = _instantaneous_speed(x_smooth, y_smooth, time_us)

    return time_us, speed


def clean_lfp(lfp, fs=FS_LFP):
    """Detrend -> low-pass of the preprocessed trace (LFP_Preprocess.py: repaired,
    resampled to FS_LFP, notched at LINE_HARMONICS) -- the rest of the resample ->
    notch -> detrend -> low-pass pipeline of
    ACG_theta_continuity_TT_Thresholded_EDmin_LFPclean_v3.py's process_ncs_for_acg."""
    lfp = detrend_signal(lfp, dtype='linear')
    lfp = lowpass_filter(lfp, fs, LOWPASS_CUTOFF_HZ, LOWPASS_ORDER)
    return lfp


# %% ==================== Theta filtering / peak-based freq & power =================

def filter_signal(lfp, fs, bandpass_cutoff, filter_order):
    # second-order sections, not (b, a): a narrow (3-7 Hz) order-5 band-pass at
    # 1 kHz has poles so close to the unit circle that the (b, a) polynomial
    # form rounds them outside it, and filtfilt then blows up to an all-NaN trace
    sos = signal.butter(filter_order, bandpass_cutoff, btype="band", fs=fs, output="sos")
    filtered = signal.sosfiltfilt(sos, lfp)
    return filtered


def trim_signal(sig, fs, trim_dur):
    trim_samples = int(trim_dur * fs)
    return sig[trim_samples:-trim_samples]


# ============================================================================
# Peak-trough interpolation (Dunn et al. 2022, Nature Communications
# 13:5905, the ferret theta paper) -- instantaneous frequency/power from
# linear interpolation of peak-to-peak and trough-to-trough intervals of the
# band-passed signal, rather than an analytic-signal (Hilbert/Generalized
# Phase) estimate. Ported verbatim from
# calculate_peak_trough_signal_parameters.m / findMinMax.m /
# clean_peaks_and_troughs.m (Toolbox/Signal-processing/,
# https://github.com/slsdunn/theta-paper-code).
# ============================================================================

def _find_min_max(sig, thresh_pc):
    """findMinMax.m: hysteresis-based local peak/trough detector -- a new
    peak is only confirmed once the signal has since fallen at least
    `thresh_pc` * median(|sig|) below it (and symmetrically for troughs), so
    small ripples on the way to the real extremum don't register as spurious
    extrema of their own.

    Returns
    -------
    max_point, min_point : (n, 2) arrays of [sample_index, value], in
        detection order.
    min_change : the amplitude range (thresh_pc * median(|sig|)) used.
    """
    n = len(sig)
    valid = ~np.isnan(sig)
    if not valid.any():
        return np.empty((0, 2)), np.empty((0, 2)), np.nan

    min_change = np.nanmedian(np.abs(sig)) * thresh_pc

    first_valid = np.flatnonzero(valid)[0]
    next_max_y = sig[first_valid] + min_change
    next_min_y = sig[first_valid] - min_change

    looking_for = 1  # 1 = next confirmation will be a trough (tracking a running local max) -- 0 = next confirmation will be a peak
    local_max_y = local_max_yx = None
    local_min_y = local_min_yx = None
    max_point, min_point = [], []

    for x in range(n):
        y = sig[x]
        if np.isnan(y):
            continue

        if y > next_max_y:
            if looking_for == 1:
                if local_min_yx is None:
                    looking_for = 0
                    continue
                min_point.append((local_min_yx, local_min_y))
            next_min_y = y - min_change
            next_max_y = y + min_change
            looking_for = 0
            local_max_y, local_max_yx = y, x

        if local_max_yx is not None and local_max_y <= y:
            local_max_y, local_max_yx = y, x

        if y < next_min_y:
            if looking_for == 0:
                if local_max_yx is None:
                    looking_for = 1
                    continue
                max_point.append((local_max_yx, local_max_y))
            next_max_y = y + min_change
            next_min_y = y - min_change
            looking_for = 1
            local_min_y, local_min_yx = y, x

        if local_min_yx is not None and local_min_y >= y:
            local_min_y, local_min_yx = y, x

    max_arr = np.array(max_point, dtype=np.float64).reshape(-1, 2)
    min_arr = np.array(min_point, dtype=np.float64).reshape(-1, 2)
    return max_arr, min_arr, min_change


def _clean_peaks_troughs(sig, peaks, troughs):
    """clean_peaks_and_troughs.m: merge peaks+troughs into one time-ordered
    extrema list, drop peaks below zero and troughs above zero (detection
    artifacts), then resolve any two consecutive same-type extrema -- either
    a spurious double-detection (the weaker of the pair is dropped) or a
    genuine missed opposite-type extremum in between (inserted, at the
    sample where the signal peaks/troughs within that span).

    Returns
    -------
    extrema : (n, 3) array of [sample_index, value, kind], sorted by sample
        index; kind is 1 for a peak, -1 for a trough.
    """
    kind = np.concatenate([np.ones(len(peaks)), -np.ones(len(troughs))])
    extrema = np.column_stack([
        np.concatenate([peaks[:, 0], troughs[:, 0]]),
        np.concatenate([peaks[:, 1], troughs[:, 1]]),
        kind,
    ])

    remove_negative_peaks = (extrema[:, 1] < 0) & (extrema[:, 2] == 1)
    remove_positive_troughs = (extrema[:, 1] > 0) & (extrema[:, 2] == -1)
    extrema = extrema[~(remove_negative_peaks | remove_positive_troughs)]
    extrema = extrema[np.argsort(extrema[:, 0], kind='stable')]

    while True:
        same_kind = np.flatnonzero(np.diff(extrema[:, 2]) == 0)
        if same_kind.size == 0:
            break
        i = int(same_kind[0])
        i0, i1 = int(extrema[i, 0]), int(extrema[i + 1, 0])
        seg = sig[i0:i1 + 1]

        if extrema[i, 2] == 1:  # two consecutive peaks
            missed_val = np.min(seg)
            missed_idx = i0 + int(np.argmin(seg))
            missed_kind = -1
            if missed_val > 0:  # no real trough between them -- spurious double peak
                drop = i if extrema[i, 1] < extrema[i + 1, 1] else i + 1
                extrema = np.delete(extrema, drop, axis=0)
                continue
        else:  # two consecutive troughs
            missed_val = np.max(seg)
            missed_idx = i0 + int(np.argmax(seg))
            missed_kind = 1
            if missed_val < 0:  # no real peak between them -- spurious double trough
                drop = i if extrema[i, 1] > extrema[i + 1, 1] else i + 1
                extrema = np.delete(extrema, drop, axis=0)
                continue

        extrema = np.insert(extrema, i + 1, [missed_idx, missed_val, missed_kind], axis=0)

    return extrema


def _interp1_extrap_nan(xp, fp, x):
    """MATLAB interp1 default (linear, no extrapolation): NaN outside
    [xp[0], xp[-1]]."""
    if len(xp) < 2:
        return np.full(len(x), np.nan)
    return np.interp(x, xp, fp, left=np.nan, right=np.nan)


def _calc_peak_trough_params(extrema, t, nan_mask):
    """calc_peak_trough_params (nested in
    calculate_peak_trough_signal_parameters.m): instantaneous frequency and
    power from peak-to-peak / trough-to-trough interpolation.

    Each peak-to-peak (and, independently, trough-to-trough) interval gives
    one frequency estimate (1 / interval duration), assigned at the sample
    midway between the two peaks (avoiding the lag a peak-locked estimate
    would otherwise have); linearly interpolating that across every sample
    of `t`, doing the same for troughs, and averaging the two gives the
    instantaneous frequency trace. Power is the squared amplitude envelope,
    where the envelope at each sample is the mean of the (linearly
    interpolated) peak and trough amplitude traces.
    """
    peaks = extrema[extrema[:, 2] == 1]
    troughs = extrema[extrema[:, 2] == -1]

    peak_idx, trough_idx = peaks[:, 0].astype(int), troughs[:, 0].astype(int)
    peak_t, trough_t = t[peak_idx], t[trough_idx]
    peak_f = 1.0 / np.diff(peak_t)
    trough_f = 1.0 / np.diff(trough_t)

    # midpoint sample between consecutive peaks/troughs, used as the time
    # coordinate for that interval's frequency estimate
    peak_mid_idx = np.round(peak_idx[:-1] + 0.5 * np.diff(peak_idx)).astype(int)
    trough_mid_idx = np.round(trough_idx[:-1] + 0.5 * np.diff(trough_idx)).astype(int)

    peak_f_t = _interp1_extrap_nan(t[peak_mid_idx], peak_f, t)
    trough_f_t = _interp1_extrap_nan(t[trough_mid_idx], trough_f, t)
    # samples outside the first/last interval midpoint are NaN in both traces;
    # nanmean correctly returns NaN there but emits a RuntimeWarning
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', category=RuntimeWarning)
        instantaneous_freq = np.nanmean(np.column_stack([peak_f_t, trough_f_t]), axis=1)

    peak_amp_t = _interp1_extrap_nan(peak_t, peaks[:, 1], t)
    trough_amp_t = _interp1_extrap_nan(trough_t, troughs[:, 1], t)
    peak_amp_t[nan_mask] = np.nan
    trough_amp_t[nan_mask] = np.nan
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', category=RuntimeWarning)
        envelope = np.nanmean(np.column_stack([np.abs(peak_amp_t), np.abs(trough_amp_t)]), axis=1)
    instantaneous_power = envelope ** 2

    instantaneous_freq[nan_mask] = np.nan
    return instantaneous_freq, instantaneous_power


def estimate_instantaneous_frequency_power(theta, t, thresh_pc=PEAK_THRESH_PC):
    """Per-sample instantaneous theta frequency (Hz) and power (uV^2) of the
    band-passed signal `theta`, via the peak-trough interpolation method of
    Dunn et al. 2022 (see module header): local peaks/troughs are detected
    with a hysteresis threshold (`thresh_pc` * median(|theta|)), cleaned so
    they strictly alternate, and the frequency/amplitude of each peak-to-peak
    and trough-to-trough interval is linearly interpolated across every
    sample -- rather than read off an analytic-signal phase.
    """
    nan_mask = np.isnan(theta)
    max_point, min_point, _min_change = _find_min_max(theta, thresh_pc)
    extrema = _clean_peaks_troughs(theta, max_point, min_point)
    return _calc_peak_trough_params(extrema, t, nan_mask)


_BIN_AGG_FUNCS = {'median': np.nanmedian, 'mean': np.nanmean}


def bin_data(data, ts, bins, agg_method=BIN_AGG_METHOD):
    agg_func = _BIN_AGG_FUNCS[agg_method]
    bin_centers = (bins[:-1] + bins[1:])/2
    data_binned = []
    for i in range(len(bins)-1):
        bin_start = bins[i]
        bin_stop = bins[i+1]
        # speed values within the bin
        idx = np.where((ts>=bin_start)&(ts<=bin_stop))[0]
        # nan-aware: instantaneous_freq masks out biologically-impossible
        # (non-positive) samples as NaN -- a bin should fall back to
        # whichever of its samples are still valid rather than being
        # discarded outright over a few masked ones.
        # an all-NaN bin correctly yields NaN, but nanmedian/nanmean warn about it
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', category=RuntimeWarning)
            data_binned.append(agg_func(data[idx]) if len(idx) else np.nan)
    return data_binned, bin_centers


def bin_any(mask, ts, bins):
    """Per bin of `bins` (same [start, stop] inclusive edges as bin_data):
    True if any sample of `mask` with time `ts` (sorted) falls in it."""
    cum = np.concatenate(([0], np.cumsum(mask, dtype=np.int64)))
    lo = np.searchsorted(ts, bins[:-1], side='left')
    hi = np.searchsorted(ts, bins[1:], side='right')
    return (cum[hi] - cum[lo]) > 0


def drop_nan(inst_freq_binned, inst_power_binned, inst_speed_binned, bin_centers):
    idx_nan = np.where(np.isnan(inst_speed_binned))
    inst_freq_binned = np.delete(inst_freq_binned, idx_nan)
    inst_power_binned = np.delete(inst_power_binned, idx_nan)
    inst_speed_binned = np.delete(inst_speed_binned, idx_nan)
    bin_centers = np.delete(bin_centers, idx_nan)

    idx_nan = np.where(np.isnan(inst_power_binned))
    inst_freq_binned = np.delete(inst_freq_binned, idx_nan)
    inst_power_binned = np.delete(inst_power_binned, idx_nan)
    inst_speed_binned = np.delete(inst_speed_binned, idx_nan)
    bin_centers = np.delete(bin_centers, idx_nan)
    assert len(inst_freq_binned) == len(inst_power_binned) == len(inst_speed_binned) == len(bin_centers)
    return inst_freq_binned, inst_power_binned, inst_speed_binned, bin_centers


# %% ==================== ACG theta epochs =========================================

def acg_theta_epochs(fpath, lfp_start_us):
    """Run the ACG script's process_ncs_for_acg on `fpath` (its own loading,
    cleaning and epoch rejection) and return (sorted indices of the 1 s epochs
    it accepts as theta, its per-epoch rows).

    The ACG returns one row per epoch that passed its rejection steps; an epoch
    is theta if `skipped` is False (ED_min reference frequency inside its
    ACG_FREQ_RANGE). Epochs without a row (rejected before the theta test) are
    not theta. Epoch k must start at lfp_start_us + k * EPOCH_SEC (same trace
    start in both scripts); a file where it does not raises ValueError."""
    rows = acg.process_ncs_for_acg(fpath)
    expected_us = lfp_start_us + rows['epoch_index'].to_numpy() * acg.EPOCH_SEC * 1e6
    off_us = np.abs(rows['epoch_start_us'].to_numpy(dtype=float) - expected_us)
    if off_us.size and off_us.max() > 1.0:
        raise ValueError(f'ACG epoch times are off this script\'s time base by up to {off_us.max():.1f} us')
    theta_idx = np.sort(rows.loc[~rows['skipped'], 'epoch_index'].to_numpy(dtype=np.int64))
    return theta_idx, rows


# %% ==================== Per-file / root-directory processing =====================

def process_ncs_session(fpath):
    """Load one .ncs file + its folder's tracking .csv, clean/preprocess the
    LFP (resample -> notch -> detrend -> low-pass -> theta band-pass), and
    return a DataFrame of binned instantaneous theta frequency/power vs.
    running speed for that session, ACG theta epochs only.

    The ACG script labels the file's 1 s epochs (acg_theta_epochs). The
    BINSIZE time bins are laid on the ACG epoch grid (bin b starts at trace
    start + b * BINSIZE and lies in epoch b // (EPOCH_SEC / BINSIZE)), and only
    the bins of theta epochs are kept. TotalPower (PowerRel's denominator) is
    the REL_POWER_BAND power of the theta epochs only.

    With REJECT_SATURATED_BINS, time bins within SATURATION_MARGIN_S of an ADC
    clipped sample are removed (see module header).

    Returns (per-time-bin DataFrame, saturation summary dict, ACG epoch summary
    dict, the ACG's per-epoch rows).
    """
    if FS_LFP != acg.FS_ACG:
        raise ValueError(f'FS_LFP ({FS_LFP}) differs from the ACG FS_ACG ({acg.FS_ACG}): epochs would not line up')
    bins_per_epoch = acg.EPOCH_SEC / BINSIZE
    if not float(bins_per_epoch).is_integer():
        raise ValueError(f'EPOCH_SEC ({acg.EPOCH_SEC}) is not a whole number of BINSIZE ({BINSIZE})')
    bins_per_epoch = int(bins_per_epoch)
    samples_per_epoch = int(round(acg.EPOCH_SEC * FS_LFP))

    # the file's preprocessed copy (LFP_Preprocess.py; made and saved if missing):
    # repaired trace resampled to FS_LFP and notched, plus its raw 32 kHz samples
    # near the ADC limit
    pre = lfp_pre.load_preprocessed(fpath, fs_out=FS_LFP, line_harmonics=LINE_HARMONICS,
                                    notch_q=NOTCH_Q)
    lfp_start_us, ad_bit_volts, input_range_uv = pre.start_us, pre.ad_bit_volts, pre.input_range_uv
    # clipped samples of the raw native-rate trace, found before any filtering
    sat_native = pre.saturated_native(SATURATION_TOL_STEPS)
    lfp = clean_lfp(pre.lfp)
    near_clip = near_clip_mask(sat_native, len(lfp))
    if not REJECT_SATURATED_BINS:
        near_clip = np.zeros(len(lfp), dtype=bool)
    theta = filter_signal(lfp, FS_LFP, BANDPASS_CUTOFF, FILTER_ORDER)
    broadband = filter_signal(lfp, FS_LFP, REL_POWER_BAND, REL_POWER_FILTER_ORDER)

    lfp_ts = lfp_start_us / 1e6 + np.arange(len(theta)) / FS_LFP  # absolute UNIX time (s)

    # 1 s epochs of the 1 kHz trace, as the ACG cuts them (whole epochs only);
    # the ACG's theta epochs among them
    n_epochs_total = len(lfp) // samples_per_epoch
    theta_idx, acg_rows = acg_theta_epochs(fpath, lfp_start_us)
    sample_epoch = np.arange(len(theta)) // samples_per_epoch   # epoch of every sample

    theta = trim_signal(theta, FS_LFP, TRIM_DUR)
    lfp_ts = trim_signal(lfp_ts, FS_LFP, TRIM_DUR)
    near_clip = trim_signal(near_clip, FS_LFP, TRIM_DUR)
    sample_epoch = trim_signal(sample_epoch, FS_LFP, TRIM_DUR)
    # total REL_POWER_BAND power (uV^2) of the ACG theta epochs: by Parseval, the
    # mean square of the band-passed trace equals the integral of its PSD over
    # that band. Samples within SATURATION_MARGIN_S of clipping are left out.
    broadband = trim_signal(broadband, FS_LFP, TRIM_DUR)
    in_power = np.isin(sample_epoch, theta_idx) & ~near_clip
    total_power = np.mean(broadband[in_power] ** 2) if in_power.any() else np.nan

    pos_path = find_position_file(fpath)
    if pos_path is None:
        raise ValueError('No tracking .csv found next to this file.')
    time_us, speed = compute_velocity_from_position(pos_path)
    speed_ts = time_us / 1e6  # absolute UNIX time (s), same clock as lfp_ts

    # restrict speed samples to the (trimmed) LFP epoch's own time window,
    # rather than assuming a fixed tracking frame rate
    in_window = (speed_ts >= lfp_ts.min()) & (speed_ts <= lfp_ts.max())
    inst_speed = speed[in_window]
    speed_ts = speed_ts[in_window]

    inst_freq, inst_power = estimate_instantaneous_frequency_power(theta, lfp_ts, PEAK_THRESH_PC)

    # BINSIZE bins on the ACG epoch grid: bin b = [start + b * BINSIZE,
    # start + (b + 1) * BINSIZE], in epoch b // bins_per_epoch (start = the
    # untrimmed trace's first sample, as the ACG epochs)
    start_s = lfp_start_us / 1e6
    bins = start_s + np.arange(n_epochs_total * bins_per_epoch + 1) * BINSIZE
    is_theta_bin = np.isin(np.arange(len(bins) - 1) // bins_per_epoch, theta_idx)

    inst_speed_binned, _ = bin_data(inst_speed, speed_ts, bins)
    inst_freq_binned, _ = bin_data(inst_freq, lfp_ts, bins)
    inst_power_binned, bin_centers = bin_data(inst_power, lfp_ts, bins)
    bin_sat = bin_any(near_clip, lfp_ts, bins)

    # keep the bins of ACG theta epochs only
    inst_freq_binned = np.asarray(inst_freq_binned)[is_theta_bin]
    inst_power_binned = np.asarray(inst_power_binned)[is_theta_bin]
    inst_speed_binned = np.asarray(inst_speed_binned)[is_theta_bin]
    bin_centers = np.asarray(bin_centers)[is_theta_bin]
    bin_sat = bin_sat[is_theta_bin]

    # remove time bins within SATURATION_MARGIN_S of clipping: NaN here, then
    # dropped by drop_nan with the other NaN bins
    n_valid_before = int((np.isfinite(inst_power_binned) & np.isfinite(inst_speed_binned)).sum())
    inst_freq_binned[bin_sat] = np.nan
    inst_power_binned[bin_sat] = np.nan

    inst_freq_binned, inst_power_binned, inst_speed_binned, bin_centers = drop_nan(
        inst_freq_binned, inst_power_binned, inst_speed_binned, np.asarray(bin_centers))

    n_clipped = int(sat_native.sum())
    sat_info = {
        "InputRange_uV": input_range_uv,
        "n_clipped_samples": n_clipped,
        "pct_samples_clipped": 100 * n_clipped / len(sat_native) if len(sat_native) else np.nan,
        "n_clipped_runs": len(find_runs(sat_native)[0]),
        "pct_time_near_clip": 100 * near_clip.mean() if len(near_clip) else np.nan,
        "n_bins_before": n_valid_before,
        "n_bins_removed_saturation": n_valid_before - len(bin_centers),
        "n_bins_kept": len(bin_centers),
    }

    # ACG epoch of each kept bin (from its centre) and that epoch's ACG freq_est
    bin_epoch = np.floor((bin_centers - start_s) / acg.EPOCH_SEC).astype(np.int64)
    epoch_freq = acg_rows.set_index("epoch_index")["freq"]

    n_tested = len(acg_rows)
    n_nontheta = int(acg_rows["skipped_outofband"].sum())
    is_theta_row = ~acg_rows["skipped"]
    acg_info = {
        "n_epochs_total": n_epochs_total,
        "n_epochs_rejected_before_test": n_epochs_total - n_tested,
        "n_epochs_tested": n_tested,
        "n_epochs_nontheta": n_nontheta,
        "n_epochs_skipped_other": int((acg_rows["skipped"] & ~acg_rows["skipped_outofband"]).sum()),
        "n_epochs_theta": len(theta_idx),
        "n_epochs_theta_moving": int((is_theta_row & (acg_rows["movement"] == "moving")).sum()),
        "n_epochs_theta_immobile": int((is_theta_row & (acg_rows["movement"] == "immobile")).sum()),
        "pct_theta_of_total": 100 * len(theta_idx) / n_epochs_total if n_epochs_total else np.nan,
        "pct_theta_of_tested": 100 * len(theta_idx) / n_tested if n_tested else np.nan,
        "n_bins_theta_epochs": len(theta_idx) * bins_per_epoch,
        "n_bins_kept": len(bin_centers),
        "TotalPower_theta_uV2": total_power,
    }

    return pd.DataFrame({
        "Power": inst_power_binned,
        "Frequency": inst_freq_binned,
        "Speed": inst_speed_binned,
        "Time": bin_centers,
        "TotalPower": total_power,
        "ACGEpoch": bin_epoch,
        "ACGFreq": epoch_freq.reindex(bin_epoch).to_numpy(),
    }), sat_info, acg_info, acg_rows


def process_root_directory(root_dir):
    """Run process_ncs_session on every .ncs file to analyse under `root_dir`,
    and concatenate the per-bin results, tagging each row with a
    session id derived from the file's path (relative to `root_dir`), plus the
    recording folder it came from (channels in the same folder were recorded
    simultaneously) and the animal (first path component).

    With DROP_DUPLICATE_LFP, the files come from NCS_FILE_LIST_CSV (copies
    left out, see Make_NcsFileList.py); the left-out copies are written to
    OUTPUT_DIR. Without it, every .ncs under `root_dir` is used.

    Per-file ACG epoch / bin counts -> OUTPUT_DIR / ACG_ThetaEpochs_summary.xlsx,
    every file's ACG epoch rows -> ACG_EPOCHS_PARQUET."""
    if DROP_DUPLICATE_LFP:
        ncs_files = listed_ncs_files(NCS_FILE_LIST_CSV, under=root_dir)
        dups = listed_copies(NCS_FILE_LIST_CSV, under=root_dir)
        dups['Recording'] = dups['abs_path'].map(
            lambda p: os.path.relpath(os.path.dirname(p), root_dir).replace(os.sep, '/'))
        dups[['Recording', 'file_name', 'copy_of']].to_excel(
            OUTPUT_DIR / 'Dropped_duplicate_ncs.xlsx', index=False)
    else:
        ncs_files = []
        for root, _dirs, files in os.walk(root_dir):
            for fname in files:
                if fname.endswith('.ncs'):
                    ncs_files.append(os.path.join(root, fname))
        ncs_files.sort(key=lambda p: (os.path.dirname(p), natural_key(p)))
        print(f'Found {len(ncs_files)} .ncs files under {root_dir}')

    all_results, sat_rows, acg_summary_rows, acg_epoch_rows = [], [], [], []
    for fpath in ncs_files:
        rel = os.path.relpath(fpath, root_dir)
        ses_id = os.path.splitext(rel)[0].replace(os.sep, '_')
        rel_dir = os.path.dirname(rel)
        try:
            df_session, sat, acg_info, acg_rows = process_ncs_session(fpath)
            df_session['Session'] = ses_id
            df_session['Recording'] = rel_dir.replace(os.sep, '/')
            df_session['Animal'] = rel_dir.split(os.sep)[0]
            if sat['InputRange_uV'] is None:
                sat_msg = 'no -InputRange in header, saturation check skipped'
            else:
                sat_msg = (f'InputRange {sat["InputRange_uV"]:g} uV, '
                           f'{sat["pct_samples_clipped"]:.3f}% samples clipped, '
                           f'{sat["n_bins_removed_saturation"]}/{sat["n_bins_before"]} bins removed '
                           f'within {SATURATION_MARGIN_S:g} s of clipping')
            print(f'  OK: {rel}  [{len(df_session)} bins; ACG: {acg_info["n_epochs_theta"]}/'
                  f'{acg_info["n_epochs_total"]} epochs theta ({acg_info["n_epochs_nontheta"]} non-theta, '
                  f'{acg_info["n_epochs_rejected_before_test"]} rejected before the test); {sat_msg}]')
            all_results.append(df_session)
            file_meta = {'Session': ses_id, 'Animal': rel_dir.split(os.sep)[0],
                         'Recording': rel_dir.replace(os.sep, '/'),
                         'file_name': os.path.basename(fpath)}
            sat_rows.append({**file_meta, **sat})
            acg_summary_rows.append({**file_meta, **acg_info})
            acg_epoch_rows.append(acg_rows.assign(**file_meta))
        except Exception as e:
            print(f'  SKIP: {rel} -- {e}')

    print(f'-> {len(all_results)} files processed\n')
    if not all_results:
        raise ValueError(f'No files processed successfully under {root_dir}')

    acg_df = pd.DataFrame(acg_summary_rows)
    acg_df.to_excel(OUTPUT_DIR / 'ACG_ThetaEpochs_summary.xlsx', index=False)
    n_tot, n_th = acg_df['n_epochs_total'].sum(), acg_df['n_epochs_theta'].sum()
    print(f'ACG theta epochs: {n_th}/{n_tot} 1 s epochs ({100 * n_th / max(n_tot, 1):.1f}%) kept; '
          f'{acg_df["n_epochs_nontheta"].sum()} non-theta and '
          f'{acg_df["n_epochs_rejected_before_test"].sum()} rejected before the ACG theta test dropped; '
          f'{acg_df["n_bins_kept"].sum()} time bins kept')
    epochs_df = pd.concat(acg_epoch_rows, ignore_index=True)
    epochs_df['input_range_uv'] = pd.to_numeric(epochs_df['input_range_uv'], errors='coerce')
    epochs_df['theta'] = ~epochs_df['skipped']
    epochs_df.to_parquet(ACG_EPOCHS_PARQUET, index=False)
    print(f'Saved {len(epochs_df)} ACG epoch rows -> {ACG_EPOCHS_PARQUET}')

    sat_df = pd.DataFrame(sat_rows)
    sat_df.to_excel(OUTPUT_DIR / 'Saturation_summary.xlsx', index=False)
    n_before, n_removed = sat_df['n_bins_before'].sum(), sat_df['n_bins_removed_saturation'].sum()
    print(f'ADC saturation: {int((sat_df["n_clipped_samples"] > 0).sum())}/{len(sat_df)} files contain '
          f'clipped samples; {n_removed}/{n_before} time bins ({100 * n_removed / max(n_before, 1):.2f}%) '
          f'removed within {SATURATION_MARGIN_S:g} s of clipping'
          + ('' if REJECT_SATURATED_BINS else ' [REJECT_SATURATED_BINS = False: nothing removed]'))
    return pd.concat(all_results, ignore_index=True)


def add_normalized_power(df, group="Session"):
    """Add the two normalized theta-power columns (see POWER_MEASURES) to the
    per-time-bin rows; `Power` itself is left in uV^2.

    PowerdB  = 10*log10(Power / B), B = the session's BIN_AGG_METHOD Power over
               time bins with speed in DB_BASELINE_SPEED_CMS. Normalizing per
               session turns each recording's multiplicative gain (electrode
               placement/impedance) into 0 dB at the baseline speed, so
               sessions are compared on change rather than absolute power.
               The median of dB values equals the dB of the median, so the
               later speed-bin aggregation is unaffected by the order.
    PowerRel = 100 * (Power / 2) / TotalPower. Power is the squared peak/trough
               amplitude; a sinusoid of amplitude A has mean square A^2/2,
               so Power/2 is the theta mean square that TotalPower (mean
               square of the REL_POWER_BAND trace) is directly comparable to --
               i.e. the theta-band integral of Fig4a_PSD's normalized PSD.

    Sessions without any baseline-speed bins get NaN PowerdB (and are
    dropped from the dB fits only).

    With a PowerAbsdB column (smoothed rows, smooth_time_bins: dB values
    smoothed as dB), PowerdB = PowerAbsdB - 10*log10(B), so both dB columns
    are the same smoothed values up to a constant per session.
    """
    d = df.copy()
    lo, hi = DB_BASELINE_SPEED_CMS
    in_baseline = (d["Speed"] >= lo) & (d["Speed"] < hi)
    baseline = d[in_baseline].groupby(group)["Power"].agg(BIN_AGG_METHOD)
    d["PowerBaseline"] = d[group].map(baseline)
    with np.errstate(divide='ignore', invalid='ignore'):
        if "PowerAbsdB" in d.columns:
            d["PowerdB"] = d["PowerAbsdB"] - 10 * np.log10(d["PowerBaseline"])
        else:
            d["PowerdB"] = 10 * np.log10(d["Power"] / d["PowerBaseline"])
    d["PowerdB"] = d["PowerdB"].replace([np.inf, -np.inf], np.nan)
    d["PowerRel"] = 100 * (d["Power"] / 2) / d["TotalPower"]

    n_missing = d.loc[d["PowerBaseline"].isna(), group].nunique()
    if n_missing:
        print(f'  {n_missing} sessions have no {lo:g}-{hi:g} cm/s bins -- no dB baseline, '
              f'excluded from the dB fits')
    return d


def save_baseline_coverage(df, group="Session"):
    """Per session: seconds of running in the dB baseline window
    (DB_BASELINE_SPEED_CMS), in the v8 window (2-5 cm/s) for comparison, below
    MIN_SPEED_CMS and in total, plus the baseline power -> dB_baseline_coverage.xlsx."""
    def secs(mask):
        return df[mask].groupby(group).size() * BINSIZE
    lo, hi = DB_BASELINE_SPEED_CMS
    s = df["Speed"]
    cov = pd.DataFrame({
        f"s_{lo:g}_{hi:g}cms (baseline)": secs((s >= lo) & (s < hi)),
        "s_2_5cms (v8 baseline)":          secs((s >= 2) & (s < 5)),
        f"s_below_{MIN_SPEED_CMS:g}cms":   secs(s < MIN_SPEED_CMS),
        "s_total":                         secs(s.notna()),
    }).fillna(0)
    cov["PowerBaseline_uV2"] = df.groupby(group)["PowerBaseline"].first()
    meta = df.drop_duplicates(group).set_index(group)[["Animal", "Recording"]]
    cov = meta.join(cov).reset_index()
    cov.to_excel(OUTPUT_DIR / "dB_baseline_coverage.xlsx", index=False)
    b = cov[f"s_{lo:g}_{hi:g}cms (baseline)"]
    print(f'  dB baseline {lo:g}-{hi:g} cm/s: median {b.median():.0f} s per session '
          f'(min {b.min():.0f} s); v8 2-5 cm/s: median {cov["s_2_5cms (v8 baseline)"].median():.0f} s')
    return cov


# %% ==================== Smoothing of the time bins (every analysis, 17 Dec 2026) ==========
#
# User's choice (17 Dec 2026): every speed-vs-theta analysis of this script --
# the Dunn per-file WLS, PC_bin, PC_cont, the Mobile flag, the dB baseline and
# all figures -- uses the place-cell smoothing of PlaceCell_Main_v22.py
# (_compute_speed_modulation) on the 0.25 s time bins: speed AND every theta
# measure Gaussian-smoothed, sigma SMOOTH_S (pc.SPEED_SMOOTH_S, 0.3 s = 1.2
# bins), with the place-cell NaN-safe smoothing (pc._smooth_1d). The rows are
# ACG theta epochs only, so a file's series has gaps: smoothing is done within
# each unbroken run of consecutive time bins (neighbours <= GAP_TOL_S apart),
# never across a gap.
# Smoothed (SMOOTH_COLUMNS): Speed, Frequency, Power (uV^2) and PowerAbsdB
# (10*log10(Power) of each bin, smoothed as dB values, as PC_bin did); the
# unsmoothed values are kept as <column>_raw, the run of each bin as Run.
# Mobile, PowerdB (= PowerAbsdB - 10*log10(baseline)) and PowerRel are then
# computed from the smoothed values. Before this change only PC_bin / PC_cont
# were smoothed; the Dunn fit used the unsmoothed bins.

# PlaceCell_Main_v22.py (its pipeline is behind __main__) for _smooth_1d and
# the speed-modulation settings
PC_CODE_DIR = r'C:\Runita\NMR\Mole-Rat_PlaceCell\Codes\PlaceCell\Codes\FinalCodes'
PC_MODULE_NAME = 'PlaceCell_Main_v22'
if PC_CODE_DIR not in sys.path:
    sys.path.insert(0, PC_CODE_DIR)
pc = importlib.import_module(PC_MODULE_NAME)

SMOOTH_S = pc.SPEED_SMOOTH_S                   # 0.3 s Gaussian sigma
SMOOTH_SIGMA_BINS = SMOOTH_S / BINSIZE         # sigma in time bins (1.2)
# consecutive time bins further apart than this lie on two sides of a gap (the
# bins are on a BINSIZE grid, so neighbours are exactly BINSIZE apart)
GAP_TOL_S = 1.5 * BINSIZE
#SMOOTH_COLUMNS = ["Speed", "Frequency", "Power", "PowerAbsdB"]
# 19 Dec 2026 (user's choice): theta is NOT smoothed any more -- only speed.
# Dunn, PC_bin, PC_cont and every figure use the unsmoothed Frequency / Power /
# PowerAbsdB of each 0.25 s time bin against the smoothed speed. The figure
# text follows SMOOTH_COLUMNS (smooth_txt, speed_axis_label, theta_axis_label).
# v15 (19 Dec 2026, user's choice): nothing smoothed, speed included
#SMOOTH_COLUMNS = ["Speed"]#, "Frequency", "Power", "PowerAbsdB"]
SMOOTH_COLUMNS = []
THETA_COLUMNS = ("Frequency", "Power", "PowerAbsdB")
# columns recomputed by smooth_time_bins from the (smoothed) base columns
DERIVED_COLUMNS = ["PowerAbsdB", "Run", "Mobile", "PowerBaseline", "PowerdB", "PowerRel"]


def speed_smoothed():
    return "Speed" in SMOOTH_COLUMNS


def theta_smoothed():
    return any(c in SMOOTH_COLUMNS for c in THETA_COLUMNS)


def smooth_txt():
    """Figure / summary text saying what is smoothed (follows SMOOTH_COLUMNS)."""
    parts = [n for n, on in (("speed", speed_smoothed()), ("theta", theta_smoothed())) if on]
    if not parts:
        return "speed and theta unsmoothed (no smoothing of the time bins)"
    txt = f"{' and '.join(parts)} Gaussian-smoothed (sigma {SMOOTH_S:g} s, within unbroken runs of time bins)"
    if not theta_smoothed():
        txt += "; theta frequency and power unsmoothed"
    return txt


def speed_axis_label():
    return ("Smoothed speed" if speed_smoothed() else "Speed") + " (cm s⁻¹)"


def theta_axis_label(ylabel):
    return f"Smoothed {ylabel[0].lower()}{ylabel[1:]}" if theta_smoothed() else ylabel


def speed_word():
    """'smoothed speed' or 'speed' (follows SMOOTH_COLUMNS), for figure text."""
    return "smoothed speed" if "Speed" in SMOOTH_COLUMNS else "speed"


SMOOTH_TXT = smooth_txt()   # kept for scripts that import it; figures call smooth_txt()


def pc_run_index(t):
    """Unbroken-run label of every time bin of one file (`t` sorted, s): a new
    run starts after every gap > GAP_TOL_S."""
    return np.concatenate(([0], np.cumsum(np.diff(t) > GAP_TOL_S)))


def pc_smooth_within_runs(x, runs, sigma=SMOOTH_SIGMA_BINS):
    """Place-cell NaN-safe Gaussian smoothing (pc._smooth_1d) of `x`, done
    separately on every unbroken run, so no value is smoothed across a gap."""
    x = np.asarray(x, dtype=float)
    out = np.full_like(x, np.nan)
    for idx in np.split(np.arange(len(x)), np.flatnonzero(np.diff(runs)) + 1):
        seg = x[idx]
        out[idx] = pc._smooth_1d(seg, np.isfinite(seg), sigma)
    return out


def unsmoothed_time_bins(df):
    """Smoothed time-bin rows (smooth_time_bins output) back to the unsmoothed
    values: every <column> = <column>_raw, the _raw columns and DERIVED_COLUMNS
    dropped. Rows without _raw columns are returned as they are."""
    d = df.copy()
    raw_cols = [c for c in d.columns if c.endswith("_raw")]
    for c in raw_cols:
        d[c[:-len("_raw")]] = d[c]
    return d.drop(columns=raw_cols + [c for c in DERIVED_COLUMNS if c in d.columns])


def smooth_time_bins(df):
    """The per-time-bin rows with SMOOTH_COLUMNS smoothed per file (Session)
    within unbroken runs (see the section header), the unsmoothed values in
    <column>_raw, the run label in Run, and Mobile / PowerdB / PowerRel
    recomputed from the smoothed values (add_normalized_power). Rows sorted by
    Session and Time. Rows already smoothed with the current SMOOTH_COLUMNS
    (their <column>_raw set) are returned unchanged, so every entry point can
    call this; rows smoothed with other columns (e.g. a parquet of the 17 Dec
    2026 run, theta smoothed too) are put back to their unsmoothed values and
    smoothed again (19 Dec 2026: before, any rows with Speed_raw were returned
    unchanged, so such a parquet kept its smoothed theta)."""
    raw_cols = [c for c in df.columns if c.endswith("_raw")]
    if raw_cols:
        if {c[:-len("_raw")] for c in raw_cols} == set(SMOOTH_COLUMNS) and "Run" in df.columns:
            return df
        df = unsmoothed_time_bins(df)
    elif not SMOOTH_COLUMNS and "Run" in df.columns:
        return df          # processed already with nothing smoothed (no _raw columns)
    d = add_absolute_power_db(df).sort_values(["Session", "Time"]).reset_index(drop=True)
    t_all = d["Time"].to_numpy(dtype=float)
    raw = {c: d[c].to_numpy(dtype=float) for c in SMOOTH_COLUMNS}
    smoothed = {c: np.full(len(d), np.nan) for c in SMOOTH_COLUMNS}
    run_id = np.zeros(len(d), dtype=np.int64)
    for _ses, idx in d.groupby("Session", sort=False).indices.items():
        runs = pc_run_index(t_all[idx])
        run_id[idx] = runs
        for c in SMOOTH_COLUMNS:
            smoothed[c][idx] = pc_smooth_within_runs(raw[c][idx], runs)
    for c in SMOOTH_COLUMNS:
        d[f"{c}_raw"] = raw[c]
        d[c] = smoothed[c]
    d["Run"] = run_id
    d["Mobile"] = d["Speed"] >= MIN_SPEED_CMS
    return add_normalized_power(d)


# %% ==================== Speed vs. theta: Dunn et al. 2022 Fig. 3 method (per-file WLS) ==========
#
# v13: the line through the bin medians is fitted by weighted least squares
# (wls_linregress, weights = epochs per speed bin), not the paper's unweighted
# OLS described below; everything else in this section is as described.
#
# v12 (12 Dec 2026): the only speed-vs-theta analysis of this script. Everything
# above (LFP repair/cleaning, theta band-pass, peak-trough frequency/power, ACG
# theta-epoch selection, saturation rejection, tracking speed) is v11's,
# unchanged.
#
# What Dunn et al. 2022 (Nat Commun 13:5905) did, per channel and session (their
# Fig. 3c,d,i,j legend, Fig. 3f,l and Supp. Fig. 4; code:
# https://github.com/slsdunn/theta-paper-code,
# Paper-figure-plotting/figure3_peak_trough_examples.m, supfigure2_depth_profiles.m):
#   * data points: median theta frequency / power of every 250 ms epoch (here the
#     BINSIZE = 0.25 s time bins, already medians of the peak-trough values);
#   * epochs while moving are in the fit (black); slower epochs are drawn gray and
#     left out; speeds above the session's 90th percentile are left out;
#   * the epochs are grouped in 5 cm/s speed bins (here 4 cm/s, see below), drawn as box plots: median,
#     interquartile range, whiskers 9th-91st percentile;
#   * an ordinary least-squares line is fitted to the bin medians (median
#     frequency or power against the median speed of each bin); its slope beta1,
#     R^2 and p are printed on the panel. The printed p values are those of a
#     straight line through the n bin medians (checked: p follows from R^2 with
#     n = 9 bins in all four of their panels);
#   * power is in dB, 10*log10 of the instantaneous power; here 10*log10(Power),
#     Power in uV^2, i.e. dB re 1 uV^2. Its slope equals that of v11's PowerdB
#     (dB re the baseline), which differs only by a constant per file;
#   * a channel is significant if p < 0.05 / the number of channels recorded
#     together (their 0.05/32 = 0.0016); here p < DUNN_ALPHA / k, k = the files of
#     the recording folder fitted for that measure;
#   * across channels and sessions the slopes are only described (mean +/- SD of
#     beta1, significant channels as filled markers); no group-level test.
#
# Departures from the paper (user's choices, 12 Dec 2026):
#   * moving = speed >= DUNN_MIN_SPEED_CMS (4 cm/s, v11's mobility cut), not
#     > 10 cm/s. Mole-rats run slower: with > 10 cm/s and the 90th percentile of all
#     speeds, 144 of the 219 files had fewer than 3 speed bins;
#   * the 90th-percentile cut is taken over each file's moving speeds (v12/v13);
#     v14 (15 Dec 2026) has no upper cut: every moving epoch is in the fit
#     (DUNN_SPEED_UPPER_PCTILE = None), but moving bins with < DUNN_MIN_BIN_FRAC
#     (0.2 %) of the file's moving epochs are dropped (the PC_bin rule; v14);
#   * 4 cm/s bins, not the paper's 5 cm/s (v14, 15 Dec 2026; v12/v13: 5 cm/s);
#   * the bins start at the mobility cut ([4, 8), [8, 12), ... cm/s), as the
#     paper's bins start at its 10 cm/s cut; all immobile epochs (< 4 cm/s) form
#     one gray box, [0, 4) cm/s;
#   * the data are ACG theta epochs only (v11 preprocessing); the paper used every
#     epoch.

DUNN_DIR = OUTPUT_DIR / 'DunnFig3'
DUNN_MIN_SPEED_CMS = MIN_SPEED_CMS     # epochs at or above this speed are "moving" (in the fit)
DUNN_SPEED_BIN_WIDTH_CMS = 4.0         # 4 cm/s speed bins (v14; the paper and v12/v13: 5 cm/s)
# Upper speed cut, per file, as a percentile of its moving speeds; faster epochs
# are left out. None = no upper cut, every moving epoch is in the fit (v14,
# 15 Dec 2026; the paper and v12/v13: 90.0).
DUNN_SPEED_UPPER_PCTILE = None
# Sparse moving speed bins are left out of the fit: a bin is kept only if it
# holds >= this fraction of the file's moving epochs (those with a value of the
# measure). The PC_bin rule (pc.SPEED_MIN_BIN_FRAC, 0.2 %; checked equal below,
# where pc is imported); v14, 15 Dec 2026 -- v12/v13 kept every bin.
DUNN_MIN_BIN_FRAC = 0.002
DUNN_MIN_FIT_BINS = 3                  # fewer moving speed bins (after the sparse-bin rule): file not fitted
DUNN_ALPHA = 0.05                      # Bonferroni-split over the k fitted files of a recording
DUNN_WHISKER_PCTILES = (9.0, 91.0)     # box-plot whiskers, as in the paper
# (column, panel title, y-axis label, slope unit)
DUNN_MEASURES = [
    ("Frequency", "Theta frequency", "Frequency (Hz)", "Hz"),
    ("PowerAbsdB", "Theta power (dB)", "Power (dB re 1 µV²)", "dB"),
]
DUNN_IMMOBILE_COLOR = '#BDBDBD'        # epochs < DUNN_MIN_SPEED_CMS (not in the fit)
DUNN_IMMOBILE_BOX_COLOR = '#6E6E6E'
DUNN_BOX_COLOR = '#E69F00'             # the paper's ferret orange
DUNN_SPARSE_COLOR = '#56B4E9'          # moving bins (box + epochs) dropped by DUNN_MIN_BIN_FRAC
DUNN_FIT_COLOR = '#E6195A'             # the paper's pink regression line (per-file figures: not significant)
DUNN_FIT_SIG_COLOR = '#1B9E3E'         # per-file figures: line of a significant fit (p < alpha / k; v14)


def fit_line_color(significant):
    """Per-file figures: green line if the fit is significant, else the pink-red one."""
    return DUNN_FIT_SIG_COLOR if bool(significant) else DUNN_FIT_COLOR
DUNN_EPOCH_SIZE = 6                    # marker area (pt^2) of one 0.25 s epoch
DUNN_EPOCH_ALPHA = 0.5
# y-axis of the per-file panels: this percentile range of the epochs (plus every
# box and the fit line), so a few extreme epochs can't flatten the plot; the
# number of epochs outside the axis is given in the figure note
DUNN_YLIM_PCTILE = (0.5, 99.5)
# (class, colour) of a fitted file by the sign of beta1 and its significance
DUNN_SIGN_CLASSES = [
    ("Positive, significant", "#c43c3b"),
    ("Positive, n.s.",        "#f2b0ae"),
    ("Negative, n.s.",        "#9ec5f4"),
    ("Negative, significant", "#1c5cab"),
]


def _darker(color, factor=0.6):
    """`color` with its RGB scaled by `factor`."""
    import matplotlib.colors as mcolors
    return tuple(c * factor for c in mcolors.to_rgb(color))


def _axes_y_below(fig, ax, artist=None, pad=0.03):
    """y (in `ax` axes coords) just below `artist` -- or, if None, below
    everything already drawn on `ax` (tick labels, xlabel) -- so the next
    element placed there can't overlap it."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    bb = artist.get_window_extent(renderer) if artist is not None else ax.get_tightbbox(renderer)
    return ax.transAxes.inverted().transform((0, bb.y0))[1] - pad


def add_details_below(fig, ax, text, legend_handles=None, legend_ncol=3, fontsize=9):
    """Put the legend (optional) and then the stats `text` underneath the
    axes, stacked so neither overlaps the data, the axis labels or each
    other. Save with bbox_inches='tight' so they're kept in the image."""
    anchor = None
    if legend_handles:
        anchor = ax.legend(handles=legend_handles, loc='upper center',
                           bbox_to_anchor=(0.5, _axes_y_below(fig, ax)),
                           ncol=legend_ncol, fontsize=fontsize, frameon=False)
    ax.text(0.5, _axes_y_below(fig, ax, anchor), text, transform=ax.transAxes,
            ha='center', va='top', fontsize=fontsize, linespacing=1.4)


def add_absolute_power_db(df):
    """Add PowerAbsdB = 10*log10(Power), Power in uV^2 (dB re 1 uV^2), the
    paper's power scale; non-positive Power gives NaN."""
    d = df.copy()
    with np.errstate(divide='ignore', invalid='ignore'):
        d["PowerAbsdB"] = 10 * np.log10(d["Power"].where(d["Power"] > 0))
    return d


def dunn_speed_bin(speed):
    """Index of the DUNN_SPEED_BIN_WIDTH_CMS speed bin, counted from
    DUNN_MIN_SPEED_CMS: 0 = [4, 8), 1 = [8, 12), ... cm/s; every speed below
    the mobility cut is -1 (the one gray immobile box, [0, 4) cm/s)."""
    k = np.floor((np.asarray(speed, dtype=float) - DUNN_MIN_SPEED_CMS) / DUNN_SPEED_BIN_WIDTH_CMS)
    return np.where(k < 0, -1, k).astype(int)


def dunn_bin_edges(k):
    """(low, high) edge in cm/s of speed bin `k` of dunn_speed_bin."""
    if k < 0:
        return 0.0, float(DUNN_MIN_SPEED_CMS)
    lo = DUNN_MIN_SPEED_CMS + k * DUNN_SPEED_BIN_WIDTH_CMS
    return float(lo), float(lo + DUNN_SPEED_BIN_WIDTH_CMS)


def dunn_split_file(g):
    """One file's time-bin rows -> (rows in the fit, immobile rows, moving rows
    above the speed cut, the speed cut). In the fit: speed >= DUNN_MIN_SPEED_CMS
    and <= the file's DUNN_SPEED_UPPER_PCTILE percentile of its moving speeds.
    With DUNN_SPEED_UPPER_PCTILE None there is no upper cut: every moving row
    is in the fit, none is above, and the "cut" is the fastest moving speed."""
    g = g.dropna(subset=["Speed"])
    moving = g["Speed"] >= DUNN_MIN_SPEED_CMS
    mob = g[moving]
    if not len(mob):
        return mob, g[~moving], mob, np.nan
    pct = 100.0 if DUNN_SPEED_UPPER_PCTILE is None else DUNN_SPEED_UPPER_PCTILE
    cut = float(np.percentile(mob["Speed"], pct))
    keep = mob["Speed"] <= cut
    return mob[keep], g[~moving], mob[~keep], cut


def dunn_upper_cut_text(fast="dropped"):
    """How the upper speed cut is described in figure notes and summaries."""
    if DUNN_SPEED_UPPER_PCTILE is None:
        return "no upper speed cut"
    return (f"epochs above the file's {DUNN_SPEED_UPPER_PCTILE:g}th percentile of moving "
            f"speed {fast}")


_DUNN_BIN_COLUMNS = ["bin", "bin_lo_cms", "bin_hi_cms", "n_epochs", "median_speed",
                     "median", "p25", "p75", "whisker_lo", "whisker_hi"]


def dunn_bin_table(rows, col):
    """Per speed bin of one file's `rows`: number of epochs, median speed, and
    the median, quartiles and DUNN_WHISKER_PCTILES percentiles of `col`."""
    d = rows.dropna(subset=["Speed", col])
    out = []
    for k, gb in d.groupby(dunn_speed_bin(d["Speed"])):
        v = gb[col].to_numpy(dtype=float)
        lo, hi = dunn_bin_edges(k)
        w_lo, q25, q50, q75, w_hi = np.percentile(
            v, [DUNN_WHISKER_PCTILES[0], 25, 50, 75, DUNN_WHISKER_PCTILES[1]])
        out.append({"bin": int(k), "bin_lo_cms": lo, "bin_hi_cms": hi, "n_epochs": len(v),
                    "median_speed": float(np.median(gb["Speed"])), "median": q50,
                    "p25": q25, "p75": q75, "whisker_lo": w_lo, "whisker_hi": w_hi})
    return pd.DataFrame(out, columns=_DUNN_BIN_COLUMNS)


def wls_linregress(x, y, w=None):
    """Least-squares line y = beta0 + beta1 * x, weighted by `w` (v13, 14 Dec
    2026). Every regression line of this script is fitted here.

    With weights (weighted least squares, WLS):
        x_w   = sum(w x) / sum(w)              y_w = sum(w y) / sum(w)
        beta1 = sum(w (y - y_w)(x - x_w)) / sum(w (x - x_w)^2)
        beta0 = y_w - beta1 * x_w
    With w = None every point has weight 1 and these are the ordinary
    least-squares formulas: beta1 = sum((y - ybar)(x - xbar)) / sum((x - xbar)^2),
    beta0 = ybar - beta1 * xbar.

    R^2 = 1 - SS_res / SS_tot (both weighted) = weighted Pearson r^2.
    SE(beta1) = sqrt(s^2 / sum(w (x - x_w)^2)), s^2 = sum(w e^2) / (n - 2),
    e = y - beta0 - beta1 x; p = two-sided t-test of beta1 = 0 on n - 2 df
    (n = number of points, not sum(w)). Weights act as relative precisions:
    multiplying all of them by a constant changes nothing.

    Returns a dict slope, intercept, slope_se, rvalue, r2, pvalue, n; all NaN
    (n kept) if n < 3 or x has no spread."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    w = np.ones_like(x) if w is None else np.asarray(w, dtype=float)
    n = len(x)
    out = {"slope": np.nan, "intercept": np.nan, "slope_se": np.nan, "rvalue": np.nan,
           "r2": np.nan, "pvalue": np.nan, "n": n}
    if n < 3 or w.sum() <= 0:
        return out
    x_w = np.sum(w * x) / np.sum(w)
    y_w = np.sum(w * y) / np.sum(w)
    dx, dy = x - x_w, y - y_w
    s_xx = np.sum(w * dx * dx)
    s_yy = np.sum(w * dy * dy)
    s_xy = np.sum(w * dx * dy)
    if s_xx <= 0:
        return out
    beta1 = s_xy / s_xx
    beta0 = y_w - beta1 * x_w
    resid = y - (beta0 + beta1 * x)
    ss_res = np.sum(w * resid * resid)
    r = float(np.clip(s_xy / np.sqrt(s_xx * s_yy), -1.0, 1.0)) if s_yy > 0 else 0.0
    dof = n - 2
    se = np.sqrt(ss_res / dof / s_xx)
    if se > 0:
        p = float(2.0 * t_dist.sf(abs(beta1 / se), dof))
    else:
        p = 0.0 if beta1 != 0 else 1.0
    out.update(slope=float(beta1), intercept=float(beta0), slope_se=float(se), rvalue=r,
               r2=1.0 - ss_res / s_yy if s_yy > 0 else 0.0, pvalue=p)
    return out


def dunn_mark_sparse_bins(b_fit):
    """`b_fit` (dunn_bin_table of a file's moving epochs) with frac_epochs =
    each bin's share of the file's moving epochs and in_fit = frac_epochs >=
    DUNN_MIN_BIN_FRAC (the PC_bin sparse-bin rule)."""
    b = b_fit.copy()
    total = b["n_epochs"].sum()
    b["frac_epochs"] = b["n_epochs"] / total if total > 0 else np.nan
    b["in_fit"] = b["frac_epochs"] >= DUNN_MIN_BIN_FRAC
    return b


def dunn_fit(bins):
    """Weighted least-squares line (wls_linregress) of the bin medians on the
    bins' median speeds (moving bins only), weights = epochs per bin
    (n_epochs), so a sparse speed bin has less influence on the line than a
    full one (v13; v12 was unweighted OLS, as the paper). Bins with in_fit
    False (fewer than DUNN_MIN_BIN_FRAC of the moving epochs, v14) are left
    out. NaN if fewer than DUNN_MIN_FIT_BINS bins."""
    b = bins[(bins["bin"] >= 0) & bins["in_fit"].astype(bool)]
    res = {"n_bins": len(b), "beta1": np.nan, "beta1_se": np.nan, "intercept": np.nan,
           "r2": np.nan, "pvalue": np.nan}
    if len(b) >= DUNN_MIN_FIT_BINS and b["median_speed"].nunique() > 1:
        lr = wls_linregress(b["median_speed"], b["median"], b["n_epochs"])
        res.update(beta1=lr["slope"], beta1_se=lr["slope_se"], intercept=lr["intercept"],
                   r2=lr["r2"], pvalue=lr["pvalue"])
    return res


def dunn_class(beta1, significant):
    """DUNN_SIGN_CLASSES class of one fit ('Not fitted' if beta1 is NaN)."""
    if not np.isfinite(beta1):
        return "Not fitted"
    sign = "Positive" if beta1 > 0 else "Negative"
    return f"{sign}, {'significant' if significant else 'n.s.'}"


def dunn_per_file(df):
    """Speed-bin tables and OLS fits of every file (Session) for every
    DUNN_MEASURES measure. `df` needs Session, Recording, Animal, Speed and the
    measure columns (add_absolute_power_db for PowerAbsdB).

    Returns (fits: one row per file and measure, bins: one row per file,
    measure and speed bin, immobile bin included with in_fit False; a moving
    bin has in_fit False if dropped by the sparse-bin rule, sparse True)."""
    fit_rows, bin_parts = [], []
    for ses, g in df.groupby("Session", sort=True):
        fit, imm, above, cut = dunn_split_file(g)
        meta = {"Session": ses, "Recording": g["Recording"].iloc[0], "Animal": g["Animal"].iloc[0]}
        for col, *_rest in DUNN_MEASURES:
            b_mov = dunn_mark_sparse_bins(dunn_bin_table(fit, col)).assign(sparse=lambda b: ~b["in_fit"])
            b_imm = dunn_bin_table(imm, col).assign(in_fit=False, sparse=False, frac_epochs=np.nan)
            res = dunn_fit(b_mov)
            b_kept = b_mov[b_mov["in_fit"]]
            b_sparse = b_mov[b_mov["sparse"]]
            fit_rows.append({
                **meta, "measure": col, **res,
                "n_epochs_fit": int(b_kept["n_epochs"].sum()),
                "n_bins_sparse_dropped": len(b_sparse),
                "n_epochs_sparse_dropped": int(b_sparse["n_epochs"].sum()),
                "n_epochs_immobile": int(imm[col].notna().sum()),
                "n_epochs_above_cut": int(above[col].notna().sum()),
                "speed_cut_cms": cut,
                "fit_speed_min_cms": b_kept["median_speed"].min() if len(b_kept) else np.nan,
                "fit_speed_max_cms": b_kept["median_speed"].max() if len(b_kept) else np.nan,
            })
            bin_parts.append(pd.concat([b_imm, b_mov], ignore_index=True).assign(**meta, measure=col))
    fits = pd.DataFrame(fit_rows)
    bins = pd.concat(bin_parts, ignore_index=True)
    bins = bins[["Animal", "Recording", "Session", "measure", "in_fit", "sparse"] + _DUNN_BIN_COLUMNS
                + ["frac_epochs"]]

    # Bonferroni over the files of each recording fitted for the measure (the
    # paper's 0.05 / number of channels recorded together)
    fitted = fits["beta1"].notna()
    fits["k_files"] = fitted.groupby([fits["Recording"], fits["measure"]]).transform("sum").astype(int)
    fits["alpha"] = np.where(fits["k_files"] > 0, DUNN_ALPHA / fits["k_files"].clip(lower=1), np.nan)
    fits["significant"] = fitted & (fits["pvalue"] < fits["alpha"])
    fits["class"] = [dunn_class(b, s) for b, s in zip(fits["beta1"], fits["significant"])]
    return fits, bins


def dunn_summary(fits):
    """Per measure, overall ('All') and per animal: files analysed / fitted,
    beta1 mean +/- SD (the paper's summary), median, and the number of files
    in each sign / significance class. Percentages are of the fitted files."""
    rows = []
    for col, *_rest in DUNN_MEASURES:
        f = fits[fits["measure"] == col]
        for a in ["All", *ordered_animals(f["Animal"])]:
            fa = f if a == "All" else f[f["Animal"] == a]
            ok = fa[fa["beta1"].notna()]
            n_ok = len(ok)
            row = {"measure": col, "Animal": a, "n_files": len(fa), "n_fitted": n_ok,
                   "n_not_fitted": len(fa) - n_ok,
                   "beta1_mean": ok["beta1"].mean(),
                   "beta1_sd": ok["beta1"].std(ddof=1) if n_ok >= 2 else np.nan,
                   "beta1_median": ok["beta1"].median(),
                   "r2_median": ok["r2"].median(),
                   "n_bins_median": ok["n_bins"].median()}
            for cls, _color in DUNN_SIGN_CLASSES:
                n = int((ok["class"] == cls).sum())
                row[f"n_{cls}"] = n
                row[f"pct_{cls}"] = 100 * n / n_ok if n_ok else np.nan
            rows.append(row)
    return pd.DataFrame(rows)


def _fmt_e(x):
    """The paper's number format on the panels, e.g. 1.2e-02."""
    return f"{x:.1e}" if np.isfinite(x) else "n/a"


def plot_dunn_file(g, bins, fits, out_path=None, suptitle=None):
    """(out_path None: returned as a figure, not saved; suptitle None: the
    file's animal, recording and name.)
    Dunn et al. Fig. 3c,d (i,j) figure of one file, one panel per
    DUNN_MEASURES measure: every 0.25 s epoch (black: in the fit; blue: in a
    moving bin dropped by the sparse-bin rule; gray: immobile, not in the fit),
    box plots per speed bin (median, IQR, whiskers 9th-91st percentile; blue:
    dropped sparse bin; gray: immobile bin), the WLS line through the kept bin
    medians (green if significant, else pink-red) and beta1, R^2, p as on the
    paper's panels.
    `g`: the file's time-bin rows; `bins` / `fits`: its rows of dunn_per_file."""
    fit_r, imm_r, above_r, cut = dunn_split_file(g)
    n = len(DUNN_MEASURES)
    fig, axes = plt.subplots(1, n, figsize=(4.8 * n, 4.4))
    axes = np.atleast_1d(axes)
    x_max = max(np.nanmax([cut, DUNN_MIN_SPEED_CMS]), bins["bin_hi_cms"].max() if len(bins) else 0)
    outside, sparse_txt = [], []
    for ax, (col, title, ylabel, unit) in zip(axes, DUNN_MEASURES):
        f = fits[fits["measure"] == col].iloc[0]
        b = bins[bins["measure"] == col].sort_values("bin")
        yi = imm_r[["Speed", col]].dropna()
        yf = fit_r[["Speed", col]].dropna()
        in_sparse = np.isin(dunn_speed_bin(yf["Speed"]), b.loc[b["sparse"], "bin"].to_numpy())
        ys_ = yf[in_sparse]
        yf = yf[~in_sparse]
        sparse_txt.append(f"{title} {len(ys_)} in {int(b['sparse'].sum())} bin(s)")
        ax.scatter(yi["Speed"], yi[col], s=DUNN_EPOCH_SIZE, color=DUNN_IMMOBILE_COLOR, linewidths=0,
                   alpha=DUNN_EPOCH_ALPHA, rasterized=True, zorder=1)
        ax.scatter(yf["Speed"], yf[col], s=DUNN_EPOCH_SIZE, color='black', linewidths=0,
                   alpha=DUNN_EPOCH_ALPHA, rasterized=True, zorder=2)
        ax.scatter(ys_["Speed"], ys_[col], s=DUNN_EPOCH_SIZE, color=DUNN_SPARSE_COLOR, linewidths=0,
                   alpha=DUNN_EPOCH_ALPHA, rasterized=True, zorder=2)
        if len(b):
            stats = [{"med": r.median, "q1": r.p25, "q3": r.p75, "whislo": r.whisker_lo,
                      "whishi": r.whisker_hi, "fliers": []} for r in b.itertuples()]
            pos = ((b["bin_lo_cms"] + b["bin_hi_cms"]) / 2).to_numpy()
            widths = (0.6 * (b["bin_hi_cms"] - b["bin_lo_cms"])).to_numpy()
            bp = ax.bxp(stats, positions=pos, widths=widths, showfliers=False, manage_ticks=False)
            for i, (in_fit, sparse) in enumerate(zip(b["in_fit"].to_numpy(), b["sparse"].to_numpy())):
                c = DUNN_BOX_COLOR if in_fit else (DUNN_SPARSE_COLOR if sparse else DUNN_IMMOBILE_BOX_COLOR)
                for art in (bp["boxes"][i], bp["medians"][i], *bp["whiskers"][2 * i:2 * i + 2],
                            *bp["caps"][2 * i:2 * i + 2]):
                    art.set_color(c)
                    art.set_linewidth(1.3)
                    art.set_zorder(3)
        fitted = np.isfinite(f["beta1"])
        y_extra = []
        if fitted:
            xs = np.array([f["fit_speed_min_cms"], f["fit_speed_max_cms"]])
            ys = f["intercept"] + f["beta1"] * xs
            ax.plot(xs, ys, color=fit_line_color(f["significant"]), linewidth=2.5, zorder=4,
                    solid_capstyle='round')
            y_extra = list(ys)
            star = "  *" if f["significant"] else ""
            ax.set_title(f"{title}\nβ₁ = {_fmt_e(f['beta1'])},  R² = {f['r2']:.2f},  "
                         f"p = {_fmt_e(f['pvalue'])}{star}", fontsize=10)
        else:
            ax.set_title(f"{title}\nnot fitted ({int(f['n_bins'])} moving speed bin(s) "
                         f"< {DUNN_MIN_FIT_BINS})", fontsize=10)
        ax.axvline(DUNN_MIN_SPEED_CMS, color='#707070', linestyle=':', linewidth=1, zorder=0)
        # y-axis: DUNN_YLIM_PCTILE of the epochs, widened to every box and the line
        vals = pd.concat([yi[col], yf[col], ys_[col]]).to_numpy(dtype=float)
        if len(vals):
            lo, hi = np.percentile(vals, DUNN_YLIM_PCTILE)
            if len(b):
                lo = min(lo, b["whisker_lo"].min())
                hi = max(hi, b["whisker_hi"].max())
            if y_extra:
                lo, hi = min(lo, *y_extra), max(hi, *y_extra)
            pad = 0.05 * (hi - lo) if hi > lo else 1.0
            ax.set_ylim(lo - pad, hi + pad)
            outside.append(f"{title} {int(((vals < lo - pad) | (vals > hi + pad)).sum())}")
        ax.set_xlim(0, x_max + 1)
        ax.set_xlabel(speed_axis_label(), fontsize=11)
        ax.set_ylabel(theta_axis_label(ylabel), fontsize=11)
        ax.spines[['top', 'right']].set_visible(False)

    f0 = fits.iloc[0]
    ses = f0["Session"]
    k_txt = (f"p < {DUNN_ALPHA:g}/k = {f0['alpha']:.3g} (k = {int(f0['k_files'])} fitted file(s) of the "
             f"recording)" if np.isfinite(f0["alpha"]) else "no fitted file in the recording")
    if DUNN_SPEED_UPPER_PCTILE is None:
        fit_txt = (f"Black: moving 0.25 s epochs (≥ {DUNN_MIN_SPEED_CMS:g} cm/s, all speeds; "
                   f"fastest {cut:.1f} cm/s), in the fit.  Gray: {len(imm_r)} epochs "
                   f"< {DUNN_MIN_SPEED_CMS:g} cm/s, not in the fit.")
    else:
        fit_txt = (f"Black: moving 0.25 s epochs (≥ {DUNN_MIN_SPEED_CMS:g} cm/s and ≤ {cut:.1f} cm/s, "
                   f"the file's {DUNN_SPEED_UPPER_PCTILE:g}th percentile of moving speed), in the fit.  Gray: "
                   f"{len(imm_r)} epochs < {DUNN_MIN_SPEED_CMS:g} cm/s, not in the fit.  {len(above_r)} faster "
                   f"epochs not used or shown.")
    fit_txt += (f"  Blue: epochs in sparse bins (< {100 * DUNN_MIN_BIN_FRAC:g}% of the moving epochs), "
                f"not in the fit: {', '.join(sparse_txt)}.")
    note = "\n".join([
        f"0.25 s ACG theta epochs, {smooth_txt()}.",
        fit_txt,
        f"Boxes: {DUNN_SPEED_BIN_WIDTH_CMS:g} cm/s speed bins from {DUNN_MIN_SPEED_CMS:g} cm/s (gray: all epochs "
        f"< {DUNN_MIN_SPEED_CMS:g} cm/s; blue: sparse, dropped); median, IQR, whiskers {DUNN_WHISKER_PCTILES[0]:g}th–"
        f"{DUNN_WHISKER_PCTILES[1]:g}th percentile.  Line: weighted least-squares fit through the kept bin medians "
        f"(vs the bins' median speed; weights = epochs per bin), Dunn et al. 2022 Fig. 3 with WLS.",
        f"* and green line: significant, {k_txt}; red line: not significant.  "
        f"Epochs outside the y-axis: {', '.join(outside)}.",
    ])
    fig.suptitle(suptitle if suptitle is not None else f"{f0['Animal']}  —  {f0['Recording']}  —  {ses}",
                 fontsize=10, y=1.02)
    fig.tight_layout()
    fig.text(0.5, -0.01, note, ha='center', va='top', fontsize=7.5, linespacing=1.4)
    if out_path is None:
        return fig
    fig.savefig(out_path, dpi=150, bbox_inches='tight', pad_inches=0.15)
    plt.close(fig)


def dunn_summary_lines(summary):
    """Text summary (also printed) of dunn_summary."""
    lines = [f"Dunn et al. 2022 Fig. 3 method, per .ncs file: WLS (weights = epochs per bin) through the medians of "
             f"{DUNN_SPEED_BIN_WIDTH_CMS:g} cm/s speed bins of the moving 0.25 s epochs, {smooth_txt()} "
             f"(>= {DUNN_MIN_SPEED_CMS:g} cm/s; {dunn_upper_cut_text()}; bins with < "
             f"{100 * DUNN_MIN_BIN_FRAC:g}% of the file's moving epochs dropped); "
             f"significant if p < {DUNN_ALPHA:g}/k; >= {DUNN_MIN_FIT_BINS} bins to fit."]
    for col, title, _ylabel, unit in DUNN_MEASURES:
        lines.append(f"\n{title} [{col}] vs speed (beta1 in {unit} per cm/s):")
        for _, r in summary[summary["measure"] == col].iterrows():
            name = "All files" if r["Animal"] == "All" else r["Animal"]
            lines.append(
                f"  {name}: beta1 = {r['beta1_mean']:.4g} +/- {r['beta1_sd']:.4g} (mean +/- SD), "
                f"median {r['beta1_median']:.4g}; {int(r['n_fitted'])}/{int(r['n_files'])} files fitted "
                f"(median {r['n_bins_median']:.0f} bins, median R^2 {r['r2_median']:.2f}); "
                f"positive sig {int(r['n_Positive, significant'])} ({r['pct_Positive, significant']:.1f}%), "
                f"positive n.s. {int(r['n_Positive, n.s.'])}, negative n.s. {int(r['n_Negative, n.s.'])}, "
                f"negative sig {int(r['n_Negative, significant'])} ({r['pct_Negative, significant']:.1f}%)")
    return lines


def run_dunn_speed_theta(df, out_dir=None, plot_files=True, summary_dir=None):
    """The v12 speed-vs-theta analysis (see the section header): per-file fits,
    summary, one Fig. 3-style figure per file, and the summary figures over
    all files (run_dunn_summary_figures).

    `df`: the per-time-bin rows (process_root_directory output or the saved
    parquet). Output -> `out_dir` (default DUNN_DIR):
      DunnFig3_fits.xlsx         one sheet per measure (per-file beta1, R^2, p, ...)
                                 + 'summary' (mean +/- SD, class counts)
      DunnFig3_speed_bins.xlsx   every file's speed bins (median, IQR, whiskers)
      DunnFig3_summary.txt
      PerFile/<file>.png         one Fig. 3c,d-style figure per file
    and the summary figures -> `summary_dir` (default SUMMARY_DIR = OUTPUT_DIR).
    Returns (fits, bins, summary)."""
    out_dir = Path(out_dir) if out_dir is not None else DUNN_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    d = smooth_time_bins(df)      # SMOOTH_COLUMNS smoothed (no-op if already so)
    fits, bins = dunn_per_file(d)
    summary = dunn_summary(fits)

    cols = ["Animal", "Recording", "Session", "beta1", "beta1_se", "intercept", "r2", "pvalue",
            "n_bins", "k_files", "alpha", "significant", "class", "n_epochs_fit", "n_bins_sparse_dropped",
            "n_epochs_sparse_dropped", "n_epochs_immobile", "n_epochs_above_cut", "speed_cut_cms",
            "fit_speed_min_cms", "fit_speed_max_cms"]
    with pd.ExcelWriter(out_dir / "DunnFig3_fits.xlsx") as xw:
        for col, *_rest in DUNN_MEASURES:
            (fits.loc[fits["measure"] == col, cols].rename(columns={"Session": "File"})
                 .to_excel(xw, sheet_name=col, index=False))
        summary.to_excel(xw, sheet_name="summary", index=False)
    bins.rename(columns={"Session": "File"}).to_excel(out_dir / "DunnFig3_speed_bins.xlsx", index=False)

    lines = dunn_summary_lines(summary)
    with open(out_dir / "DunnFig3_summary.txt", "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    for line in lines:
        print(line)

    run_dunn_summary_figures(d, fits, summary_dir)

    if plot_files:      # Dunn section only; the full per-file figures: run_per_file_figures
        run_per_file_figures(d, fits, bins, out_dir=out_dir / "PerFile")
    return fits, bins, summary


# %% ==================== Summary figures over all files ===============================
#
# (12 Dec 2026, user's request.) Drawn by run_dunn_summary_figures from the
# per-file fits of dunn_per_file (unit = .ncs file; significant = p < DUNN_ALPHA
# / k, k = fitted files of the recording; sign = the file's own slope), into
# SUMMARY_DIR (= OUTPUT_DIR):
#   DunnFig3_AllFiles.png          Fig. 3c,d-style panels with every file at once:
#                                  each moving 0.25 s epoch in the light (Pastel1)
#                                  colour of its animal, slower epochs gray; one OLS
#                                  line per file in the saturated (Set1) version of
#                                  the animal's colour; significant files' lines
#                                  with a black outline. Below: mean +/- SD of the
#                                  slopes and the significant files, all + per animal.
#   DunnFig3_AllFiles_ByAnimal.png the same, one panel per animal (axes shared per row)
#   FileSlopes_<measure>.png/.xlsx beta1 per file by animal (significant outlined,
#                                  per-animal mean bar) with one-sample t-test and
#                                  Wilcoxon (files independent) and the LMM
#                                  beta1 ~ 1 + (1 | Recording). Replaces v12's first
#                                  slope figure (DunnFig3_slopes.png, mean +/- SD).
#                                  The tests are not in Dunn et al. (who give mean
#                                  +/- SD only); kept as in v11's file-unit figure.
#   IndividualCorrel_PercentPositive.png   % of fitted files per slope class
#   IndividualCorrel_BothSignificant.png/.xlsx   files significant for both measures,
#                                  by sign combination
#   IndividualCorrel_AllFilesSignificant.png/.xlsx   % of sessions (recording
#                                  folders) whose fitted files are all significant
#   IndividualCorrel_per_file.xlsx per-file rows + class counts
# The figure code is copied from ThetaVsSpeed_v11_Ferret_Mobility.py
# (summarise_file_slopes, plot_file_slopes, plot_percent_positive,
# both_significant_table, plot_both_significant, all_files_significant_table) and
# StndAln_ThetaVsSpeed_AllFilesSignificant_v2.py (plot_all_files_significant_v2),
# with the file as the unit and v12's fit columns, so v12 does not import v11.

SUMMARY_DIR = OUTPUT_DIR
# per-file lines: the saturated version of each animal's Pastel1 colour (Set1,
# same hue order); a darker shade of the pastel looked gray for every animal
DUNN_LINE_COLORS = {
    'Fa8477': '#E41A1C',   # Set1[0] red
    'Fa1059': '#377EB8',   # Set1[1] blue
    'Fa23BD': '#4DAF4A',   # Set1[2] green
    'Fa5834': '#984EA3',   # Set1[3] purple
}
DUNN_LINE_W = 0.9                 # n.s. files
DUNN_LINE_ALPHA = 0.8
DUNN_SIG_LINE_W = 1.5             # significant files
DUNN_SIG_OUTLINE_W = 0.9          # black outline on each side of a significant line (pt)
DUNN_ALL_EPOCH_SIZE = 3           # marker area (pt^2)
DUNN_ALL_EPOCH_ALPHA = 0.45       # moving epochs, animal colour
DUNN_ALL_IMMOBILE_ALPHA = 0.35    # epochs < DUNN_MIN_SPEED_CMS, gray
DUNN_ALL_YLIM_PCTILE = (0.5, 99.5)  # y-axis: this range of the epochs (+ every line)
DUNN_ALL_XLIM_PCTILE = 99.9       # x-axis: this percentile of the moving speeds (+ every line)
DUNN_ALL_SEED = 0                 # random drawing order of the epochs (animals mixed)

# classes drawn in dark colours (white text)
_DUNN_DARK_CLASSES = {"Positive, significant", "Negative, significant"}


def _mix_hex(c1, c2):
    """Per-channel RGB average of two '#rrggbb' colours."""
    a = [int(c1[i:i + 2], 16) for i in (1, 3, 5)]
    b = [int(c2[i:i + 2], 16) for i in (1, 3, 5)]
    return '#' + ''.join(f'{round((x + y) / 2):02x}' for x, y in zip(a, b))


_DUNN_CLASS_COLOR = dict(DUNN_SIGN_CLASSES)
_SIG_RED, _SIG_BLUE = _DUNN_CLASS_COLOR["Positive, significant"], _DUNN_CLASS_COLOR["Negative, significant"]
BOTH_SIG_CATEGORIES = [
    ("Both positive",  _SIG_RED),
    ("Opposite signs", _mix_hex(_SIG_RED, _SIG_BLUE)),
    ("Both negative",  _SIG_BLUE),
]
_SIG_SIGN = {"Positive, significant": 1, "Negative, significant": -1}
ALL_SIG_CATEGORIES = [
    ("All files significant, positive",    _SIG_RED),
    ("All files significant, negative",    _SIG_BLUE),
    ("All files significant, mixed signs", _mix_hex(_SIG_RED, _SIG_BLUE)),
]
NOT_ALL_SIG_COLOR = '#e8e7e3'     # sessions not all significant (light neutral gray)
# AllFilesSignificant figure (look of StndAln_ThetaVsSpeed_AllFilesSignificant_v2.py):
ALL_SIG_DARKEST_FACTOR = 0.70     # colour of the largest file count = this x the class colour
ALL_SIG_PLOT_W, ALL_SIG_PLOT_H = 2.82, 3.84   # plot area (inches)
ALL_SIG_BAR_WIDTH = 0.7
ALL_SIG_HI_FRAC = 0.16            # broken y-axis: share of the height of the upper panel
ALL_SIG_GAP_IN = 0.12             # gap between the two panels (inches)


def dunn_line_color(animal, default='#444444'):
    """DUNN_LINE_COLORS entry of an animal label (matched on the ID, as animal_color)."""
    label = str(animal).upper()
    for animal_id, color in DUNN_LINE_COLORS.items():
        if animal_id[2:].upper() in label:
            return color
    return default


def _sig_line_effects():
    """Black outline of a significant file's line."""
    return [path_effects.Stroke(linewidth=DUNN_SIG_LINE_W + 2 * DUNN_SIG_OUTLINE_W, foreground='black'),
            path_effects.Normal()]


def dunn_split_epochs(d):
    """(epochs in the fits, immobile epochs) of every file, split as
    dunn_split_file does; epochs above a file's speed cut (if any) are left out."""
    fit_parts, imm_parts = [], []
    for _ses, g in d.groupby("Session", sort=True):
        f, imm, _above, _cut = dunn_split_file(g)
        fit_parts.append(f)
        imm_parts.append(imm)
    return pd.concat(fit_parts, ignore_index=True), pd.concat(imm_parts, ignore_index=True)


def _all_files_limits(fit_ep, imm_ep, fits, col):
    """(x max, (y lo, y hi)) of the all-files panels of measure `col`."""
    vals = pd.concat([fit_ep[col], imm_ep[col]]).dropna().to_numpy(dtype=float)
    lo, hi = np.percentile(vals, DUNN_ALL_YLIM_PCTILE)
    f = fits[(fits["measure"] == col) & fits["beta1"].notna()]
    ends = np.concatenate([f["intercept"] + f["beta1"] * f["fit_speed_min_cms"],
                           f["intercept"] + f["beta1"] * f["fit_speed_max_cms"]])
    if len(ends):
        lo, hi = min(lo, ends.min()), max(hi, ends.max())
    pad = 0.04 * (hi - lo) if hi > lo else 1.0
    x_max = max(np.percentile(fit_ep["Speed"].dropna(), DUNN_ALL_XLIM_PCTILE),
                f["fit_speed_max_cms"].max() if len(f) else 0)
    return x_max + 1, (lo - pad, hi + pad)


def draw_all_files_panel(ax, fit_ep, imm_ep, fits, col, ylabel, ylim, x_max, rng, speed_lines=None):
    """Every epoch of `fit_ep` / `imm_ep` and every file's OLS line of `fits`
    (measure `col`) on `ax`; dotted vertical lines at `speed_lines` (default
    [DUNN_MIN_SPEED_CMS]). Returns the number of epochs outside `ylim`."""
    yi = imm_ep[["Speed", col]].dropna()
    ax.scatter(yi["Speed"], yi[col], s=DUNN_ALL_EPOCH_SIZE, color=DUNN_IMMOBILE_COLOR, linewidths=0,
               alpha=DUNN_ALL_IMMOBILE_ALPHA, rasterized=True, zorder=1)
    yf = fit_ep[["Speed", col, "Animal"]].dropna(subset=["Speed", col])
    yf = yf.iloc[rng.permutation(len(yf))]          # animals mixed, none drawn on top of the rest
    cmap = {a: animal_color(a) for a in yf["Animal"].unique()}
    ax.scatter(yf["Speed"], yf[col], s=DUNN_ALL_EPOCH_SIZE, c=yf["Animal"].map(cmap).tolist(), linewidths=0,
               alpha=DUNN_ALL_EPOCH_ALPHA, rasterized=True, zorder=2)

    f = fits[(fits["measure"] == col) & fits["beta1"].notna()]
    for sig in (False, True):                       # significant lines on top
        for r in f[f["significant"] == sig].itertuples():
            xs = np.array([r.fit_speed_min_cms, r.fit_speed_max_cms])
            ax.plot(xs, r.intercept + r.beta1 * xs, color=dunn_line_color(r.Animal),
                    lw=DUNN_SIG_LINE_W if sig else DUNN_LINE_W, alpha=1.0 if sig else DUNN_LINE_ALPHA,
                    solid_capstyle='round', zorder=4 if sig else 3,
                    path_effects=_sig_line_effects() if sig else None)

    for xv in (speed_lines if speed_lines is not None else [DUNN_MIN_SPEED_CMS]):
        if xv < x_max:
            ax.axvline(xv, color='#707070', linestyle=':', linewidth=1, zorder=0)
    ax.set_xlim(0, x_max)
    ax.set_ylim(*ylim)
    ax.set_xlabel(speed_axis_label(), fontsize=11)
    ax.set_ylabel(theta_axis_label(ylabel), fontsize=11)
    ax.spines[['top', 'right']].set_visible(False)
    v = pd.concat([yi[col], yf[col]]).to_numpy(dtype=float)
    return int(((v < ylim[0]) | (v > ylim[1])).sum())


def _slope_text(f, name, unit):
    """'name: n, beta1 mean +/- SD, significant +a / -b' of fitted fit rows `f`."""
    sig = f["significant"].astype(bool)
    sd = f["beta1"].std(ddof=1) if len(f) >= 2 else np.nan
    return (f"{name}: n = {len(f)}, β₁ = {f['beta1'].mean():.3g} ± {sd:.2g} {unit}/(cm/s) (mean ± SD); "
            f"significant +{int((sig & (f['beta1'] > 0)).sum())} / −{int((sig & (f['beta1'] <= 0)).sum())}")


def _all_files_legend(animals, n_files, spec=None):
    """(handles, labels): per animal its epoch and line colour side by side,
    then the immobile epochs and the two line styles."""
    spec = _fig_spec(spec)
    h, lab = [], []
    for a in animals:
        h.append((plt.Line2D([], [], ls='', marker='o', ms=6, mfc=animal_color(a), mec='none'),
                  plt.Line2D([], [], color=dunn_line_color(a), lw=2)))
        lab.append(f"{a} ({n_files.get(a, 0)} files)")
    h.append(plt.Line2D([], [], ls='', marker='o', ms=6, mfc=DUNN_IMMOBILE_COLOR, mec='none'))
    lab.append(spec["gray_label"])
    h.append(plt.Line2D([], [], color='0.45', lw=DUNN_LINE_W))
    lab.append(f"{spec['line_name']}, n.s.")
    h.append(plt.Line2D([], [], color='0.45', lw=DUNN_SIG_LINE_W, path_effects=_sig_line_effects()))
    lab.append(f"{spec['line_name']}, p < {DUNN_ALPHA:g} / k")
    return h, lab


def _legend_and_text_below(fig, axes, legend, ncol, lines, fontsize=8.5, width=150):
    """`legend` = (handles, labels) centred under all `axes`, then `lines`
    under it. Save with bbox_inches='tight'."""
    from matplotlib.legend_handler import HandlerTuple
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    to_fig = fig.transFigure.inverted()
    y0 = min(ax.get_tightbbox(r).y0 for ax in axes)
    leg = fig.legend(*legend, loc='upper center', ncol=ncol, frameon=False, fontsize=9,
                     handler_map={tuple: HandlerTuple(ndivide=None, pad=0.6)}, handlelength=3.0,
                     bbox_to_anchor=(0.5, to_fig.transform((0, y0))[1] - 0.01))
    fig.canvas.draw()
    y_txt = to_fig.transform((0, leg.get_window_extent(r).y0))[1] - 0.01
    fig.text(0.5, y_txt, "\n".join(textwrap.fill(l, width) for l in lines), ha='center', va='top',
             fontsize=fontsize, linespacing=1.45)


def _all_files_method_lines(n_out):
    return [
        (f"Points: 0.25 s ACG theta epochs, {smooth_txt()}. Coloured: moving epochs in the fits "
         f"(≥ {DUNN_MIN_SPEED_CMS:g} cm/s, "
         f"all speeds; x-axis to the {DUNN_ALL_XLIM_PCTILE:g}th percentile of moving speed), light colour of the "
         f"file's animal; gray: epochs < {DUNN_MIN_SPEED_CMS:g} cm/s."
         if DUNN_SPEED_UPPER_PCTILE is None else
         f"Points: 0.25 s ACG theta epochs, {smooth_txt()}. Coloured: moving epochs in the fits (≥ {DUNN_MIN_SPEED_CMS:g} cm/s and "
         f"≤ the file's {DUNN_SPEED_UPPER_PCTILE:g}th percentile of moving speed), light colour of the file's "
         f"animal; gray: epochs < {DUNN_MIN_SPEED_CMS:g} cm/s. Faster epochs not shown."),
        f"Lines: one per file, WLS (weights = epochs per bin) through the medians of its "
        f"{DUNN_SPEED_BIN_WIDTH_CMS:g} cm/s speed bins "
        f"(from {DUNN_MIN_SPEED_CMS:g} cm/s; bins with < {100 * DUNN_MIN_BIN_FRAC:g}% of the file's moving epochs "
        f"dropped; ≥ {DUNN_MIN_FIT_BINS} bins), drawn over the kept bins' median speeds "
        f"(Dunn et al. 2022 Fig. 3). Black outline: file slope p < {DUNN_ALPHA:g} / k, k = fitted files of "
        f"its recording.",
        "Epochs outside the y-axis: " + ", ".join(n_out) + ".",
    ]


def _dunn_percent_lines():
    return [
        f"Per-file WLS (weights = epochs per bin) of {DUNN_SPEED_BIN_WIDTH_CMS:g} cm/s speed-bin medians "
        f"(Dunn et al. 2022 Fig. 3; bins from "
        f"{DUNN_MIN_SPEED_CMS:g} cm/s, {dunn_upper_cut_text()}; bins with < {100 * DUNN_MIN_BIN_FRAC:g}% of the "
        f"file's moving epochs dropped; files with < {DUNN_MIN_FIT_BINS} speed bins are not fitted; "
        f"{smooth_txt()}). A file is significant if its "
        f"slope p < {DUNN_ALPHA:g} / k (k = fitted files of its recording);",
        "unit = file: every file counted on its own; sign = sign of the file's own slope.",
    ]


def dunn_figure_spec():
    """What the summary figures of this section show and say (the defaults:
    the Dunn et al. fits). The place-cell method passes its own (pc_figure_spec):
      measures          (column, title, y label, unit) per panel / bar
      speed_lines       dotted vertical lines (cm/s) on the scatter panels
      gray_label        legend label of the gray points (not in the fits)
      line_name         legend name of a file's fitted line
      method_name       in the all-files suptitles
      short_name        added to the other titles ('' = nothing added)
      all_files_lines   n_out -> method text under the all-files figures
      percent_lines     method text under the % classes figure
      slope_name        'Significant file = file with <slope_name> p < ...'"""
    return {
        "measures": DUNN_MEASURES,
        "speed_lines": [DUNN_MIN_SPEED_CMS],
        "gray_label": f"< {DUNN_MIN_SPEED_CMS:g} cm/s (not in the fits)",
        "line_name": "file WLS line",
        "method_name": "Dunn et al. 2022 Fig. 3 method (WLS)",
        "short_name": "",
        "all_files_lines": _all_files_method_lines,
        "percent_lines": _dunn_percent_lines(),
        "slope_name": "WLS slope",
    }


def _fig_spec(spec):
    return spec if spec is not None else dunn_figure_spec()


def _with_short_name(title, spec, sep="\n"):
    return f"{title}{sep}{spec['short_name']}" if spec["short_name"] else title


def plot_dunn_all_files(fit_ep, imm_ep, fits, out_path, spec=None):
    """DunnFig3_AllFiles.png: one panel per measure (spec, default
    dunn_figure_spec), every file together (see the section header)."""
    spec = _fig_spec(spec)
    measures = spec["measures"]
    rng = np.random.default_rng(DUNN_ALL_SEED)
    animals = ordered_animals(fits["Animal"])
    n_files = fits.drop_duplicates("Session").groupby("Animal").size().to_dict()
    fig, axes = plt.subplots(1, len(measures), figsize=(6.2 * len(measures), 5.0))
    axes = np.atleast_1d(axes)
    stats, n_out = [], []
    for ax, (col, title, ylabel, unit) in zip(axes, measures):
        x_max, ylim = _all_files_limits(fit_ep, imm_ep, fits, col)
        n = draw_all_files_panel(ax, fit_ep, imm_ep, fits, col, ylabel, ylim, x_max, rng,
                                 speed_lines=spec["speed_lines"])
        f = fits[(fits["measure"] == col) & fits["beta1"].notna()]
        n_nf = int((fits["measure"] == col).sum()) - len(f)
        ax.set_title(f"{title} vs. speed\n{len(f)} fitted files ({n_nf} not fitted), "
                     f"{int(f['significant'].sum())} significant", fontsize=11, weight='bold')
        n_out.append(f"{title} {n}")
        stats.append(f"{title}  —  " + _slope_text(f, "all files", unit))
        stats += ["      " + _slope_text(f[f["Animal"] == a], a, unit)
                  for a in animals if (f["Animal"] == a).any()]
    fig.suptitle(f"Theta vs. running speed: every file ({spec['method_name']})",
                 fontsize=13, weight='bold')
    fig.tight_layout()
    _legend_and_text_below(fig, axes, _all_files_legend(animals, n_files, spec), ncol=len(animals) + 3,
                           lines=stats + [""] + spec["all_files_lines"](n_out))
    fig.savefig(out_path, dpi=250, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


def plot_dunn_all_files_by_animal(fit_ep, imm_ep, fits, out_path, spec=None):
    """DunnFig3_AllFiles_ByAnimal.png: rows = measures (spec), columns = animals;
    a row's axes are those of DunnFig3_AllFiles.png."""
    spec = _fig_spec(spec)
    measures = spec["measures"]
    rng = np.random.default_rng(DUNN_ALL_SEED)
    animals = ordered_animals(fits["Animal"])
    n_files = fits.drop_duplicates("Session").groupby("Animal").size().to_dict()
    fig, axes = plt.subplots(len(measures), len(animals),
                             figsize=(4.0 * len(animals), 3.9 * len(measures)), squeeze=False)
    n_out = []
    for i, (col, title, ylabel, _unit) in enumerate(measures):
        x_max, ylim = _all_files_limits(fit_ep, imm_ep, fits, col)
        n_tot = 0
        for j, a in enumerate(animals):
            ax = axes[i, j]
            n_tot += draw_all_files_panel(ax, fit_ep[fit_ep["Animal"] == a], imm_ep[imm_ep["Animal"] == a],
                                          fits[fits["Animal"] == a], col, ylabel, ylim, x_max, rng,
                                          speed_lines=spec["speed_lines"])
            f = fits[(fits["measure"] == col) & (fits["Animal"] == a) & fits["beta1"].notna()]
            sig = f["significant"].astype(bool)
            ax.set_title(f"{a}: {title}\n{len(f)} fitted files; significant "
                         f"+{int((sig & (f['beta1'] > 0)).sum())} / −{int((sig & (f['beta1'] <= 0)).sum())}",
                         fontsize=10)
            if j:
                ax.set_ylabel("")
            if i < len(measures) - 1:
                ax.set_xlabel("")
        n_out.append(f"{title} {n_tot}")
    fig.suptitle(f"Theta vs. running speed: every file, by animal ({spec['method_name']})",
                 fontsize=13, weight='bold')
    fig.tight_layout()
    _legend_and_text_below(fig, axes.ravel(), _all_files_legend(animals, n_files, spec), ncol=len(animals) + 3,
                           lines=spec["all_files_lines"](n_out), width=170)
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


# ---- slopes per file: group tests (v11 summarise_file_slopes / plot_file_slopes) ----

def dunn_slope_tests(rows):
    """Group tests of the fitted files' slopes (`rows`: dunn_per_file rows of
    one measure) against 0: one-sample t and Wilcoxon (files independent) and
    the LMM beta1 ~ 1 + (1 | Recording). Returns (stats dict, fitted rows,
    per-animal table)."""
    f = rows[rows["beta1"].notna()].copy()
    slopes = f["beta1"].to_numpy()
    n = len(slopes)
    t_res = ttest_1samp(slopes, 0.0) if n >= 2 else None
    try:
        w_res = wilcoxon(slopes)
    except ValueError:
        w_res = None

    lmm = dict(lmm_beta1=np.nan, lmm_se=np.nan, lmm_z=np.nan, lmm_pvalue=np.nan,
               lmm_var_recording=np.nan, lmm_var_residual=np.nan, lmm_converged=False, lmm_warnings='')
    # the recording variance needs >= 1 recording with several files
    if n >= 3 and 2 <= f["Recording"].nunique() < n:
        # slopes rescaled to unit SD for the fit (the optimiser struggles with tiny
        # values such as Hz per cm/s); estimate and SE scaled back, z and p unchanged
        scale = slopes.std(ddof=1) or 1.0
        dd = f.assign(y=f["beta1"] / scale)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            res = smf.mixedlm("y ~ 1", dd, groups=dd["Recording"]).fit(reml=True)
        lmm = dict(lmm_beta1=res.fe_params["Intercept"] * scale,
                   lmm_se=res.bse_fe["Intercept"] * scale,
                   lmm_z=res.tvalues["Intercept"], lmm_pvalue=res.pvalues["Intercept"],
                   lmm_var_recording=float(res.cov_re.iloc[0, 0]) * scale ** 2,
                   lmm_var_residual=res.scale * scale ** 2,
                   lmm_converged=bool(res.converged),
                   lmm_warnings="; ".join(sorted({str(w.message) for w in caught})))

    per_animal = (f.groupby("Animal", as_index=False)
                   .agg(beta1_mean=("beta1", "mean"), beta1_sd=("beta1", "std"),
                        n_files=("beta1", "size"), n_recordings=("Recording", "nunique"),
                        n_sig=("significant", "sum")))
    per_animal = per_animal.set_index("Animal").loc[ordered_animals(per_animal["Animal"])].reset_index()

    sig = f["significant"].astype(bool)
    stats = {
        "n_files": n,
        "n_files_not_fitted": int(rows["beta1"].isna().sum()),
        "n_recordings": f["Recording"].nunique(),
        "n_animals": f["Animal"].nunique(),
        "beta1_mean": slopes.mean() if n else np.nan,
        "beta1_sd": slopes.std(ddof=1) if n >= 2 else np.nan,
        "beta1_sem": slopes.std(ddof=1) / np.sqrt(n) if n >= 2 else np.nan,
        "t": t_res.statistic if t_res else np.nan,
        "t_pvalue": t_res.pvalue if t_res else np.nan,
        "wilcoxon_W": w_res.statistic if w_res else np.nan,
        "wilcoxon_pvalue": w_res.pvalue if w_res else np.nan,
        "n_positive": int((slopes > 0).sum()),
        "n_sig_positive": int((sig & (f["beta1"] > 0)).sum()),
        "n_sig_negative": int((sig & (f["beta1"] <= 0)).sum()),
        **lmm,
    }
    return stats, f, per_animal


def plot_dunn_file_slopes(f, grp, ylabel, title, out_path):
    """One dot per fitted file (its OLS slope), grouped and coloured by animal;
    significant files (p < DUNN_ALPHA / k) outlined in black; black bar =
    per-animal mean of the file slopes; group tests (dunn_slope_tests) below."""
    rng = np.random.default_rng(0)
    animals_here = ordered_animals(f["Animal"])

    fig, ax = plt.subplots(figsize=(1.6 * len(animals_here) + 2, 4.5))
    for i, a in enumerate(animals_here):
        g = f[f["Animal"] == a]
        x = i + rng.uniform(-0.18, 0.18, len(g))
        sig = g["significant"].astype(bool).to_numpy()
        col = animal_color(a)
        ax.scatter(x[~sig], g["beta1"].to_numpy()[~sig], s=36, color=col,
                   edgecolor=_darker(col, 0.8), linewidth=0.5, zorder=3)
        ax.scatter(x[sig], g["beta1"].to_numpy()[sig], s=36, color=col,
                   edgecolor='k', linewidth=1.2, zorder=3.5)
        ax.hlines(g["beta1"].mean(), i - 0.3, i + 0.3, color='black', lw=2, zorder=4)
    ax.axhline(0, color='grey', ls='--', lw=1)
    ax.set_xticks(range(len(animals_here)))
    ax.set_xticklabels(animals_here)
    ax.set_xlim(-0.6, len(animals_here) - 0.4)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.grid(True, axis='y', linestyle='--', alpha=0.4)
    ax.set_title(title, fontsize=13, weight='bold')
    handles = [plt.Line2D([], [], ls='', marker='o', ms=7, mfc='0.8', mec='k', mew=1.2,
                          label=f"Significant (p < {DUNN_ALPHA:g} / k): black outline"),
               plt.Line2D([], [], ls='', marker='o', ms=7, mfc='0.8', mec=_darker('0.8', 0.8), mew=0.5,
                          label="n.s.")]

    n = grp["n_files"]
    details = "\n".join([
        f"Mean β₁ = {grp['beta1_mean']:.3g} ± {grp['beta1_sem']:.2g} SEM (files)",
        f"Files as independent: one-sample t({n - 1}) = {grp['t']:.2f},  p = {grp['t_pvalue']:.3g};  "
        f"Wilcoxon W = {grp['wilcoxon_W']:.4g},  p = {grp['wilcoxon_pvalue']:.3g}",
        f"LMM β₁ ~ 1 + (1 | recording): β₁ = {grp['lmm_beta1']:.3g} ± {grp['lmm_se']:.2g} SE,  "
        f"z = {grp['lmm_z']:.2f},  p = {grp['lmm_pvalue']:.3g}"
        + ("" if grp['lmm_converged'] else "  (not converged)")
        + ("  (recording variance at 0: same as files independent)"
           if "boundary" in str(grp.get('lmm_warnings', '')) else ""),
        f"{grp['n_positive']}/{n} files with positive slope;  significant: "
        f"{grp['n_sig_positive']} positive, {grp['n_sig_negative']} negative",
        f"n = {n} fitted files from {grp['n_recordings']} recordings, {grp['n_animals']} animals"
        + (f" ({grp['n_files_not_fitted']} files not fitted)" if grp['n_files_not_fitted'] else ""),
        f"Significant = file slope p < {DUNN_ALPHA:g} / k (k = fitted files of its recording). "
        "Black bars: per-animal mean of file slopes",
    ])
    add_details_below(fig, ax, details, legend_handles=handles, legend_ncol=2)
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


def save_dunn_file_slopes(fits, out_dir, spec=None):
    """FileSlopes_<measure>.png/.xlsx for every measure (spec)."""
    spec = _fig_spec(spec)
    file_cols = ["Session", "Recording", "Animal", "beta1", "beta1_se", "r", "intercept", "r2", "pvalue",
                 "n_bins", "n_speed_bins_fit", "n_samples_in_range", "k_files", "alpha", "significant", "class"]
    file_cols = [c for c in file_cols if c in fits.columns]
    for col, title, _ylabel, unit in spec["measures"]:
        rows = fits[fits["measure"] == col]
        grp, f, per_animal = dunn_slope_tests(rows)
        plot_dunn_file_slopes(f, grp, ylabel=f"β₁ ({unit} per cm/s)",
                              title=_with_short_name(f"{title} vs. speed slope (per file)", spec),
                              out_path=out_dir / f"FileSlopes_{col}.png")
        with pd.ExcelWriter(out_dir / f"FileSlopes_{col}.xlsx") as xw:
            rows[file_cols].rename(columns={"Session": "File"}).to_excel(xw, sheet_name="per_file", index=False)
            per_animal.to_excel(xw, sheet_name="per_animal", index=False)
            pd.DataFrame([grp]).to_excel(xw, sheet_name="group_test", index=False)
        print(f"{col} per file: beta1 = {grp['beta1_mean']:.4g} +/- {grp['beta1_sem']:.3g} SEM, "
              f"n = {grp['n_files']}; t p = {grp['t_pvalue']:.3g}, Wilcoxon p = {grp['wilcoxon_pvalue']:.3g}; "
              f"LMM beta1 = {grp['lmm_beta1']:.4g}, p = {grp['lmm_pvalue']:.3g}"
              f"{'' if grp['lmm_converged'] else ' (not converged)'}; "
              f"significant +{grp['n_sig_positive']} / -{grp['n_sig_negative']}")


# ---- % of files per slope class (v11 plot_percent_positive, unit = file) ----

def _stacked_percent_bars(ax, groups):
    """`groups`: list of (x label, Series of class counts). One 100% bar each
    over the fitted files ('Not fitted' left out of the bar and the
    denominator; n above the bar = fitted files)."""
    cats = [c for c, _ in DUNN_SIGN_CLASSES]
    for i, (_label, counts) in enumerate(groups):
        counts = counts.reindex(cats, fill_value=0)
        total = counts.sum()
        bottom = 0.0
        for cat, color in DUNN_SIGN_CLASSES:
            pct = 100 * counts[cat] / total if total else 0
            if pct > 0:
                ax.bar(i, pct, bottom=bottom, width=0.7, color=color, edgecolor='white', linewidth=1.5)
                if pct >= 4:  # count on a second line only where the segment has room
                    label = f"{pct:.0f}%\n({counts[cat]})" if pct >= 9 else f"{pct:.0f}% ({counts[cat]})"
                    ax.text(i, bottom + pct / 2, label, ha='center', va='center', fontsize=8,
                            color='white' if cat in _DUNN_DARK_CLASSES else '0.15')
                else:     # too thin for text inside: the % just right of the segment
                    ax.text(i + 0.37, bottom + pct / 2, f"{pct:.1f}%", ha='left',
                            va='center', fontsize=6.5, color='0.15')
            bottom += pct
        ax.text(i, 101.5, f"n = {total}", ha='center', va='bottom', fontsize=8, color='0.3')
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([g[0] for g in groups], fontsize=9)
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_ylim(0, 108)
    ax.spines[['top', 'right']].set_visible(False)


def plot_dunn_percent_classes(fits, out_path, spec=None):
    """IndividualCorrel_PercentPositive.png: % of fitted files per slope class,
    one bar per measure (all files), then per animal for each measure.
    Measures: spec["percent_measures"] if given (PC_bin: frequency and power in
    dB only, v14), else spec["measures"]."""
    spec = _fig_spec(spec)
    measures = spec.get("percent_measures", spec["measures"])
    animals = ordered_animals(fits["Animal"])
    n_m = len(measures)
    fig = plt.figure(figsize=(3 + 2.2 * len(animals) * n_m, 7.2))
    gs = fig.add_gridspec(2, 1 + n_m, height_ratios=[4, 1.25], width_ratios=[n_m] + [len(animals)] * n_m)
    ax0 = fig.add_subplot(gs[0, 0])
    _stacked_percent_bars(ax0, [(title, fits.loc[fits["measure"] == col, "class"].value_counts())
                                for col, title, _y, _u in measures])
    ax0.set_ylabel("% of fitted files", fontsize=11)
    ax0.set_title("All files", fontsize=12, weight='bold')
    for k, (col, title, _y, _u) in enumerate(measures, start=1):
        ax = fig.add_subplot(gs[0, k], sharey=ax0)
        sub = fits[fits["measure"] == col]
        _stacked_percent_bars(ax, [(a, sub.loc[sub["Animal"] == a, "class"].value_counts()) for a in animals])
        ax.set_title(f"{title}, by animal", fontsize=12, weight='bold')
        ax.tick_params(labelleft=False)

    lines = []
    for col, title, _y, _u in measures:
        c = fits.loc[fits["measure"] == col, "class"].value_counts()
        n_all = int(c.sum())
        n_nf = int(c.get("Not fitted", 0))
        n = n_all - n_nf
        pct = (lambda v: 100 * v / n) if n else (lambda v: float('nan'))
        n_pos = int(c.get("Positive, significant", 0) + c.get("Positive, n.s.", 0))
        lines.append(f"{title}: slope > 0 in {n_pos}/{n} fitted files ({pct(n_pos):.1f}%); "
                     f"significantly positive in {c.get('Positive, significant', 0)}/{n} "
                     f"({pct(c.get('Positive, significant', 0)):.1f}%); "
                     f"significantly negative in {c.get('Negative, significant', 0)}/{n} "
                     f"({pct(c.get('Negative, significant', 0)):.1f}%); {n_nf}/{n_all} files not fitted and excluded")
    lines += spec["percent_lines"]
    axl = fig.add_subplot(gs[1, :])
    axl.axis('off')
    handles = [plt.Rectangle((0, 0), 1, 1, color=color) for _, color in DUNN_SIGN_CLASSES]
    axl.legend(handles, [c for c, _ in DUNN_SIGN_CLASSES], loc='upper center',
               ncol=len(DUNN_SIGN_CLASSES), frameon=False, fontsize=9)
    axl.text(0.5, 0.55, "\n".join(lines), transform=axl.transAxes, ha='center', va='top',
             fontsize=9, linespacing=1.5)
    fig.suptitle(_with_short_name("Theta vs. running speed: individual-file correlations [unit = file]", spec,
                                  sep="  —  "),
                 fontsize=13, weight='bold')
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


def _add_fitted_pcts(t, cats):
    """Class-count table `t`: adds n_files, n_files_fitted and the pct_*
    columns over the fitted files only ('Not fitted' stays a count)."""
    t["n_files"] = t[cats].sum(axis=1)
    t["n_files_fitted"] = t["n_files"] - t["Not fitted"]
    n_fit = t["n_files_fitted"].replace(0, np.nan)
    t["pct_slope_positive"] = 100 * (t["Positive, significant"] + t["Positive, n.s."]) / n_fit
    t["pct_sig_positive"] = 100 * t["Positive, significant"] / n_fit
    t["pct_sig_negative"] = 100 * t["Negative, significant"] / n_fit


def save_dunn_class_tables(fits, out_path):
    """IndividualCorrel_per_file.xlsx: per-file rows and class counts (all
    files / by animal)."""
    cats = [c for c, _ in DUNN_SIGN_CLASSES] + ["Not fitted"]
    overall = (fits.groupby("measure")["class"].value_counts().unstack(fill_value=0)
                   .reindex(columns=cats, fill_value=0))
    by_animal = (fits.groupby(["measure", "Animal"])["class"].value_counts().unstack(fill_value=0)
                     .reindex(columns=cats, fill_value=0))
    for t in (overall, by_animal):
        _add_fitted_pcts(t, cats)
    file_cols = ["measure", "Session", "Animal", "Recording", "beta1", "beta1_se", "r", "intercept", "r2",
                 "pvalue", "k_files", "alpha", "significant", "n_bins", "n_speed_bins_fit", "class",
                 "n_epochs_fit", "n_bins_sparse_dropped", "n_epochs_sparse_dropped", "n_samples_in_range",
                 "n_epochs_immobile", "n_epochs_above_cut",
                 "speed_cut_cms", "fit_speed_min_cms", "fit_speed_max_cms"]
    file_cols = [c for c in file_cols if c in fits.columns]
    with pd.ExcelWriter(out_path) as xw:
        fits[file_cols].rename(columns={"Session": "File"}).to_excel(xw, sheet_name="per_file", index=False)
        overall.reset_index().to_excel(xw, sheet_name="counts_all_files", index=False)
        by_animal.reset_index().to_excel(xw, sheet_name="counts_by_animal", index=False)
    print(overall.to_string())


# ---- files significant for both measures (v11 both_significant_table / plot) ----

def both_sig_categories(n_measures):
    """(name, colour) of the sign combinations of a file significant for every
    measure: BOTH_SIG_CATEGORIES for 2 measures; for more, 'All positive',
    'Mixed signs', 'All negative' (same colours)."""
    if n_measures <= 2:
        return BOTH_SIG_CATEGORIES
    return [("All positive", BOTH_SIG_CATEGORIES[0][1]), ("Mixed signs", BOTH_SIG_CATEGORIES[1][1]),
            ("All negative", BOTH_SIG_CATEGORIES[2][1])]


def dunn_both_significant_table(fits, spec=None):
    """One row per file: each measure's slope, p, threshold and class, whether
    it is significant for every measure (spec; column BothSignificant), and
    its sign combination (both_sig_categories; empty if not significant for
    all)."""
    spec = _fig_spec(spec)
    cols = [m[0] for m in spec["measures"]]
    pos, mixed, neg = [c for c, _ in both_sig_categories(len(cols))]
    vals = ["beta1", "pvalue", "alpha", "class"]
    out = fits.drop_duplicates("Session").set_index("Session")[["Recording", "Animal"]].copy()
    wide = fits.pivot(index="Session", columns="measure", values=vals)
    for col in cols:
        for v in vals:
            out[f"{v}_{col}"] = wide[(v, col)]
    signs = pd.DataFrame({col: out[f"class_{col}"].map(_SIG_SIGN) for col in cols})
    both = signs.notna().all(axis=1)
    out["BothSignificant"] = both
    out["Combination"] = ""
    out.loc[both & (signs > 0).all(axis=1), "Combination"] = pos
    out.loc[both & (signs < 0).all(axis=1), "Combination"] = neg
    opp = both & (out["Combination"] == "")
    out.loc[opp, "Combination"] = mixed
    out["Direction"] = ""
    out.loc[opp, "Direction"] = signs[opp].apply(
        lambda r: ", ".join(f"{c} {'+' if r[c] > 0 else '−'}" for c in cols), axis=1)
    return out.reset_index()


def plot_dunn_both_significant(both_tbl, out_path, spec=None):
    """Number of files significant for every measure (spec), per sign
    combination: all files (left) and by animal (right)."""
    spec = _fig_spec(spec)
    measures = spec["measures"]
    categories = both_sig_categories(len(measures))
    word = "both" if len(measures) <= 2 else "all measures"
    sig = both_tbl[both_tbl["BothSignificant"]]
    cats = [c for c, _ in categories]
    animals = ordered_animals(both_tbl["Animal"])
    n_all = int(len(both_tbl))
    counts_all = sig["Combination"].value_counts().reindex(cats, fill_value=0)
    counts_an = (sig.groupby("Animal")["Combination"].value_counts().unstack(fill_value=0)
                    .reindex(index=animals, columns=cats, fill_value=0))
    ymax = max(1, int(counts_all.max()))

    fig = plt.figure(figsize=(4 + 1.6 * len(animals), 6.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[4, 1.1], width_ratios=[1.3, len(animals)])
    ax0 = fig.add_subplot(gs[0, 0])
    for i, (cat, color) in enumerate(categories):
        ax0.bar(i, counts_all[cat], width=0.7, color=color, edgecolor='k', linewidth=0.6)
        ax0.text(i, counts_all[cat] + 0.02 * ymax, str(counts_all[cat]), ha='center', va='bottom', fontsize=10)
    ax0.set_xticks(range(len(cats)))
    ax0.set_xticklabels(cats, rotation=30, ha='right', fontsize=9)
    ax0.set_ylabel("Number of files", fontsize=11)
    ax0.set_title(f"All files\n({len(sig)} of {n_all} significant for {word})", fontsize=11, weight='bold')

    ax1 = fig.add_subplot(gs[0, 1], sharey=ax0)
    w = 0.8 / len(cats)
    for j, (cat, color) in enumerate(categories):
        x = np.arange(len(animals)) + (j - (len(cats) - 1) / 2) * w
        ax1.bar(x, counts_an[cat], width=w, color=color, edgecolor='k', linewidth=0.6)
        for xi, n in zip(x, counts_an[cat]):
            ax1.text(xi, n + 0.02 * ymax, str(n), ha='center', va='bottom', fontsize=9)
    n_files_an = both_tbl.groupby("Animal").size().reindex(animals, fill_value=0)
    ax1.set_xticks(range(len(animals)))
    ax1.set_xticklabels([f"{a}\n({int(counts_an.loc[a].sum())} of {n_files_an[a]})" for a in animals], fontsize=9)
    ax1.set_title("By animal", fontsize=11, weight='bold')
    ax1.tick_params(labelleft=False)
    for ax in (ax0, ax1):
        ax.set_ylim(0, ymax * 1.15 + 0.5)
        ax.yaxis.get_major_locator().set_params(integer=True)
        ax.spines[['top', 'right']].set_visible(False)

    titles = [title for _c, title, _y, _u in measures]
    opp = sig.loc[sig["Combination"] == categories[1][0], "Direction"].value_counts()
    opp_txt = "; ".join(f"{d}: {n}" for d, n in opp.items()) if len(opp) else "none"
    joined = (" and ".join(titles) if len(titles) <= 2
              else ", ".join(titles[:-1]) + " and " + titles[-1])
    lines = [
        f"Kept: files significant for {'both' if len(titles) <= 2 else 'all of'} " + joined
        + f" ({len(sig)} of {n_all} analysed files).",
        f"Significant file = file with {spec['slope_name']} p < {DUNN_ALPHA:g} / k (Bonferroni over the k fitted "
        "files of its recording); sign = sign of the file's own slope.",
        f"{categories[1][0]} split: {opp_txt}.",
    ]
    axl = fig.add_subplot(gs[1, :])
    axl.axis('off')
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=c, edgecolor='k', linewidth=0.6)
               for _, c in categories]
    axl.legend(handles, cats, loc='upper center', ncol=len(cats), frameon=False, fontsize=9)
    if len(titles) > 2:          # longer lines; the 2-measure (Dunn) text is left as it was
        lines = [textwrap.fill(l, 110) for l in lines]
    axl.text(0.5, 0.5, "\n".join(lines), transform=axl.transAxes,
             ha='center', va='top', fontsize=9, linespacing=1.5)
    title = ("Theta frequency and power both modulated by speed: direction [unit = file]" if len(titles) <= 2
             else "Theta frequency and power: all measures modulated by speed, direction [unit = file]")
    if spec["short_name"]:        # two-line title: raised above the panel titles
        fig.suptitle(_with_short_name(title, spec), fontsize=12, weight='bold', y=1.04)
    else:
        fig.suptitle(title, fontsize=12, weight='bold')
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


def save_dunn_both_significant(fits, out_dir, spec=None):
    """IndividualCorrel_BothSignificant.png + .xlsx (per-file rows, counts);
    with more than 2 measures (spec): IndividualCorrel_AllMeasuresSignificant."""
    spec = _fig_spec(spec)
    n_m = len(spec["measures"])
    stem = "IndividualCorrel_BothSignificant" if n_m <= 2 else "IndividualCorrel_AllMeasuresSignificant"
    tbl = dunn_both_significant_table(fits, spec)
    plot_dunn_both_significant(tbl, out_dir / f"{stem}.png", spec)
    cats = [c for c, _ in both_sig_categories(n_m)]
    sig = tbl[tbl["BothSignificant"]]
    counts = (sig.groupby("Animal")["Combination"].value_counts().unstack(fill_value=0)
                 .reindex(index=ordered_animals(tbl["Animal"]), columns=cats, fill_value=0))
    counts.loc["All files"] = counts.sum()
    n_files = tbl.groupby("Animal").size()
    counts["n_both_significant" if n_m <= 2 else "n_all_measures_significant"] = counts[cats].sum(axis=1)
    counts["n_files"] = [n_files.get(a, 0) for a in counts.index[:-1]] + [len(tbl)]
    if n_m > 2:
        tbl = tbl.rename(columns={"BothSignificant": "AllMeasuresSignificant"})
    with pd.ExcelWriter(out_dir / f"{stem}.xlsx") as xw:
        tbl.rename(columns={"Session": "File"}).to_excel(xw, sheet_name="per_file", index=False)
        counts.rename_axis("Animal").reset_index().to_excel(xw, sheet_name="counts", index=False)
    print(counts.to_string())
    return tbl


# ---- sessions whose fitted files are all significant (v11 table, v2 figure) ----
# A session = one recording folder (its .ncs files were recorded together). Per
# measure, a session counts if every one of its FITTED files is significant;
# files with no fit are left out of k. Denominator = every analysed session.

def dunn_all_files_significant_table(fits):
    """One row per session (Recording) and measure: files / fitted files /
    significant files (+ / -) and its class (ALL_SIG_CATEGORIES if every
    fitted file is significant, split by sign; else 'Not all significant')."""
    rows = []
    for (col, animal, rec), g in fits.groupby(["measure", "Animal", "Recording"], sort=True):
        f = g[g["beta1"].notna()]
        s = f[f["significant"].astype(bool)]
        k, n_pos, n_neg = len(f), int((s["beta1"] > 0).sum()), int((s["beta1"] <= 0).sum())
        if k and n_pos == k:
            cat = ALL_SIG_CATEGORIES[0][0]
        elif k and n_neg == k:
            cat = ALL_SIG_CATEGORIES[1][0]
        elif k and len(s) == k:
            cat = ALL_SIG_CATEGORIES[2][0]
        else:
            cat = "Not all significant"
        rows.append({"Measure": col, "Recording": rec, "Animal": animal,
                     "n_files": len(g), "n_files_fitted": k, "n_sig_files": len(s),
                     "n_sig_files_pos": n_pos, "n_sig_files_neg": n_neg,
                     "AllFilesSignificant": cat != "Not all significant", "Category": cat})
    return pd.DataFrame(rows)


def _file_count_shade(color, k, k_max):
    """Shade of `color` for a session with k fitted files (1..k_max): the colour
    itself for 1 file, ALL_SIG_DARKEST_FACTOR x the colour for k_max files."""
    import matplotlib.colors as mcolors
    base = np.array(mcolors.to_rgb(color))
    f = (k - 1) / (k_max - 1) if k_max > 1 else 0.0
    return tuple(np.clip(base * (1 - (1 - ALL_SIG_DARKEST_FACTOR) * f), 0, 1))


def plot_dunn_all_files_significant(tbl, out_path, xname="running speed", spec=None):
    """% of sessions whose fitted files are all significant: one 100% bar per
    measure (spec), split by sign and, within each sign, by the
    session's number of fitted files (darker = more files); the rest light
    gray. Broken y-axis (0 .. largest all-significant % + 2, '~', up to 100%)."""
    from matplotlib.ticker import MaxNLocator
    spec = _fig_spec(spec)
    measures = [(col, title) for col, title, _y, _u in spec["measures"]]
    plot_w = ALL_SIG_PLOT_W * max(1.0, len(measures) / 2)   # same bar spacing for more measures
    sig_text = f"file slope p < {DUNN_ALPHA:g} / k, k = fitted files of the session"
    n_ses = tbl["Recording"].nunique()
    k_max = int(max(tbl["n_files_fitted"].max() if len(tbl) else 1, 1))
    levels = list(range(1, k_max + 1))
    pct_all = [100 * tbl.loc[tbl["Measure"] == c, "AllFilesSignificant"].mean()
               for c, _t in measures if (tbl["Measure"] == c).any()]
    y_top = min(max(pct_all, default=0.0) + 2.0, 100.0)   # upper limit of the lower panel
    broken = y_top < 90

    # ---- figure laid out in inches ----
    left, right = 1.0, 0.5
    legend_h, notes_h = 1.0, 1.9          # below the x tick labels
    bottom = 0.35 + notes_h + legend_h + 0.45
    fig_w, fig_h = left + plot_w + right, bottom + ALL_SIG_PLOT_H + 0.9
    fig = plt.figure(figsize=(fig_w, fig_h))
    fx, fy = (lambda v: v / fig_w), (lambda v: v / fig_h)
    if broken:
        hi_h = ALL_SIG_HI_FRAC * (ALL_SIG_PLOT_H - ALL_SIG_GAP_IN)
        lo_h = ALL_SIG_PLOT_H - ALL_SIG_GAP_IN - hi_h
        ax = fig.add_axes([fx(left), fy(bottom), fx(plot_w), fy(lo_h)])
        ax_hi = fig.add_axes([fx(left), fy(bottom + lo_h + ALL_SIG_GAP_IN), fx(plot_w), fy(hi_h)],
                             sharex=ax)
        axes = (ax_hi, ax)
        y_hi_lo = 100 - hi_h / lo_h * y_top   # same % per inch as the lower panel
        y_span = y_top
    else:
        lo_h = ALL_SIG_PLOT_H
        ax_hi, ax = None, fig.add_axes([fx(left), fy(bottom), fx(plot_w), fy(ALL_SIG_PLOT_H)])
        axes = (ax,)
        y_span = 100.0
    inside_min = 0.07 * y_span            # thinner segments are labelled beside the bar

    notes = []
    for x, (col, title) in enumerate(measures):
        t = tbl[tbl["Measure"] == col]
        n_t = len(t)
        bot = 0.0
        side = []
        for cat, color in ALL_SIG_CATEGORIES:
            cat_bottom = bot
            for k in levels:
                n = int(((t["Category"] == cat) & (t["n_files_fitted"] == k)).sum())
                if not n:
                    continue
                pct = 100 * n / n_t
                shade = _file_count_shade(color, k, k_max)
                for a in axes:
                    # edge in the segment's own colour: no line between file counts of one sign
                    a.bar(x, pct, bottom=bot, width=ALL_SIG_BAR_WIDTH, color=shade, edgecolor=shade,
                          linewidth=0.4)
                if pct >= inside_min:
                    lum = 0.299 * shade[0] + 0.587 * shade[1] + 0.114 * shade[2]
                    ax.text(x, bot + pct / 2, str(n), ha='center', va='center', fontsize=8,
                            color='white' if lum < 0.6 else '0.15')
                else:
                    side.append((bot + pct / 2, f"{n}"))
                bot += pct
            if cat_bottom < bot < 100:    # white line where the sign class changes
                for a in axes:
                    a.plot([x - ALL_SIG_BAR_WIDTH / 2, x + ALL_SIG_BAR_WIDTH / 2], [bot, bot], color='white',
                           lw=1.5, solid_capstyle='butt', zorder=3)
        y_prev = -np.inf
        for yc, txt in side:              # thin segments: count right of the bar
            yl = max(yc, y_prev + 0.06 * y_span)
            ax.annotate(txt, xy=(x + ALL_SIG_BAR_WIDTH / 2, yc), xytext=(x + ALL_SIG_BAR_WIDTH / 2 + 0.07, yl),
                        fontsize=6.5, va='center', ha='left', color='0.2',
                        arrowprops=dict(arrowstyle='-', color='0.55', lw=0.5))
            y_prev = yl
        rest = 100 - bot
        if rest > 0:
            for a in axes:
                a.bar(x, rest, bottom=bot, width=ALL_SIG_BAR_WIDTH, color=NOT_ALL_SIG_COLOR,
                      edgecolor='white', linewidth=1.5)
        n_all = int(t["AllFilesSignificant"].sum())
        notes.append(f"{title}: {n_all} of {n_t} sessions ({100 * n_all / n_t:.0f}%); "
                     + ", ".join(f"{cat.split(', ')[1]} {int((t['Category'] == cat).sum())}"
                                 for cat, _c in ALL_SIG_CATEGORIES)
                     + "; by fitted files per session: "
                     + ", ".join(f"{k} file{'s' if k > 1 else ''} "
                                 f"{int((t['AllFilesSignificant'] & (t['n_files_fitted'] == k)).sum())}"
                                 f"/{int((t['n_files_fitted'] == k).sum())}" for k in levels))

    ax.set_xticks(range(len(measures)))
    ax.set_xticklabels([title for _c, title in measures], fontsize=9)
    ax.set_xlim(-0.6, len(measures) - 0.4)
    ax.spines[['top', 'right']].set_visible(False)
    ax.set_ylabel("% of sessions", fontsize=11)
    if broken:
        ax.set_ylim(0, y_top)
        ticks = [v for v in MaxNLocator(nbins=5, steps=[1, 2, 2.5, 5, 10]).tick_values(0, y_top)
                 if 0 <= v <= y_top - 0.08 * y_top]
        ax.set_yticks(ticks + [y_top])
        ax.set_yticklabels([f"{v:g}" for v in ticks] + [f"{y_top:.1f}"])
        ax_hi.set_ylim(y_hi_lo, 100)
        ax_hi.set_yticks([100])
        ax_hi.spines[['top', 'right', 'bottom']].set_visible(False)
        ax_hi.tick_params(axis='x', bottom=False, labelbottom=False)
        ax.annotate('~', xy=(0, 1), xycoords='axes fraction', xytext=(0, 0.5 * ALL_SIG_GAP_IN * 72),
                    textcoords='offset points', ha='center', va='center', fontsize=15, annotation_clip=False)
        ax.yaxis.set_label_coords(-0.2, 0.5 * ALL_SIG_PLOT_H / lo_h)   # centred on the whole axis
        title_ax = ax_hi
    else:
        ax.set_ylim(0, 100)
        ax.set_yticks(range(0, 101, 20))
        title_ax = ax
    for a in axes:
        a.tick_params(labelsize=9)
    title_ax.set_title(_with_short_name(f"Sessions with all theta files\nsignificantly correlated with {xname}",
                                        spec),
                       fontsize=12, weight='bold', pad=10)

    # ---- legend + notes below the plot, centred on the plot area ----
    x_mid = fx(left + plot_w / 2)
    y_leg = fy(bottom - 0.45)
    handles, labels = [], []
    for k in levels:                      # one column per file count, one row per sign
        for cat, color in ALL_SIG_CATEGORIES:
            handles.append(plt.Rectangle((0, 0), 1, 1, color=_file_count_shade(color, k, k_max)))
            labels.append(f"{cat.split(', ')[1]}, {k} file{'s' if k > 1 else ''}")
    leg = fig.legend(handles, labels, loc='upper center', bbox_to_anchor=(x_mid, y_leg),
                     ncol=len(levels), frameon=False, fontsize=7.5, columnspacing=1.0, handlelength=1.4,
                     title="All fitted files significant (darker = more files)", title_fontsize=8)
    fig.add_artist(leg)
    fig.legend([plt.Rectangle((0, 0), 1, 1, color=NOT_ALL_SIG_COLOR)], ["Not all files significant"],
               loc='upper center', bbox_to_anchor=(x_mid, y_leg - fy(legend_h - 0.25)), frameon=False,
               fontsize=7.5, handlelength=1.4)
    lines = notes + [
        f"Session = recording folder (its files recorded together); n = {n_ses} analysed sessions = 100%.",
        f"All significant = every fitted file significant ({sig_text}); files with no fit left out. "
        "Numbers in the bars = sessions."
        + (f" y-axis broken (~) between {y_top:.1f}% and 100%." if broken else ""),
    ]
    wrap = int(round(75 * plot_w / ALL_SIG_PLOT_W))
    fig.text(x_mid, y_leg - fy(legend_h + 0.05), "\n".join(textwrap.fill(l, wrap) for l in lines),
             ha='center', va='top', fontsize=7, linespacing=1.4)
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


def save_dunn_all_files_significant(fits, out_dir, spec=None):
    """IndividualCorrel_AllFilesSignificant.png + .xlsx (per-session rows,
    counts overall / by animal / by number of fitted files)."""
    tbl = dunn_all_files_significant_table(fits)
    plot_dunn_all_files_significant(tbl, out_dir / "IndividualCorrel_AllFilesSignificant.png", spec=spec)
    cats = [c for c, _ in ALL_SIG_CATEGORIES] + ["Not all significant"]
    with pd.ExcelWriter(out_dir / "IndividualCorrel_AllFilesSignificant.xlsx") as xw:
        tbl.rename(columns={"Recording": "Session (recording folder)"}).to_excel(
            xw, sheet_name="per_session", index=False)
        for name, keys in (("counts_all_sessions", ["Measure"]), ("counts_by_animal", ["Measure", "Animal"]),
                           ("counts_by_n_files", ["Measure", "n_files_fitted"])):
            t = (tbl.groupby(keys)["Category"].value_counts().unstack(fill_value=0)
                    .reindex(columns=cats, fill_value=0))
            t["n_sessions"] = t[cats].sum(axis=1)
            t["n_all_significant"] = t[cats[:-1]].sum(axis=1)
            t["pct_all_significant"] = 100 * t["n_all_significant"] / t["n_sessions"]
            t.reset_index().to_excel(xw, sheet_name=name, index=False)
    return tbl


def run_dunn_summary_figures(d, fits, out_dir=None, spec=None, epochs=None, prefix="DunnFig3"):
    """Every figure / table of this section (see its header) -> `out_dir`
    (default SUMMARY_DIR). `d`: per-time-bin rows with PowerAbsdB
    (add_absolute_power_db); `fits`: dunn_per_file fits of `d`.
    Other methods (the place-cell one): `spec` (see dunn_figure_spec), `epochs`
    = (points in the fits, points not in the fits) to draw instead of
    dunn_split_epochs(d), `prefix` of the all-files figure names; `fits` with
    the columns beta1, intercept, pvalue, significant, class,
    fit_speed_min_cms, fit_speed_max_cms, Session, Recording, Animal, measure."""
    out_dir = Path(out_dir) if out_dir is not None else SUMMARY_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    fit_ep, imm_ep = epochs if epochs is not None else dunn_split_epochs(d)
    plot_dunn_all_files(fit_ep, imm_ep, fits, out_dir / f"{prefix}_AllFiles.png", spec)
    plot_dunn_all_files_by_animal(fit_ep, imm_ep, fits, out_dir / f"{prefix}_AllFiles_ByAnimal.png", spec)
    save_dunn_file_slopes(fits, out_dir, spec)
    plot_dunn_percent_classes(fits, out_dir / "IndividualCorrel_PercentPositive.png", spec)
    save_dunn_both_significant(fits, out_dir, spec)
    save_dunn_all_files_significant(fits, out_dir, spec)
    save_dunn_class_tables(fits, out_dir / "IndividualCorrel_per_file.xlsx")
    print(f"Saved the summary figures over all files -> {out_dir}")


# %% ==================== Speed vs. theta: place-cell speed-modulation method ==========
# (14 Dec 2026) The speed-modulation strategy of PlaceCell_Main_v22.py
# (_compute_speed_modulation), run per .ncs file on the same per-time-bin rows,
# with its two strategies kept apart:
#   * PC_bin  -- binned: median theta value per PC_SPEED_BIN_CMS speed bin vs. the
#                bin centre, count-weighted least squares (PlaceCell_Main_v22
#                _weighted_linregress): r = weighted Pearson r, p = two-sided
#                t-test on the weighted slope (the same test as the weighted r);
#   * PC_cont -- continuous: Pearson r of the smoothed speed and smoothed theta
#                value of every 0.25 s time bin (the place-cell "time-domain"
#                speed score); slope / intercept of the OLS line through the
#                same points (same p as the Pearson test).
# Steps per file and measure, as in _compute_speed_modulation, except where noted:
#   1. Speed and the theta measure are Gaussian-smoothed, sigma PC_SPEED_SMOOTH_S
#      (0.3 s = 1.2 time bins), with the place-cell NaN-safe smoothing (_smooth_1d).
#      DIFFERENCE: the rows are ACG theta epochs only, so the 0.25 s series has
#      gaps; smoothing is done within each unbroken run of consecutive time bins,
#      never across a gap. Every measure is smoothed as its own column (power in
#      dB as dB values). Since 17 Dec 2026 this is done once for every analysis
#      (smooth_time_bins), so the Dunn fit uses the same smoothed values.
#   2. DIFFERENCE (17 Dec 2026, user's choice: the regression's speed rules):
#      samples in the fit are the regression's (dunn_split_file): smoothed speed
#      >= DUNN_MIN_SPEED_CMS (4 cm/s), the regression's upper cut
#      (DUNN_SPEED_UPPER_PCTILE; None = no upper cut), and a finite smoothed theta
#      value; < 3 samples or zero variance: not fitted. (Place-cell code:
#      1 < speed < 90 cm/s.)
#   3. PC_cont: pearsonr on those samples.
#   4. PC_bin: the regression's speed bins (dunn_bin_table: 4 cm/s from 4 cm/s,
#      [4, 8), [8, 12), ..., open-ended), median per bin, the regression's
#      sparse-bin rule (bins with < 0.2 % of the file's moving samples dropped,
#      dunn_mark_sparse_bins), >= DUNN_MIN_FIT_BINS (3) bins; weighted fit vs.
#      the bin CENTRES (the regression: vs. the bins' median speed), weights =
#      samples per bin; line drawn over the kept bins' centres.
# DIFFERENCES from the place-cell code (user's choices, 14 Dec 2026):
#   * no circular-shift shuffle (and so no parametric p < 0.05 gate before it);
#     significance from the parametric test of each strategy;
#   * a file is significant if p < PC_ALPHA / k, k = the files of its recording
#     fitted for that measure and strategy (Bonferroni, as the Dunn analysis).
# Measures (PC_MEASURES): Frequency, PowerAbsdB (dB re 1 uV^2), Power (uV^2).
# Output -> OUTPUT_DIR / PC_bin / PC_bin_fits.xlsx and OUTPUT_DIR / PC_cont /
# PC_cont_fits.xlsx: one sheet per measure, one row per file; and in each folder
# the Dunn-style summary figures of that strategy (run_pc_summary_figures, the
# figure code of section "Summary figures over all files" with pc_figure_spec;
# user's choices, 14 Dec 2026): all three measures; points = the smoothed
# samples (coloured: in the fit, 4-90 cm/s; gray: outside); each file's line
# drawn over its fitted (smoothed) speed range, min to max:
#   PC_<bin|cont>_AllFiles.png, PC_<bin|cont>_AllFiles_ByAnimal.png,
#   FileSlopes_<measure>.png/.xlsx (t-test / Wilcoxon / LMM on the slopes),
#   IndividualCorrel_PercentPositive.png,
#   IndividualCorrel_AllMeasuresSignificant.png/.xlsx (files significant for
#   all three measures, by sign combination),
#   IndividualCorrel_AllFilesSignificant.png/.xlsx, IndividualCorrel_per_file.xlsx.

# (PlaceCell_Main_v22.py is imported as `pc` in section "Smoothing of the time
# bins", above the Dunn section.)
PC_BIN_DIR = OUTPUT_DIR / 'PC_bin'
PC_CONT_DIR = OUTPUT_DIR / 'PC_cont'
# Speed rules = the regression's (user's choice, 17 Dec 2026): in the fit if
# smoothed speed >= DUNN_MIN_SPEED_CMS (4 cm/s; place-cell code: > 1 cm/s), the
# regression's upper cut (DUNN_SPEED_UPPER_PCTILE; None = none; place-cell
# code: < 90 cm/s), its bins (DUNN_SPEED_BIN_WIDTH_CMS from DUNN_MIN_SPEED_CMS,
# open-ended: [4, 8), [8, 12), ...) and its sparse-bin rule and minimum bins.
PC_SPEED_MIN_CMS = DUNN_MIN_SPEED_CMS          # 4 cm/s (place-cell code: 1 cm/s)
PC_SPEED_BIN_CMS = DUNN_SPEED_BIN_WIDTH_CMS    # 4 cm/s (place-cell code: 4 cm/s too)
PC_SPEED_SMOOTH_S = SMOOTH_S                   # 0.3 s Gaussian sigma (every analysis, see smooth_time_bins)
PC_SPEED_MIN_BIN_FRAC = pc.SPEED_MIN_BIN_FRAC  # 0.2 % of the moving samples
# the Dunn fit uses the same sparse-bin rule (DUNN_MIN_BIN_FRAC, set above pc's import)
assert np.isclose(DUNN_MIN_BIN_FRAC, PC_SPEED_MIN_BIN_FRAC), \
    f'DUNN_MIN_BIN_FRAC {DUNN_MIN_BIN_FRAC} != place-cell SPEED_MIN_BIN_FRAC {PC_SPEED_MIN_BIN_FRAC}'
PC_MIN_FIT_POINTS = 3                          # PC_cont: fewer samples in the fit -> not fitted
PC_SMOOTH_SIGMA_BINS = SMOOTH_SIGMA_BINS       # sigma in time bins (1.2)
PC_GAP_TOL_S = GAP_TOL_S
PC_ALPHA = 0.05                                # Bonferroni-split over the k fitted files of a recording
# (column, unit)
PC_MEASURES = [
    ("Frequency", "Hz"),
    ("PowerAbsdB", "dB re 1 uV^2"),
    ("Power", "uV^2"),
]
_PC_NAN_FIT = {"r": np.nan, "r2": np.nan, "p": np.nan, "slope": np.nan, "intercept": np.nan}
_PC_COLUMNS = ["Animal", "Recording", "Session", "measure", "unit", "r", "r2", "p", "slope",
               "intercept", "k_files", "alpha", "significant", "class", "n_samples_in_range",
               "n_speed_bins_fit", "fit_speed_min_cms", "fit_speed_max_cms", "n_time_bins_file", "n_runs"]
# (column, title, y label, unit) of the summary figures (all PC_MEASURES)
PC_FIG_MEASURES = [
    ("Frequency", "Theta frequency", "Frequency (Hz)", "Hz"),
    ("PowerAbsdB", "Theta power (dB)", "Power (dB re 1 µV²)", "dB"),
    ("Power", "Theta power (µV²)", "Power (µV²)", "µV²"),
]


def pc_fit_continuous(speed_valid, y_valid):
    """PC_cont: Pearson r of the smoothed speed and theta samples (place-cell
    time-domain speed score); slope / intercept of the OLS line (wls_linregress
    with every sample weight 1: one point per sample, so nothing to weight;
    its slope t-test p equals the Pearson p)."""
    r, p = pearsonr(speed_valid, y_valid)
    lr = wls_linregress(speed_valid, y_valid)
    return {"r": float(r), "r2": float(r) ** 2, "p": float(p),
            "slope": lr["slope"], "intercept": lr["intercept"]}


def pc_bin_table(rows, col):
    """PC_bin speed bins of one file's rows in the fit (dunn_split_file): the
    regression's bins (dunn_bin_table: DUNN_SPEED_BIN_WIDTH_CMS bins from
    DUNN_MIN_SPEED_CMS, open-ended) and sparse-bin rule (dunn_mark_sparse_bins,
    share of the file's moving samples), plus each bin's centre (PC_bin's x),
    sample count n and kept = in the fit. Only bins holding samples are listed."""
    t = dunn_mark_sparse_bins(dunn_bin_table(rows, col))
    t["centre"] = 0.5 * (t["bin_lo_cms"] + t["bin_hi_cms"])
    t["n"] = t["n_epochs"]
    t["kept"] = t["in_fit"].astype(bool)
    return t


def pc_fit_binned(rows, col):
    """PC_bin: the place-cell binned fit on the regression's bins -- median per
    speed bin, sparse bins dropped, count-weighted fit vs. the bin centres
    (wls_linregress, weights = samples per bin; the same formulas as
    pc._weighted_linregress); >= DUNN_MIN_FIT_BINS kept bins.
    Returns (fit dict, number of speed bins fitted, bin table)."""
    t = pc_bin_table(rows, col)
    k = t[t["kept"]]
    if len(k) < DUNN_MIN_FIT_BINS:
        return dict(_PC_NAN_FIT), len(k), t
    reg = wls_linregress(k["centre"].to_numpy(), k["median"].to_numpy(), k["n"].to_numpy())
    if not np.isfinite(reg["slope"]):
        return dict(_PC_NAN_FIT), len(k), t
    return ({"r": reg["rvalue"], "r2": reg["r2"], "p": reg["pvalue"],
             "slope": reg["slope"], "intercept": reg["intercept"]}, len(k), t)


def pc_fit_file(g, col):
    """Both strategies for one file `g` (its smoothed time-bin rows,
    smooth_time_bins) and measure `col`. The samples in the fit are the
    regression's (dunn_split_file: smoothed speed >= DUNN_MIN_SPEED_CMS, its
    upper cut if any) with a finite `col`. Returns (PC_bin row, PC_cont row).
    fit_speed_min_cms / fit_speed_max_cms, over which the figures draw the
    file's line: PC_bin = the kept bins' centres, PC_cont = the samples'
    speeds."""
    fit_rows, _imm, _above, _cut = dunn_split_file(g)
    rows = fit_rows.dropna(subset=[col])
    n = len(rows)
    base = {"n_time_bins_file": len(g), "n_runs": int(g["Run"].max() + 1) if len(g) else 0,
            "n_samples_in_range": n, "fit_speed_min_cms": np.nan, "fit_speed_max_cms": np.nan}
    bin_row = {**base, **_PC_NAN_FIT, "n_speed_bins_fit": 0}
    cont_row = {**base, **_PC_NAN_FIT}
    if n < PC_MIN_FIT_POINTS:
        return bin_row, cont_row
    sv = rows["Speed"].to_numpy(dtype=float)
    yv = rows[col].to_numpy(dtype=float)
    if np.std(sv) == 0 or np.std(yv) == 0:
        return bin_row, cont_row
    cont_row.update(pc_fit_continuous(sv, yv), fit_speed_min_cms=float(sv.min()),
                    fit_speed_max_cms=float(sv.max()))
    fit, n_fit_bins, t = pc_fit_binned(rows, col)
    bin_row.update(fit, n_speed_bins_fit=n_fit_bins)
    kept = t[t["kept"]]
    if len(kept):
        bin_row.update(fit_speed_min_cms=float(kept["centre"].min()),
                       fit_speed_max_cms=float(kept["centre"].max()))
    return bin_row, cont_row


def pc_add_significance(fits):
    """k (fitted files of the recording, per measure), alpha = PC_ALPHA / k,
    significant = p < alpha, and the sign class (dunn_class, by slope sign)."""
    fitted = fits["p"].notna()
    fits["k_files"] = fitted.groupby([fits["Recording"], fits["measure"]]).transform("sum").astype(int)
    fits["alpha"] = np.where(fits["k_files"] > 0, PC_ALPHA / fits["k_files"].clip(lower=1), np.nan)
    fits["significant"] = fitted & (fits["p"] < fits["alpha"])
    fits["class"] = [dunn_class(s, sig) for s, sig in zip(fits["slope"], fits["significant"])]
    return fits


def pc_per_file(df):
    """(PC_bin fits, PC_cont fits, smoothed samples): fits = one row per file
    and PC_MEASURES measure; samples = every time bin with its smoothed Speed
    and smoothed PC_MEASURES values (plus Session, Recording, Animal, Time), the
    points the fits use. `df`: per-time-bin rows (Session, Recording, Animal,
    Time, Speed, Frequency, Power), smoothed here if not yet (smooth_time_bins)."""
    d = smooth_time_bins(df)
    bin_rows, cont_rows = [], []
    for ses, g in d.groupby("Session", sort=True):
        meta = {"Animal": g["Animal"].iloc[0], "Recording": g["Recording"].iloc[0], "Session": ses}
        for col, unit in PC_MEASURES:
            b, c = pc_fit_file(g, col)
            bin_rows.append({**meta, "measure": col, "unit": unit, **b})
            cont_rows.append({**meta, "measure": col, "unit": unit, **c})
    samples = d[["Time", "Speed"] + [col for col, _unit in PC_MEASURES] + ["Animal", "Recording", "Session"]]
    return (pc_add_significance(pd.DataFrame(bin_rows)), pc_add_significance(pd.DataFrame(cont_rows)),
            samples.reset_index(drop=True))


def save_pc_fits(fits, out_path):
    """One sheet per PC_MEASURES measure, one row per file."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(out_path) as xw:
        for col, _unit in PC_MEASURES:
            f = fits[fits["measure"] == col]
            f[[c for c in _PC_COLUMNS if c in f.columns]].to_excel(xw, sheet_name=col, index=False)
    print(f'Saved {out_path}')


def pc_figure_spec(strategy):
    """dunn_figure_spec for the summary figures of 'bin' (PC_bin) or 'cont'
    (PC_cont) results."""
    smooth = f"0.25 s ACG theta time bins, {smooth_txt()}"
    spd = "smoothed speed" if speed_smoothed() else "speed"
    rng_txt = f"{spd} ≥ {PC_SPEED_MIN_CMS:g} cm/s, {dunn_upper_cut_text()}"
    sig_txt = f"Black outline: file p < {PC_ALPHA:g} / k, k = fitted files of its recording."
    if strategy == "bin":
        fit_txt = (f"count-weighted least squares through the medians of its {PC_SPEED_BIN_CMS:g} cm/s speed bins "
                   f"(the regression's bins, from {PC_SPEED_MIN_CMS:g} cm/s; bins with < "
                   f"{100 * PC_SPEED_MIN_BIN_FRAC:g}% of the file's moving samples dropped; ≥ {DUNN_MIN_FIT_BINS} "
                   f"bins) vs. the bin centres, drawn over the kept bins' centres; p = weighted Pearson r test "
                   f"(PlaceCell_Main_v22 binned speed score, no shuffle)")
        names = dict(line_name="file weighted fit line", method_name="place-cell binned method, PC_bin",
                     short_name="Place-cell binned method (PC_bin)", slope_name="weighted-fit slope")
    else:
        fit_txt = ("OLS line through its samples; p = Pearson r test of the samples (PlaceCell_Main_v22 "
                   "time-domain speed score, no shuffle)")
        names = dict(line_name="file OLS line", method_name="place-cell continuous method, PC_cont",
                     short_name="Place-cell continuous method (PC_cont)", slope_name="Pearson-test")

    def all_files_lines(n_out):
        return [
            f"Points: {smooth}. Coloured: in the fits ({rng_txt}), light colour of "
            f"the file's animal; gray: {spd} < {PC_SPEED_MIN_CMS:g} cm/s, not in the fits.",
            f"Lines: one per file, {fit_txt}; drawn over the file's fitted speed range. {sig_txt}",
            "Points outside the y-axis: " + ", ".join(n_out) + ".",
        ]
    percent_lines = [
        f"Per file: {fit_txt}; samples {smooth}, {rng_txt}; < {PC_MIN_FIT_POINTS} samples: not fitted.",
        f"A file is significant if p < {PC_ALPHA:g} / k (k = fitted files of its recording); "
        "unit = file: every file counted on its own; sign = sign of the file's own slope.",
    ]
    spec = {
        "measures": PC_FIG_MEASURES,
        "speed_lines": [PC_SPEED_MIN_CMS],
        "gray_label": f"< {PC_SPEED_MIN_CMS:g} cm/s (not in the fits)",
        "all_files_lines": all_files_lines,
        "percent_lines": percent_lines,
        **names,
    }
    if strategy == "bin":
        # IndividualCorrel_PercentPositive.png of PC_bin (v14, 15 Dec 2026, user's
        # request): one power only, the dB one of Dunn et al. (10*log10 of the
        # uV^2 power per time bin, before smoothing); the uV^2 fits stay in
        # PC_bin_fits.xlsx and the other figures
        spec["percent_measures"] = [m for m in PC_FIG_MEASURES if m[0] != "Power"]
        spec["percent_lines"] = percent_lines + [
            "Theta power in dB re 1 µV² = 10·log10(power in µV²) of every 0.25 s time bin"
            + (", then smoothed" if theta_smoothed() else "") + " (the Dunn et al. power scale)."]
    return spec


def pc_figure_fits(fits):
    """PC fits with the column names of the summary figures (beta1, pvalue)."""
    return fits.rename(columns={"slope": "beta1", "p": "pvalue"})


def pc_split_samples(samples):
    """(samples in the fits, samples below the mobility cut), split as the
    regression's (dunn_split_epochs)."""
    return dunn_split_epochs(samples)


def run_pc_summary_figures(samples, fits, out_dir, strategy):
    """Dunn-style summary figures (run_dunn_summary_figures) of one strategy's
    fits ('bin' or 'cont') -> `out_dir`: PC_<strategy>_AllFiles*.png,
    FileSlopes_<measure>, IndividualCorrel_PercentPositive,
    IndividualCorrel_AllMeasuresSignificant, IndividualCorrel_AllFilesSignificant,
    IndividualCorrel_per_file.xlsx. Points = the smoothed samples."""
    run_dunn_summary_figures(None, pc_figure_fits(fits), out_dir, spec=pc_figure_spec(strategy),
                             epochs=pc_split_samples(samples), prefix=f"PC_{strategy}")


def run_pc_speed_theta(df, bin_dir=None, cont_dir=None, figures=True):
    """Place-cell speed-modulation method on the per-time-bin rows `df`:
    PC_bin fits (+ summary figures) -> `bin_dir` (default PC_BIN_DIR), PC_cont
    fits (+ summary figures) -> `cont_dir` (default PC_CONT_DIR).
    Returns (PC_bin fits, PC_cont fits, smoothed samples)."""
    bin_dir = Path(bin_dir) if bin_dir is not None else PC_BIN_DIR
    cont_dir = Path(cont_dir) if cont_dir is not None else PC_CONT_DIR
    fits_bin, fits_cont, samples = pc_per_file(df)
    save_pc_fits(fits_bin, bin_dir / 'PC_bin_fits.xlsx')
    save_pc_fits(fits_cont, cont_dir / 'PC_cont_fits.xlsx')
    for name, fits in (("PC_bin ", fits_bin), ("PC_cont", fits_cont)):
        for col, _unit in PC_MEASURES:
            f = fits[fits["measure"] == col]
            counts = f["class"].value_counts()
            txt = ', '.join(f'{c}: {counts.get(c, 0)}' for c, _ in DUNN_SIGN_CLASSES)
            print(f'  {name} {col}: {int(f["p"].notna().sum())}/{len(f)} files fitted; {txt}')
    if figures:
        run_pc_summary_figures(samples, fits_bin, bin_dir, "bin")
        run_pc_summary_figures(samples, fits_cont, cont_dir, "cont")
    return fits_bin, fits_cont, samples


# %% ==================== Per-file overview figures (v14) ============================
#
# One PNG per .ncs file -> DUNN_DIR / PerFile / <file>.png (v14, 15 Dec 2026,
# user's request): three sections, top to bottom --
#   1. the Dunn et al. Fig. 3 per-file fit (plot_dunn_file);
#   2. the place-cell binned fit, PC_bin, of the same measures (plot_pc_bin_file):
#      the smoothed samples, each PC_SPEED_BIN_CMS bin's median +/- IQR (kept /
#      dropped as sparse) and the weighted line, with slope, r, R^2 and p;
#   3. the file's ACG epochs (plot_acg_file), laid out as the ACG script's
#      plot_freq_peakrange_by_movement with theta_only=True (Mobility /
#      Immobility / Merged): frequency vs. normalised autocorrelogram peak
#      range of the accepted theta epochs, marginal histograms, centroids.
#      Speed is coloured in discrete bands (FILE_ACG_MOVING_BANDS /
#      FILE_ACG_IMMOBILE_BANDS) and every marginal-histogram bar is stacked by
#      band. The ACG script colours speed on a continuous 0-50 cm/s scale and
#      each bar by its epochs' mean speed; most moving epochs are 4-15 cm/s and
#      every bar's mean speed is about the same, so speed differences were not
#      visible.
# Each section is drawn as its own figure; the three are stacked into one image.

# Moving bands are narrow at the slow end, where most epochs are (ACG moving
# epochs, all files: median 9.3, 90th percentile 27 cm/s).
FILE_ACG_MOVING_BANDS = [4, 6, 8, 10, 12, 16, 20, 30]    # cm/s band edges; one more band >= the last edge
FILE_ACG_IMMOBILE_BANDS = [0, 1, 2, 3, 4]                # cm/s band edges (immobile: median speed <= 4)
FILE_FIG_DPI = 150


def _speed_bands(edges, cmap_name, over, cmap_range=(0.0, 1.0)):
    """(colours, labels) of the speed bands of `edges`; with `over`, one more
    band at or above the last edge."""
    n = len(edges) - 1 + int(over)
    colors = [plt.get_cmap(cmap_name)(v) for v in np.linspace(*cmap_range, n)]
    labels = [f"{a:g}–{b:g}" for a, b in zip(edges[:-1], edges[1:])]
    if over:
        labels.append(f"≥ {edges[-1]:g}")
    return colors, labels


def _speed_band_index(speed, edges, n_bands):
    """Band of every speed (bands from _speed_bands; values past the ends are
    put in the first / last band)."""
    return np.clip(np.digitize(np.asarray(speed, dtype=float), edges) - 1, 0, n_bands - 1)


def _band_colorbar(fig, cax, colors, labels, title):
    """Discrete colorbar: one block per speed band, labelled with its range."""
    from matplotlib.colors import BoundaryNorm, ListedColormap
    from matplotlib.cm import ScalarMappable
    n = len(colors)
    sm = ScalarMappable(norm=BoundaryNorm(np.arange(n + 1), n), cmap=ListedColormap(colors))
    cb = fig.colorbar(sm, cax=cax, ticks=np.arange(n) + 0.5)
    cb.set_ticklabels(labels)
    cb.ax.tick_params(labelsize=7, length=0)
    cb.set_label(title, fontsize=7)
    return cb


def plot_acg_file(ep, suptitle=None):
    """ACG section of the per-file figure: `ep` = the file's rows of the ACG
    epoch table (ACG_EPOCHS_PARQUET). Three panel groups (Mobility, Immobility,
    Merged) of frequency vs. normalised peak range of the accepted theta epochs,
    coloured by speed band, with stacked marginal histograms (theta band, 0.5 Hz
    bins; peak range, 0.04 bins), the movement centroids (acg.compute_group_centroids)
    and, below, the file's non-theta rejection counts. Returns the figure."""
    ep = ep.copy()
    ep["skipped"] = ep["skipped"].astype(bool)
    ep["skipped_outofband"] = ep["skipped_outofband"].astype(bool)
    theta = ep[~ep["skipped"] & np.isfinite(ep["peakrangenorm"]) & ep["movement"].isin(["moving", "immobile"])]
    # moving: viridis (blue-green-yellow); immobile: a red-orange scale, so the two
    # stay apart in the Merged panel (magma's slow end matched viridis' dark purple)
    mov_colors, mov_labels = _speed_bands(FILE_ACG_MOVING_BANDS, "viridis", over=True, cmap_range=(0.12, 1.0))
    imm_colors, imm_labels = _speed_bands(FILE_ACG_IMMOBILE_BANDS, "OrRd", over=False, cmap_range=(0.35, 0.95))
    groups = {
        "moving": dict(rows=theta[theta["movement"] == "moving"], edges=FILE_ACG_MOVING_BANDS,
                       colors=mov_colors, labels=mov_labels, edge="none", lw=0, size=14, alpha=0.8, z=3,
                       cbar="moving speed\n(cm s$^{-1}$)"),
        "immobile": dict(rows=theta[theta["movement"] == "immobile"], edges=FILE_ACG_IMMOBILE_BANDS,
                         colors=imm_colors, labels=imm_labels, edge="#FFB3BA", lw=0.6, size=16, alpha=1.0,
                         z=2, cbar="immobile speed\n(cm s$^{-1}$)"),
    }
    for gr in groups.values():
        gr["band"] = _speed_band_index(gr["rows"]["median_speed_cms"], gr["edges"], len(gr["colors"]))
    lo, hi = acg.ACG_FREQ_RANGE
    freq_bins = np.arange(lo, hi + acg.FREQ_PLOT_BIN_HZ / 2, acg.FREQ_PLOT_BIN_HZ)
    pr_bins = np.linspace(0, 1, 26)
    centroids = (acg.compute_group_centroids(theta) if len(theta)
                 else pd.DataFrame(columns=["movement", "freq_centroid", "peakrangenorm_centroid", "n"]))
    cent_colors = {"moving": plt.get_cmap("viridis")(0.8), "immobile": "#FF1493"}

    fig = plt.figure(figsize=(15.5, 4.8))
    outer = fig.add_gridspec(1, 3, wspace=0.62)
    main_axes, right_axes = [], []
    handles, labels = [], []
    for col, (mode, title) in enumerate((("moving", "Mobility"), ("immobile", "Immobility"),
                                         ("both", "Merged"))):
        shown = ["immobile", "moving"] if mode == "both" else [mode]    # immobile drawn first, under
        sub = outer[0, col].subgridspec(2, 3, width_ratios=(4, 1, acg.CBAR_WIDTH_RATIO),
                                        height_ratios=(1, 4), wspace=0.05, hspace=0.05)
        ax_main = fig.add_subplot(sub[1, 0])
        ax_top = fig.add_subplot(sub[0, 0], sharex=ax_main)
        ax_right = fig.add_subplot(sub[1, 1], sharey=ax_main)
        bot_f = np.zeros(len(freq_bins) - 1)
        bot_p = np.zeros(len(pr_bins) - 1)
        for gname in shown:
            gr = groups[gname]
            rows = gr["rows"]
            if len(rows):
                ax_main.scatter(rows["freq"], rows["peakrangenorm"], s=gr["size"],
                                c=[gr["colors"][b] for b in gr["band"]], edgecolors=gr["edge"],
                                linewidths=gr["lw"], alpha=gr["alpha"], zorder=gr["z"])
            for b, color in enumerate(gr["colors"]):
                in_b = rows[gr["band"] == b]
                cf, _ = np.histogram(in_b["freq"], bins=freq_bins)
                cp, _ = np.histogram(in_b["peakrangenorm"], bins=pr_bins)
                ax_top.bar(0.5 * (freq_bins[:-1] + freq_bins[1:]), cf, width=np.diff(freq_bins), bottom=bot_f,
                           color=color, edgecolor="white", linewidth=0.3)
                ax_right.barh(0.5 * (pr_bins[:-1] + pr_bins[1:]), cp, height=np.diff(pr_bins), left=bot_p,
                              color=color, edgecolor="white", linewidth=0.3)
                bot_f += cf
                bot_p += cp
        for _, c in centroids[centroids["movement"].isin(shown)].iterrows():
            ax_main.scatter(c["freq_centroid"], c["peakrangenorm_centroid"], marker="D", s=90,
                            facecolor=cent_colors[c["movement"]], edgecolor="black", linewidth=1, zorder=5,
                            label=f"{c['movement']} centroid: {c['freq_centroid']:.2f} Hz, "
                                  f"peak range {c['peakrangenorm_centroid']:.2f} (n = {int(c['n'])})")
        n_shown = sum(len(groups[gname]["rows"]) for gname in shown)
        ax_top.set_title(f"{title} (n = {n_shown} theta epochs)", fontsize=10)
        ax_main.set_xlim(lo, hi)
        ax_main.set_ylim(0, 1)
        ax_main.set_xlabel("Frequency (Hz)")
        ax_main.set_ylabel("Autocorr. peak range")
        ax_top.set_ylabel("Count")
        ax_top.tick_params(labelbottom=False)
        ax_right.tick_params(labelleft=False)
        ax_right.set_xlabel("Count")
        acg._count_axis_on_top(ax_right)
        if not n_shown:
            ax_main.text(0.5, 0.5, "no theta epochs", transform=ax_main.transAxes, ha="center",
                         va="center", color="0.4")
        cb_order = [g for g in ("moving", "immobile") if g in shown]
        slots = sub[1, 2].subgridspec(len(cb_order), 1, hspace=0.35)
        for i, gname in enumerate(cb_order):
            gr = groups[gname]
            _band_colorbar(fig, fig.add_subplot(slots[i, 0]), gr["colors"], gr["labels"], gr["cbar"])
        main_axes.append(ax_main)
        right_axes.append(ax_right)
        if mode == "both":
            handles, labels = ax_main.get_legend_handles_labels()

    n_tot = len(ep)
    rej = ep["skipped_outofband"]
    parts = []
    for mv, name in (("immobile", "immobility"), ("moving", "mobility")):
        m = ep["movement"] == mv
        parts.append(f"{name} {int((rej & m).sum())}/{int(m.sum())} "
                     f"({100 * (rej & m).sum() / max(int(m.sum()), 1):.1f}%)")
    notes = "\n".join([
        f"ACG 1 s epochs of this file ({acg.__name__}): {n_tot} passed the rejection steps; "
        f"{len(theta)} theta epochs (ED_min sinusoid in {lo:g}–{hi:g} Hz) shown: "
        f"{len(groups['moving']['rows'])} moving, {len(groups['immobile']['rows'])} immobile "
        f"(moving = epoch median speed > {acg.SPEED_THRESH_CMS:g} cm/s).",
        f"Non-theta rejected: {int(rej.sum())}/{n_tot} ({100 * rej.sum() / max(n_tot, 1):.1f}%); "
        f"of the epochs in each movement state: {parts[0]}, {parts[1]}.",
        "Colours: epoch median speed in discrete bands (colorbars); every histogram bar is stacked by band. "
        "Diamonds: mean frequency and mean peak range of the theta epochs of each movement state.",
    ])
    acg._legend_and_notes_below(fig, main_axes + right_axes, main_axes + right_axes, handles, labels,
                                notes=notes, ncol=max(len(handles), 1), notes_fontsize=8)
    if suptitle:
        fig.suptitle(suptitle, fontsize=11, y=1.0)
    return fig


def plot_pc_bin_file(samp, pfits, suptitle=None):
    """PC_bin section of the per-file figure: one panel per DUNN_MEASURES measure.
    `samp`: the file's smoothed samples (pc_per_file); `pfits`: its PC_bin fit
    rows. Points: the smoothed samples, split as the regression's
    (dunn_split_file; black: in the fit, gray: below the mobility cut);
    orange: median +/- IQR of each kept speed bin (blue: dropped as sparse), at
    the bin centre; green (significant) or pink-red: the weighted line through
    the kept bin medians (pc_fit_binned) over the kept bins' centres. Returns
    the figure."""
    n = len(DUNN_MEASURES)
    fig, axes = plt.subplots(1, n, figsize=(4.8 * n, 4.4))
    axes = np.atleast_1d(axes)
    fit_rows, imm_rows, _above, _cut = dunn_split_file(samp)
    sv = samp["Speed"].to_numpy(dtype=float)
    x_max = max(np.nanmax(sv), PC_SPEED_MIN_CMS) if np.isfinite(sv).any() else PC_SPEED_MIN_CMS
    outside, counts = [], []
    f0 = None
    for ax, (col, title, ylabel, unit) in zip(axes, DUNN_MEASURES):
        f = pfits[pfits["measure"] == col].iloc[0]
        f0 = f if f0 is None else f0
        yi = imm_rows[["Speed", col]].dropna()
        yf = fit_rows[["Speed", col]].dropna()
        ax.scatter(yi["Speed"], yi[col], s=DUNN_EPOCH_SIZE, color=DUNN_IMMOBILE_COLOR, linewidths=0,
                   alpha=DUNN_EPOCH_ALPHA, rasterized=True, zorder=1)
        ax.scatter(yf["Speed"], yf[col], s=DUNN_EPOCH_SIZE, color="black", linewidths=0,
                   alpha=DUNN_EPOCH_ALPHA, rasterized=True, zorder=2)
        t = pc_bin_table(yf, col)
        kept = t[t["kept"]]
        sparse = t[~t["kept"]]
        for part, color in ((kept, DUNN_BOX_COLOR), (sparse, DUNN_SPARSE_COLOR)):
            if len(part):
                ax.errorbar(part["centre"], part["median"],
                            yerr=[part["median"] - part["p25"], part["p75"] - part["median"]],
                            fmt="o", ms=4.5, color=color, mec="black", mew=0.5, elinewidth=1.3,
                            capsize=2, zorder=4)
        y_extra = list(t["p25"].dropna()) + list(t["p75"].dropna())
        if np.isfinite(f["slope"]) and len(kept):
            xs = np.array([kept["centre"].min(), kept["centre"].max()])
            ys = f["intercept"] + f["slope"] * xs
            ax.plot(xs, ys, color=fit_line_color(f["significant"]), linewidth=2.5, zorder=5,
                    solid_capstyle="round")
            y_extra += list(ys)
            star = "  *" if f["significant"] else ""
            ax.set_title(f"{title}\nβ₁ = {_fmt_e(f['slope'])},  r = {f['r']:.2f},  R² = {f['r2']:.2f},  "
                         f"p = {_fmt_e(f['p'])}{star}", fontsize=10)
        else:
            ax.set_title(f"{title}\nnot fitted ({int(f['n_speed_bins_fit'])} speed bin(s) "
                         f"< {DUNN_MIN_FIT_BINS})", fontsize=10)
        counts.append(f"{title} {int(f['n_samples_in_range'])} samples, {int(f['n_speed_bins_fit'])} bins fitted, "
                      f"{len(sparse)} sparse bin(s) dropped ({int(sparse['n'].sum()) if len(sparse) else 0} samples)")
        ax.axvline(PC_SPEED_MIN_CMS, color="#707070", linestyle=":", linewidth=1, zorder=0)
        vals = pd.concat([yi[col], yf[col]]).to_numpy(dtype=float)
        if len(vals):
            lo, hi = np.percentile(vals, DUNN_YLIM_PCTILE)
            if y_extra:
                lo, hi = min(lo, *y_extra), max(hi, *y_extra)
            pad = 0.05 * (hi - lo) if hi > lo else 1.0
            ax.set_ylim(lo - pad, hi + pad)
            outside.append(f"{title} {int(((vals < lo - pad) | (vals > hi + pad)).sum())}")
        ax.set_xlim(0, x_max + 1)
        ax.set_xlabel(speed_axis_label(), fontsize=11)
        ax.set_ylabel(theta_axis_label(ylabel), fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)

    k_txt = (f"p < {PC_ALPHA:g}/k = {f0['alpha']:.3g} (k = {int(f0['k_files'])} fitted file(s) of the recording)"
             if np.isfinite(f0["alpha"]) else "no fitted file in the recording")
    note = "\n".join([
        f"Points: 0.25 s ACG theta time bins; {smooth_txt()}. Black: speed ≥ {PC_SPEED_MIN_CMS:g} cm/s "
        f"({dunn_upper_cut_text()}), in the fit; gray: < {PC_SPEED_MIN_CMS:g} cm/s, not in the fit.",
        f"Orange: median ± IQR of each {PC_SPEED_BIN_CMS:g} cm/s bin from {PC_SPEED_MIN_CMS:g} cm/s (the "
        f"regression's bins), at the bin centre; blue: bins with < {100 * PC_SPEED_MIN_BIN_FRAC:g}% of the "
        f"moving samples, dropped. Line: weighted "
        f"least-squares fit through the kept bin medians (weights = samples per bin); r = weighted Pearson r "
        f"(PlaceCell_Main_v22 binned speed score, no shuffle).",
        f"{'; '.join(counts)}.",
        f"* and green line: significant, {k_txt}; red line: not significant.  "
        f"Samples outside the y-axis: {', '.join(outside)}.",
    ])
    if suptitle:
        fig.suptitle(suptitle, fontsize=10, y=1.02)
    fig.tight_layout()
    fig.text(0.5, -0.01, note, ha="center", va="top", fontsize=7.5, linespacing=1.4)
    return fig


def _figure_image(fig, dpi=FILE_FIG_DPI):
    """`fig` rendered (bbox_inches='tight') to a PIL RGB image; the figure is closed."""
    import io
    from PIL import Image
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight", pad_inches=0.15, facecolor="white")
    plt.close(fig)
    buf.seek(0)
    return Image.open(buf).convert("RGB")


def _stack_images(images, out_path, gap=36):
    """Images centred one under the other, a gray rule between them -> `out_path`."""
    from PIL import Image, ImageDraw
    width = max(im.width for im in images)
    height = sum(im.height for im in images) + gap * (len(images) - 1)
    canvas = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(canvas)
    y = 0
    for k, im in enumerate(images):
        if k:
            yl = y - gap // 2
            draw.line([(int(0.03 * width), yl), (int(0.97 * width), yl)], fill=(160, 160, 160), width=2)
        canvas.paste(im, ((width - im.width) // 2, y))
        y += im.height + gap
    canvas.save(out_path, dpi=(FILE_FIG_DPI, FILE_FIG_DPI))


def plot_file_overview(g, dunn_bins, dunn_fits, out_path, pc_samp=None, pc_fits=None, acg_ep=None):
    """The per-file figure (see the section header): Dunn fit, then PC_bin (if
    `pc_samp` / `pc_fits` are given and non-empty), then the ACG epochs (if
    `acg_ep` is non-empty), stacked -> `out_path`."""
    f0 = dunn_fits.iloc[0]
    head = f"{f0['Animal']}  —  {f0['Recording']}  —  {f0['Session']}"
    images = [_figure_image(plot_dunn_file(
        g, dunn_bins, dunn_fits,
        suptitle=f"{head}\nDunn et al. 2022 Fig. 3 method: WLS through the medians of "
                 f"{DUNN_SPEED_BIN_WIDTH_CMS:g} cm/s speed bins of the 0.25 s epochs"))]
    if pc_samp is not None and pc_fits is not None and len(pc_samp) and len(pc_fits):
        images.append(_figure_image(plot_pc_bin_file(
            pc_samp, pc_fits,
            suptitle=f"Place-cell binned method (PC_bin): weighted fit through the medians of "
                     f"{PC_SPEED_BIN_CMS:g} cm/s speed bins of the samples")))
    if acg_ep is not None and len(acg_ep):
        images.append(_figure_image(plot_acg_file(
            acg_ep, suptitle="ACG theta epochs of this file (1 s epochs): frequency vs. normalised "
                             "autocorrelogram peak range (Dunn et al. 2022 Fig. 4e,h)")))
    _stack_images(images, out_path)


def run_per_file_figures(df, dunn_fits, dunn_bins, pc_fits_bin=None, pc_samples=None, acg_epochs=None,
                         out_dir=None, sessions=None):
    """plot_file_overview for every file (or only `sessions`) -> `out_dir`
    (default DUNN_DIR / PerFile). `df`: per-time-bin rows; `dunn_fits` /
    `dunn_bins`: dunn_per_file; `pc_fits_bin` / `pc_samples`: pc_per_file;
    `acg_epochs`: the ACG epoch table (ACG_EPOCHS_PARQUET). The PC_bin and ACG
    sections are left out when their inputs are None."""
    out_dir = Path(out_dir) if out_dir is not None else DUNN_DIR / "PerFile"
    out_dir.mkdir(parents=True, exist_ok=True)
    d = smooth_time_bins(df)      # SMOOTH_COLUMNS smoothed (no-op if already so)
    if sessions is not None:
        d = d[d["Session"].isin(sessions)]

    def by_session(t):
        return {} if t is None else dict(tuple(t.groupby("Session")))
    fits_by, bins_by = by_session(dunn_fits), by_session(dunn_bins)
    pcf_by, pcs_by, acg_by = by_session(pc_fits_bin), by_session(pc_samples), by_session(acg_epochs)
    n_files = d["Session"].nunique()
    for i, (ses, g) in enumerate(d.groupby("Session", sort=True), start=1):
        plot_file_overview(g, bins_by.get(ses, dunn_bins.iloc[0:0]), fits_by[ses], out_dir / f"{ses}.png",
                           pc_samp=pcs_by.get(ses), pc_fits=pcf_by.get(ses), acg_ep=acg_by.get(ses))
        if i % 25 == 0 or i == n_files:
            print(f'  per-file figures: {i}/{n_files}')
    print(f'Saved {n_files} per-file figures -> {out_dir}')


# %% ==================== Run metadata ===============================================

def _script_path():
    """Absolute path of this script (falls back to the working directory when
    run cell-by-cell/interactively, where __file__ isn't defined)."""
    try:
        return Path(__file__).resolve()
    except NameError:
        return Path(NCS_REPAIR_DIR) / 'ThetaVsSpeed_v15_Unsmoothed.py'


def save_run_metadata(meta_dir=None):
    """Write every setting that determines this script's output (config block
    + hard-coded values used later in the file), the data directory it was
    run on, and the script's name/directory and run time to a 2-column
    (parameter, value) CSV in `meta_dir`, and save a copy of the script
    itself and of the ACG script there, so the results folder records exactly
    how it was made.
    `meta_dir` None: META_DIR."""
    import datetime
    import shutil
    meta_dir = Path(meta_dir) if meta_dir is not None else META_DIR
    script_path = _script_path()
    meta = {
        # ---- provenance ----
        'script_name':              script_path.name,
        'script_dir':               script_path.parent,
        'run_datetime':             datetime.datetime.now().isoformat(timespec='seconds'),
        'data_dir (ROOT_DIR)':      ROOT_DIR,
        'OUTPUT_DIR':               OUTPUT_DIR,
        'OUTPUT_PARQUET':           OUTPUT_PARQUET,
        # ---- mobility variant ----
        'MIN_SPEED_CMS':            f'{MIN_SPEED_CMS} (time bins with {speed_word()} below are excluded from the fits, '
                                    'drawn gray on the per-file figures)',
        'DROP_DUPLICATE_LFP':       DROP_DUPLICATE_LFP,
        'NCS_FILE_LIST_CSV':        NCS_FILE_LIST_CSV,
        'duplicate_signature':      'SHA-1 of ADBitVolts + record timestamp/n_valid/samples, '
                                    'per recording folder; first in natural name order kept',
        'rel_power_denominator':    'ACG theta epochs only (all speeds), samples near clipping excluded',
        # ---- ACG theta epochs ----
        'ACG_MODULE_NAME':          ACG_MODULE_NAME,
        'acg_module_file':          Path(acg.__file__).resolve(),
        'ACG_EPOCHS_PARQUET':       ACG_EPOCHS_PARQUET,
        'acg_EPOCH_SEC':            acg.EPOCH_SEC,
        'acg_FS_ACG':               acg.FS_ACG,
        'acg_ACG_FREQ_RANGE':       acg.ACG_FREQ_RANGE,
        'acg_ACG_REF_BANK':         acg.ACG_REF_BANK,
        'acg_ACG_FREQ_RES':         acg.ACG_FREQ_RES,
        'acg_ACG_BANDPASS_HZ':      acg.ACG_BANDPASS_HZ,
        'acg_REJECT_PARTIAL_RECORD_EPOCHS': acg.REJECT_PARTIAL_RECORD_EPOCHS,
        'acg_REJECT_SATURATED_EPOCHS':      acg.REJECT_SATURATED_EPOCHS,
        'acg_REJECT_DELTATHETA_EPOCHS':     acg.REJECT_DELTATHETA_EPOCHS,
        'acg_MAD_THRESH':           acg.MAD_THRESH,
        'acg_SPEED_THRESH_CMS':     acg.SPEED_THRESH_CMS,
        'theta_epoch_rule':         'kept: epochs process_ncs_for_acg tested with skipped == False (ED_min freq in '
                                    'ACG_FREQ_RANGE); dropped: non-theta epochs and epochs rejected before the test',
        'time_bin_grid':            'bin b = [trace start + b * BINSIZE, + BINSIZE] (inclusive edges, bin_data), '
                                    'in ACG epoch b // (EPOCH_SEC / BINSIZE); bins of theta epochs kept',
        # ---- acquisition ----
        'NATIVE_FS':                NATIVE_FS,
        'lfp_preprocessing':        'LFP_Preprocess.py copy next to each .ncs (<name>_LFPpre_<FS_LFP>Hz.npz): '
                                    'repaired, resampled to FS_LFP, notched; raw 32 kHz samples near the ADC '
                                    'limit for the saturation check',
        'lfp_preprocess_version':   lfp_pre.CACHE_VERSION,
        'ADBitVolts':               'read per file from the .ncs header (-ADBitVolts)',
        'ncs_dtype':                str(ncs_dtype),
        'ncs_samples_used':         'valid samples on a timestamp-anchored grid, gaps up to '
                                    '1 s interpolated (ncs_repair.py)',
        # ---- ADC saturation ----
        'InputRange':               'per-file, from .ncs header (-InputRange, uV)',
        'REJECT_SATURATED_BINS':    REJECT_SATURATED_BINS,
        'SATURATION_TOL_STEPS':     SATURATION_TOL_STEPS,
        'SATURATION_MARGIN_S':      SATURATION_MARGIN_S,
        'saturation_detection':     'raw repaired native-rate trace, before filtering; '
                                    '|uV| >= InputRange - SATURATION_TOL_STEPS * ADBitVolts; '
                                    'mapped to FS_LFP, each clipped run widened by '
                                    'SATURATION_MARGIN_S both sides; time bins overlapping a '
                                    'widened run removed; widened-run samples excluded from TotalPower',
        # ---- LFP cleaning (resample -> notch -> detrend -> low-pass) ----
        'FS_LFP':                   FS_LFP,
        'LINE_HARMONICS':           LINE_HARMONICS,
        'NOTCH_Q':                  NOTCH_Q,
        'detrend_type':             'linear',
        'LOWPASS_CUTOFF_HZ':        LOWPASS_CUTOFF_HZ,
        'LOWPASS_ORDER':            LOWPASS_ORDER,
        # ---- theta band-pass / peak-trough frequency & power ----
        'BANDPASS_CUTOFF':          BANDPASS_CUTOFF,
        'FILTER_ORDER':             FILTER_ORDER,
        'PEAK_THRESH_PC':           PEAK_THRESH_PC,
        'TRIM_DUR':                 TRIM_DUR,
        # ---- binning ----
        'BINSIZE':                  BINSIZE,
        'BIN_AGG_METHOD':           BIN_AGG_METHOD,
        'SPEED_BIN_WIDTH_CMS':      SPEED_BIN_WIDTH_CMS,
        # ---- theta-power normalization ----
        'DB_BASELINE_SPEED_CMS':    DB_BASELINE_SPEED_CMS,
        'REL_POWER_BAND':           REL_POWER_BAND,
        'REL_POWER_FILTER_ORDER':   REL_POWER_FILTER_ORDER,
        'POWER_MEASURES':           [m[0] for m in POWER_MEASURES],
        # ---- tracking ----
        'tracking_csv_columns':     'A=time_us, D=x_cm, E=y_cm',
        'POS_JUMP_THRESH_CMS':      POS_JUMP_THRESH_CMS,
        'POS_SMOOTH_SIGMA_SMP':     POS_SMOOTH_SIGMA_SMP,
        # ---- statistics: Dunn et al. 2022 Fig. 3 method (v12) ----
        'speed_theta_method':       'per .ncs file: WLS (weights = epochs per bin; v12: OLS) of the speed-bin '
                                    'medians of Frequency and '
                                    '10*log10(Power) (dB re 1 uV^2) on the bins\' median speed; points = '
                                    '0.25 s time-bin medians (ACG theta epochs); no group test, slopes '
                                    'described as mean +/- SD',
        'DUNN_DIR':                 DUNN_DIR,
        'speed_theta_group_level':  'per-file slopes described as mean +/- SD (as the paper); the summary '
                                    'figures add t-test / Wilcoxon / LMM on the slopes (not in the paper)',
        'DUNN_MIN_SPEED_CMS':       f'{DUNN_MIN_SPEED_CMS} (moving = speed >= this; paper: > 10 cm/s)',
        'DUNN_SPEED_BIN_WIDTH_CMS': f'{DUNN_SPEED_BIN_WIDTH_CMS} (bins from DUNN_MIN_SPEED_CMS: [4,8), [8,12), ...; '
                                    'all immobile epochs = one gray bin [0, 4))',
        'DUNN_SPEED_UPPER_PCTILE':  (f'{DUNN_SPEED_UPPER_PCTILE} (no upper speed cut: every moving epoch in the fit; '
                                     'v12/v13 and the paper: 90)' if DUNN_SPEED_UPPER_PCTILE is None else
                                     f'{DUNN_SPEED_UPPER_PCTILE} (per file, of its moving speeds; faster epochs dropped)'),
        'DUNN_MIN_BIN_FRAC':        f'{DUNN_MIN_BIN_FRAC} (moving speed bins with fewer than this fraction of the '
                                    'file\'s moving epochs are left out of the fit; = PC_SPEED_MIN_BIN_FRAC)',
        'DUNN_MIN_FIT_BINS':        DUNN_MIN_FIT_BINS,
        'DUNN_ALPHA':               f'{DUNN_ALPHA} (file significant if p < DUNN_ALPHA / k, k = fitted files of '
                                    'its recording, as the paper\'s 0.05/32 channels)',
        'DUNN_WHISKER_PCTILES':     DUNN_WHISKER_PCTILES,
        'DUNN_MEASURES':            [m[0] for m in DUNN_MEASURES],
        'DUNN_YLIM_PCTILE':         DUNN_YLIM_PCTILE,
        # ---- summary figures over all files ----
        'SUMMARY_DIR':              SUMMARY_DIR,
        'summary_slope_tests':      'FileSlopes_<measure>: one-sample t and Wilcoxon on the fitted files\' '
                                    'slopes (files independent) + LMM beta1 ~ 1 + (1 | Recording), REML',
        'DUNN_LINE_COLORS':         DUNN_LINE_COLORS,
        'DUNN_SIG_OUTLINE_W':       f'{DUNN_SIG_OUTLINE_W} pt (black outline of significant files\' lines)',
        'DUNN_ALL_YLIM_PCTILE':     DUNN_ALL_YLIM_PCTILE,
        'DUNN_ALL_XLIM_PCTILE':     DUNN_ALL_XLIM_PCTILE,
        # ---- place-cell speed-modulation method (PC_bin / PC_cont, 14 Dec 2026) ----
        'pc_module_file':           Path(pc.__file__).resolve(),
        'PC_BIN_DIR':               PC_BIN_DIR,
        'PC_CONT_DIR':              PC_CONT_DIR,
        'PC_SPEED_MIN_CMS':         f'{PC_SPEED_MIN_CMS} (= DUNN_MIN_SPEED_CMS: in the fit if {speed_word()} >= this; '
                                    'upper cut = the regression\'s DUNN_SPEED_UPPER_PCTILE; place-cell code: 1-90 cm/s)',
        'PC_SPEED_BIN_CMS':         f'{PC_SPEED_BIN_CMS} (= the regression\'s bins from DUNN_MIN_SPEED_CMS, '
                                    'open-ended; x = bin centre)',
        'PC_SPEED_SMOOTH_S':        f'{PC_SPEED_SMOOTH_S} (Gaussian sigma, = {PC_SMOOTH_SIGMA_BINS:g} time bins)',
        'PC_SPEED_MIN_BIN_FRAC':    PC_SPEED_MIN_BIN_FRAC,
        'PC_MIN_FIT_POINTS':        PC_MIN_FIT_POINTS,
        'PC_GAP_TOL_S':             PC_GAP_TOL_S,
        # ---- per-file overview figures (v14) ----
        'per_file_figure':          'DUNN_DIR/PerFile/<file>.png: Dunn fit, PC_bin fit, the file\'s ACG theta '
                                    'epochs (frequency vs. peak range, Mobility / Immobility / Merged)',
        'FILE_ACG_MOVING_BANDS':    f'{FILE_ACG_MOVING_BANDS} (cm/s; one more band >= the last edge)',
        'FILE_ACG_IMMOBILE_BANDS':  FILE_ACG_IMMOBILE_BANDS,
        'FILE_FIG_DPI':             FILE_FIG_DPI,
        'time_bin_smoothing':       f'every analysis (Dunn, PC_bin, PC_cont, Mobile, dB baseline, figures): '
                                    f'{SMOOTH_COLUMNS} smoothed per file with pc._smooth_1d, sigma {SMOOTH_S} s '
                                    f'(= {SMOOTH_SIGMA_BINS:g} bins), within each unbroken run of time bins '
                                    f'(gap > {GAP_TOL_S} s), never across a gap; unsmoothed values kept as '
                                    '<column>_raw (17 Dec 2026). 19 Dec 2026: theta (Frequency, Power, '
                                    'PowerAbsdB) not smoothed unless in SMOOTH_COLUMNS',
        'pc_bin_test':              'median per speed bin (the regression\'s bins, sparse-bin rule and >= '
                                    'DUNN_MIN_FIT_BINS) vs bin centre, wls_linregress '
                                    '(weights = samples per bin): weighted Pearson r, slope t-test p',
        'pc_cont_test':             'pearsonr of the samples; slope/intercept from wls_linregress '
                                    '(all weights 1 = OLS)',
        'regression_line':          'v13 wls_linregress: beta1 = sum(w(y-y_w)(x-x_w)) / sum(w(x-x_w)^2), '
                                    'beta0 = y_w - beta1 x_w (weighted means); w = 1 gives OLS',
        'pc_shuffle':               'none (no circular-shift shuffle, no parametric gate)',
        'PC_ALPHA':                 f'{PC_ALPHA} (file significant if p < PC_ALPHA / k, k = fitted files of its '
                                    'recording, per measure and strategy)',
        'PC_MEASURES':              [m[0] for m in PC_MEASURES],
        'pc_summary_figures':       'per strategy folder: Dunn-style summary figures, all PC_MEASURES; points = '
                                    'samples (gray below PC_SPEED_MIN_CMS); file line over its kept '
                                    'bins\' centres (PC_bin) or its fitted samples\' speed min-max (PC_cont)',
        # ---- plots ----
        'ANIMAL_COLORS':            ANIMAL_COLORS,
        'figure_dpi':               200,
    }
    meta_dir.mkdir(parents=True, exist_ok=True)
    out_path = meta_dir / 'run_metadata.csv'
    pd.DataFrame({'parameter': list(meta.keys()),
                  'value':     [str(v) for v in meta.values()]}).to_csv(out_path, index=False)
    print(f'Saved run metadata -> {out_path}')

    # this script and the ACG script that gave the theta epochs
    for path in (script_path, Path(acg.__file__).resolve(), Path(lfp_pre.__file__).resolve()):
        if path.is_file():
            shutil.copy2(path, meta_dir)
            print(f'Saved script copy -> {meta_dir / path.name}')
        else:
            print(f'  Script not found at {path} -- no copy saved to {meta_dir}')


# %% ==================== Driver =====================================================

if __name__ == "__main__":
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    save_run_metadata(META_DIR)

    # SMOOTH_COLUMNS (speed only since 19 Dec 2026) smoothed per file, then
    # Mobile, PowerdB, PowerRel; unsmoothed values kept as <column>_raw
    df = smooth_time_bins(process_root_directory(ROOT_DIR))
    df.to_parquet(OUTPUT_PARQUET, index=False)
    print(f'Saved {len(df)} rows -> {OUTPUT_PARQUET}')
    print(f'  {(~df["Mobile"]).mean():.1%} of time bins are < {MIN_SPEED_CMS:g} cm/s {speed_word()} '
          f'(excluded from the fits)')
    save_baseline_coverage(df)

    if df["Session"].nunique() > 0:
        # Dunn et al. 2022 Fig. 3 method, per file (figures per file: below)
        dunn_fits, dunn_bins, _summary = run_dunn_speed_theta(df, plot_files=False)
        # place-cell method: PC_bin / PC_cont, per file
        pc_fits_bin, _pc_fits_cont, pc_samples = run_pc_speed_theta(df)
        # one figure per file: Dunn fit, PC_bin fit, the file's ACG epochs
        run_per_file_figures(df, dunn_fits, dunn_bins, pc_fits_bin, pc_samples,
                             pd.read_parquet(ACG_EPOCHS_PARQUET))
    else:
        print('No sessions processed successfully -- skipping speed vs. theta statistics.')
