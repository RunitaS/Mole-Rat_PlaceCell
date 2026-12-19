"""
Theta frequency/power vs. running speed.

Recursively finds every Neuralynx .ncs LFP file under ROOT_DIR, pairs it with
the tracking .csv in its own folder, cleans the LFP the same way as
ACG_theta_continuity_TT_Thresholded_EDmin_LFPclean_v3.py (resample -> notch ->
detrend -> low-pass), then band-pass filters to theta and estimates
instantaneous frequency/power using the peak-trough interpolation method of
Dunn et al. 2022 (Nature Communications 13:5905, the ferret theta paper) --
a port of the paper's own implementation
(calculate_peak_trough_signal_parameters.m / findMinMax.m /
clean_peaks_and_troughs.m, Toolbox/Signal-processing/,
https://github.com/slsdunn/theta-paper-code), binned against running speed
computed from the cleaned tracking position.

Before the mixed-model statistics, the per-time-bin (BINSIZE) Frequency/Power
values are further aggregated into 4 cm/s-wide speed bins per session
(representative Frequency/Power per bin -- see aggregate_by_speed_bin), and
the random-intercept LMM is fit with each bin's center speed as the predictor,
i.e. one value per speed bin actually visited per session rather than
thousands of highly autocorrelated time samples. The representative value used for every bin (both the per-time-bin
aggregation and the per-speed-bin aggregation) is controlled by the
BIN_AGG_METHOD config option -- 'median' or 'mean'.

Theta power is analysed three ways (see add_normalized_power), each with its
own mixed-model / per-session-OLS figures:
  * Power    -- no normalization, squared envelope in uV^2;
  * PowerdB  -- decibel baseline normalization, 10*log10(P / B), B = the
                session's representative power while running at
                DB_BASELINE_SPEED_CMS (Cohen 2014, Analyzing Neural Time Series
                Data, ch. 18);
  * PowerRel -- relative power, theta power as % of the session's total
                REL_POWER_BAND power -- the time-domain (Parseval) equivalent
                of the PSD normalization in Fig4a_PSD_v2_Simul.py.

MOBILITY VARIANT (copy of ThetaVsSpeed_v8_Ferret_Final.py). Same pipeline,
except:
  * Immobility excluded: per-time-bin (BINSIZE) rows with running speed below
    MIN_SPEED_CMS (4 cm/s) are left out of every fit. They are still computed
    and kept in the parquet (column Mobile = False), and the mixed-model
    figures draw their speed bins in gray (EXCLUDED_COLOR), not in the fit.
  * dB baseline moved from 2-5 cm/s to DB_BASELINE_SPEED_CMS = 4-7 cm/s (the
    old window lies mostly below the 4 cm/s cut).
  * Dunn Fig. 3 per-session OLS: speeds < 4 cm/s are dropped first, then the
    per-session 90th-percentile cut is taken on the remaining (mobile) speeds.
  * Speed bins are SPEED_BIN_WIDTH_CMS = 4 cm/s wide in every analysis (mixed
    model, Dunn Fig. 3 per-session OLS, individual-file plots), anchored at 0:
    [0,4) is immobility and the first mobile bin is a full [4,8) cm/s.
    (Before: 2 cm/s for the mixed model and 5 cm/s for Fig. 3, whose first
    mobile bin held only 4-5 cm/s.)
  * Relative power denominator: 1-100 Hz power over the ACG theta epochs only
    (v11, see below; before: whole session).
  * Copied .ncs files dropped (DROP_DUPLICATE_LFP): within a recording folder,
    files with identical record timestamps / valid-sample counts / samples are
    copies of one signal; only the first in natural name order is analysed.
    The files are read from the list made once by Make_NcsFileList.py
    (NCS_FILE_LIST_CSV) -- no directory walk or file comparison per run.
  * Results are written to Results/ThetaVsSpeed/Mobility_v8_ACGTheta (v11 with
    the ACG theta-epoch selection below; Mobility_v7 = v11 without it, the copy
    ThetaVsSpeed_v11_withoutACG.py; v6_ACGThetaFilt = v10; Mobility_v5 = earlier
    v10, no theta filter; v4 = before the saturation removal; v3 = individual
    fits without the 90th-percentile cut, PowerRel, BH-FDR across files, file
    unit; v2 = 2 / 5 cm/s speed bins, PowerdB in the individual-file plots).
  * Individual-recording correlations (run_individual_correlations), v9: the
    per-file OLS fits are the Dunn Fig. 3 fits themselves (same 90th-percentile
    cut and speed bins as Fig3_recording_slopes), for Frequency and PowerdB
    (dB-baseline power) vs speed; one plot per .ncs file ->
    IndivdualCorrel/<session>.png. Significance as in Dunn et al.'s code
    (supfigure2_depth_profiles.m): the slope p-value of each file's own fit
    against a Bonferroni threshold over the channels recorded together, here
    INDIV_ALPHA / k files of the recording. Unit = recording (one dot of the
    slope plot): significant if >= 1 of its files is; positive / negative by
    the sign of its mean slope; not fitted if no file has >= 3 speed bins. The %
    of all recordings in each class is plotted overall and per animal
    (IndividualCorrel_PercentPositive.png).
    Recordings significant for BOTH Frequency and PowerdB are counted by the
    signs of their two mean slopes (both positive = red, both negative = blue,
    opposite = violet, the RGB mix of the two), overall and per animal
    -> IndividualCorrel_BothSignificant.png/.xlsx. (IndividualCorrel_BothSignificant.py
    still re-plots the v8 per-file workbook only.)
  * Per-file statistics (run_recfile_stats) -> RecFileStats/: the slope plot
    (Frequency, PowerdB) and the % figure again with the .ncs FILE as the unit:
    one dot per fitted file, coloured by animal, black outline if p < INDIV_ALPHA / k;
    group tests = one-sample t + Wilcoxon on the files (as independent) and the
    LMM beta1 ~ 1 + (1 | Recording); % of all analysed files per slope class,
    each file by its own slope sign. Re-draw from the saved parquet with
    StndAln_ThetaVsSpeed_RecFileStats.py.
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
  * Arena / session-type comparisons (run_arena_session_comparisons): every
    figure above is drawn again by session type within each arena, by arena
    type and by animal-controlled arena type (Circle vs Open: Fa8477 + Fa5834;
    Linear vs Open: Fa1059 + Fa23BD), as in
    ACG_ArenaSessionType_StatsComparison_v2.py, with group tests, and the
    proportion of speed-modulated recordings is compared between the groups
    (chi-square) -> Comparisons/<level>/ and
    Comparisons/ThetaVsSpeed_Comparison_Stats.xlsx. Re-run this part alone
    from the saved parquet with StndAln_ThetaVsSpeed_ArenaSessionComparison.py.
  * Unit = the .ncs FILE (REC_SIG_RULE = 'file'; before: the recording folder,
    files averaged / significant if >= 1 file is). The Fig. 3 slope plots are
    Fig3_file_slopes_<measure>.png, one dot per file (significant files
    outlined; t + Wilcoxon on the files and LMM beta1 ~ 1 + (1 | Recording));
    IndividualCorrel_PercentPositive and _BothSignificant count files; the
    arena / session-type comparisons do too. RecFileStats/ is no longer
    written (it would repeat these figures).
  * New: IndividualCorrel_AllFilesSignificant.png/.xlsx -- number of sessions
    (recording folders) whose fitted files are ALL significant (p < 0.05/k),
    one bar for Frequency and one for PowerdB, split into all positive / all
    negative / mixed signs; denominator = every analysed session.
  * ACG theta epochs only (v11, 11 Dec 2026). The ACG script
    (ACG_MODULE_NAME, Figc_ACG_ScalingCorrected_v12_SaturationReject.py) is
    imported and its process_ncs_for_acg is run on every .ncs file, with its own
    loading, cleaning and epoch rejection. It is used ONLY to find which 1 s
    epochs are theta: an epoch is kept if the ACG tested it and its ED_min
    reference frequency lies in 3-7 Hz (`skipped` False). Every other epoch is
    dropped: non-theta epochs, and epochs the ACG rejected before its test
    (short records, clipping, MAD artifacts, no speed).
    Frequency, power and speed come from this script's own pipeline as before.
    ACG epoch k covers [trace start + k s, trace start + (k+1) s) of the
    1 kHz trace (both scripts load the same repaired trace, same start time,
    same resampling). The 0.25 s time bins are laid on that grid -- bin b =
    [trace start + b * 0.25 s, + 0.25 s], epoch b // 4 -- so each theta epoch
    gives 4 bins, and only the bins of theta epochs are kept. PowerRel's
    denominator (TotalPower) is the 1-100 Hz power of the theta epochs only;
    PowerdB's baseline comes from the kept (theta) bins.
    Per-file epoch/bin counts -> ACG_ThetaEpochs_summary.xlsx; every ACG epoch
    row (start time, freq_est, theta or not) -> ACG_epochs.parquet.
"""

import os
import re
import textwrap
import warnings
from dataclasses import dataclass, replace
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import signal
from scipy.ndimage import gaussian_filter1d
from scipy.stats import (norm, linregress, ttest_1samp, wilcoxon, chi2, chi2_contingency,
                         kruskal, mannwhitneyu)
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
import openpyxl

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
import PlotLayout_Utils as plu    # shared y-range of side-by-side panels, % labels on bars
import importlib


# %% ==================== Configuration ===========================================

# Root directory to search recursively for .ncs files. Every .ncs found
# anywhere under this tree (in any subfolder) is processed, paired with the
# single tracking .csv that lives in the same folder.
ROOT_DIR = r'X:\NMR_group_data\Runita\Analysis\Thesis\Corr_Data_SpkQltyFilt\SpikeQualityFilt\SpikeQualityFilt_v1_PlaceCellData\PC_True_SiSkaggsAdptBin_Final'

# Speed vs. theta stats (mixed-model plots + summary) are written here.
OUTPUT_DIR = Path(ROOT_DIR) / 'Results' / 'ThetaVsSpeed' / 'Mobility_v8_ACGTheta_v2'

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
    """
    d = df.copy()
    lo, hi = DB_BASELINE_SPEED_CMS
    in_baseline = (d["Speed"] >= lo) & (d["Speed"] < hi)
    baseline = d[in_baseline].groupby(group)["Power"].agg(BIN_AGG_METHOD)
    d["PowerBaseline"] = d[group].map(baseline)
    with np.errstate(divide='ignore', invalid='ignore'):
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


# %% ==================== Speed vs. theta statistics (mixed linear model) ==========

def aggregate_by_speed_bin(df, speed_bin_width=SPEED_BIN_WIDTH_CMS, group="Session",
                            agg_method=BIN_AGG_METHOD):
    """Representative (median or mean, per agg_method) Frequency/Power/Speed
    per (session, speed bin).

    Reduces the raw per-time-bin rows (one every BINSIZE seconds -- thousands
    per session) to one row per `speed_bin_width` cm/s speed bin actually
    visited within each session, so the mixed model is fit on a value that
    summarises a distinct speed rather than on many highly autocorrelated
    time samples. `Speed` in the output is the agg_method'd speed of the
    bin's contributing samples; `SpeedBinCenter` is the bin's center
    ((k + 0.5) * speed_bin_width for bin [k*w, (k+1)*w)).
    """
    d = df.copy()
    d["SpeedBin"] = np.floor(d["Speed"] / speed_bin_width)
    # Recording/Animal are constant within a session -- carried through for plotting
    carry = [c for c in ("Recording", "Animal") if c in d.columns]
    values = [c for c in ("Frequency", *(m[0] for m in POWER_MEASURES)) if c in d.columns]
    agg = (d.groupby([group, *carry, "SpeedBin"])
            .agg(**{c: (c, agg_method) for c in values},
                 Speed=("Speed", agg_method),
                 n=("Speed", "size"))
            .reset_index(drop=False))
    agg["SpeedBinCenter"] = (agg["SpeedBin"] + 0.5) * speed_bin_width
    return agg.drop(columns="SpeedBin")


def fit_mixed_model(df, response, predictor="Speed", group="Session"):
    """
    Random-intercept linear mixed model: response ~ predictor, grouped by
    session, so repeated bins from the same session don't count as
    independent observations.
    """
    model = smf.mixedlm(f"{response} ~ {predictor}", df, groups=df[group])
    return model.fit()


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


def fixed_effect_line(result, x, predictor="Speed"):
    """Fixed-effect fit of a `response ~ predictor` mixed model at `x`, with its
    95% CI: (y, y_ci_low, y_ci_high)."""
    cov = result.cov_params()
    y = result.params["Intercept"] + result.params[predictor] * x
    se = np.sqrt(cov.loc["Intercept", "Intercept"] + x ** 2 * cov.loc[predictor, predictor]
                 + 2 * x * cov.loc["Intercept", predictor])
    z = norm.ppf(0.975)
    return y, y - z * se, y + z * se


def plot_mixed_model_fit(df, result, response, predictor, ylabel, title, color, out_path,
                         xlabel="Speed bin center (cm/s)", group="Session", df_excluded=None):
    """Scatter the binned data plus the mixed model's fixed-effect fit and its 95% CI band.
    Points are coloured by animal (ANIMAL_COLORS) when `df` has an Animal
    column, otherwise all drawn in `color`. `df_excluded` (immobility speed
    bins, not in the fit) is drawn in EXCLUDED_COLOR. The fit line covers only
    the fitted speed range. Legend and all model statistics are written below
    the plot."""
    intercept = result.params["Intercept"]
    slope = result.params[predictor]
    pvalue = result.pvalues[predictor]
    slope_se = result.bse[predictor]
    slope_z = result.tvalues[predictor]
    slope_ci_low, slope_ci_high = result.conf_int().loc[predictor]

    x_range = np.linspace(df[predictor].min(), df[predictor].max(), 100)
    y_pred, y_ci_low, y_ci_high = fixed_effect_line(result, x_range, predictor)

    fig, ax = plt.subplots(figsize=(7, 5))
    handles = []
    n_excluded = 0 if df_excluded is None else len(df_excluded)
    if n_excluded:
        handles.append(ax.scatter(df_excluded[predictor], df_excluded[response], color=EXCLUDED_COLOR,
                                  edgecolor='#707070', linewidth=0.5, alpha=0.8, s=25,
                                  label=f"< {MIN_SPEED_CMS:g} cm/s (not in fit)"))
        ax.axvline(MIN_SPEED_CMS, color='#707070', linestyle=':', linewidth=1)
    if "Animal" in df.columns:
        for a in ordered_animals(df["Animal"]):
            sub = df[df["Animal"] == a]
            handles.append(ax.scatter(sub[predictor], sub[response], color=animal_color(a, default=color),
                                      edgecolor='k', linewidth=0.5, alpha=0.8, s=25, label=a))
    else:
        handles.append(ax.scatter(df[predictor], df[response], color=color, edgecolor='k',
                                  alpha=0.6, s=25, label="Speed bins"))
    handles += ax.plot(x_range, y_pred, color="black", linewidth=2, label="Mixed Linear Fit")
    handles.append(ax.fill_between(x_range, y_ci_low, y_ci_high, color="grey", alpha=0.5, label="95% CI"))
    ax.set_xlabel(xlabel, fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.set_title(title, fontsize=14, weight='bold')
    ax.grid(True, linestyle='--', alpha=0.4)

    n_animals = df["Animal"].nunique() if "Animal" in df.columns else np.nan
    details = "\n".join([
        f"Model: {response} ~ {predictor} + (1 | {group})   [linear mixed model, REML]",
        f"Slope β = {slope:.4g} ± {slope_se:.3g} SE,  95% CI [{slope_ci_low:.4g}, {slope_ci_high:.4g}],  "
        f"z = {slope_z:.2f},  " + (f"p = {pvalue:.3g}" if pvalue > 0 else "p < 1e-300"),
        f"Intercept = {intercept:.4g};  random-intercept var = {result.cov_re.iloc[0, 0]:.3g};  "
        f"residual var = {result.scale:.3g};  converged = {result.converged}",
        f"n = {result.nobs} speed bins from {df[group].nunique()} sessions, {n_animals} animals;  "
        f"bin width = {SPEED_BIN_WIDTH_CMS:g} cm/s,  value per bin = {BIN_AGG_METHOD}",
        f"Gray: {n_excluded} immobility speed bins (time bins < {MIN_SPEED_CMS:g} cm/s), "
        f"shown but excluded from the fit",
    ])
    add_details_below(fig, ax, details, legend_handles=handles, legend_ncol=4 if n_excluded else 3)
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


def mixed_model_speed_bins(df):
    """The mixed-model input: per (session, SPEED_BIN_WIDTH_CMS speed bin) the
    representative (BIN_AGG_METHOD) Frequency/Power, with Speed = the bin
    center. InAnalysis = True for mobile bins (the fitted ones)."""
    df_clean = df.dropna(subset=["Frequency", "Power", "Speed"])
    # mobile and immobile time bins are aggregated separately, so a speed bin
    # that straddles MIN_SPEED_CMS can't mix the two (with 4 cm/s bins and a
    # 4 cm/s cut none does); only the mobile rows enter the fits
    parts = []
    for mobile, d in df_clean.groupby("Mobile"):
        parts.append(aggregate_by_speed_bin(d).assign(InAnalysis=bool(mobile)))
    df_all = pd.concat(parts, ignore_index=True)
    # the model's Speed predictor is the bin center; the within-bin
    # representative speed is kept (as SpeedWithinBin) for reference only
    df_all = df_all.rename(columns={"Speed": "SpeedWithinBin", "SpeedBinCenter": "Speed"})
    return df_all.sort_values(["Session", "Speed"]).reset_index(drop=True)


def run_speed_vs_theta_stats(df):
    """Fit and plot mixed linear models of Frequency~Speed and, for each
    POWER_MEASURES column, Power~Speed (random intercept per Session), on
    SPEED_BIN_WIDTH_CMS-wide speed bins: per (session, bin) the representative
    (BIN_AGG_METHOD) Frequency/Power, against the bin's center speed -- rather
    than the raw per-time-bin rows (see aggregate_by_speed_bin)."""
    df_all = mixed_model_speed_bins(df)
    df_all.to_excel(OUTPUT_DIR / "ThetaVsSpeed_binned_medians.xlsx", index=False)
    df_stats = df_all[df_all["InAnalysis"]]
    df_excl = df_all[~df_all["InAnalysis"]]

    freq_result = fit_mixed_model(df_stats, "Frequency")
    print(freq_result.summary())
    plot_mixed_model_fit(
        df_stats, freq_result, "Frequency", "Speed",
        ylabel="Theta Frequency [Hz]",
        title="Theta Frequency vs. Speed (Mixed Model)",
        color="red", out_path=OUTPUT_DIR / "ThetaFrequency_vs_Speed_MixedModel.png",
        df_excluded=df_excl)

    power_results = {}
    for col, suffix, ylabel, title, _unit in POWER_MEASURES:
        d = df_stats.dropna(subset=[col])
        power_results[col] = fit_mixed_model(d, col)
        print(power_results[col].summary())
        plot_mixed_model_fit(
            d, power_results[col], col, "Speed",
            ylabel=ylabel, title=f"{title}, Mixed Model",
            color="royalblue", out_path=OUTPUT_DIR / f"ThetaPower{suffix}_vs_Speed_MixedModel.png",
            df_excluded=df_excl.dropna(subset=[col]))

    with open(OUTPUT_DIR / "MixedModel_Stats_Summary.txt", "w", encoding="utf-8") as f:
        f.write("=== Theta Frequency vs Speed ===\n")
        f.write(str(freq_result.summary()))
        for col, _suffix, _ylabel, title, _unit in POWER_MEASURES:
            f.write(f"\n\n=== {title} [{col}] ===\n")
            f.write(str(power_results[col].summary()))

    return freq_result, power_results


# %% ==================== Speed vs. theta statistics: per-session OLS (Dunn et al. Fig. 3 method) ==========
#
# Dunn et al. 2022 (Nat Commun 13:5905) did NOT use a mixed-effects model
# (lme4/stargazer) for the theta-frequency/power vs. speed relationship shown in
# their Fig. 3c,d,i,j and the "Speed vs freq./pow." columns of Fig. 3f,l. That LMM
# machinery (Stats/figure4_LMM.R, figure5_LMM.R, figure6_LMM.R in
# https://github.com/slsdunn/theta-paper-code) was used for a *different* analysis:
# their autocorrelation-based "peak range" theta-regularity metric vs. movement
# state / atropine / trial epoch (their Figs. 4-6). For the continuous
# speed-vs-frequency/power relationship, the Methods/legend text describes a plain
# per-session (per-channel) ordinary least-squares regression fit to speed-binned
# median frequency/power values ("Regression line fitted to median values ... in
# each speed bin"), summarised across sessions/channels as mean +/- SD of the fitted
# slope (beta_1) -- e.g. "rat: 0.026 +/- 0.007, ferret: 0.010 +/- 0.003" (main text)
# -- with individual channels/sessions called significant via a Bonferroni-corrected
# p-value (their Fig. 3 legend: p < 0.0016 = 0.05/32 channels).
#
# The MATLAB helper that actually performs this fit
# (linear_fit_of_table_or_struct_vars.m) is referenced by their plotting code
# (Paper-figure-plotting/supfigure2_depth_profiles.m) but is not included in the
# public repository -- only the calling/plotting code is. The implementation below
# follows the Methods text and figure legends directly, as a paper-faithful
# alternative to run_speed_vs_theta_stats's mixed model above (that mixed model
# pools all sessions into one fit with session as a random intercept and a single
# shared slope -- a different, not wrong, question from the paper's per-session
# slope distribution).

# The paper's Fig. 3 used 5 cm/s bins ("5 cms-1 bins"); here the same 4 cm/s
# width as the mixed model is used, so the first mobile bin is a full [4,8).
FIG3_SPEED_BIN_WIDTH_CMS = SPEED_BIN_WIDTH_CMS
FIG3_SPEED_UPPER_PCTILE = 90.0  # paper excluded speeds above the 90th percentile per session


def fig3_trim_and_bin(df, upper_pctile=FIG3_SPEED_UPPER_PCTILE, min_bin_s=0.0):
    """The per-session OLS input: mobile time bins (>= MIN_SPEED_CMS) of each
    session, and their FIG3_SPEED_BIN_WIDTH_CMS speed-bin medians.

    upper_pctile : speeds above this per-session percentile (of the mobile
                   speeds) are dropped first; None = no percentile cut.
    min_bin_s    : speed bins (per session) with less than this much data
                   (n time bins * BINSIZE seconds) are dropped, together
                   with their time bins; 0 = keep every visited bin.
    Returns (kept time-bin rows, speed-bin rows)."""
    df_clean = df.dropna(subset=["Frequency", "Power", "Speed"]).copy()
    # immobility (< MIN_SPEED_CMS) is dropped first, so the percentile cut
    # below is taken on each session's mobile speeds; bins stay anchored at
    # 0, so with 4 cm/s bins the first mobile bin is [4, 8) cm/s
    df_clean = df_clean[df_clean["Mobile"]]

    if upper_pctile is not None:
        def _trim_top_pctile(g):
            thresh = np.percentile(g["Speed"], upper_pctile)
            return g[g["Speed"] <= thresh]
        df_clean = df_clean.groupby("Session", group_keys=False).apply(_trim_top_pctile)

    if min_bin_s > 0:
        speed_bin = np.floor(df_clean["Speed"] / FIG3_SPEED_BIN_WIDTH_CMS)
        n_in_bin = df_clean.groupby([df_clean["Session"], speed_bin])["Speed"].transform("size")
        df_clean = df_clean[n_in_bin * BINSIZE >= min_bin_s]

    df_binned = aggregate_by_speed_bin(df_clean, speed_bin_width=FIG3_SPEED_BIN_WIDTH_CMS)
    return df_clean, df_binned


def fit_per_session_ols(df, response, predictor="Speed", group="Session"):
    """Per-session ordinary least-squares regression of `response` on `predictor`,
    one independent fit per session (no pooling), matching Dunn et al.'s Fig. 3
    approach. Returns one row per session with slope (beta1), intercept, R^2,
    p-value and the number of speed bins the fit used.
    """
    rows = []
    for ses_id, g in df.groupby(group):
        g = g.dropna(subset=[predictor, response])
        if len(g) < 3:
            continue
        slope, intercept, r_value, p_value, std_err = linregress(g[predictor], g[response])
        rows.append({
            group: ses_id,
            "beta1": slope,
            "beta1_se": std_err,
            "intercept": intercept,
            "r": r_value,
            "r2": r_value ** 2,
            "pvalue": p_value,
            "n_bins": len(g),
        })
    return pd.DataFrame(rows)


def summarise_slopes_across_recordings(fits, meta, group="Session"):
    """Group-level test of the per-session OLS slopes (two-stage /
    summary-statistics approach): each recording's fitted beta1 is one data
    point, tested against 0 across recordings.

    Channels in the same recording folder share the same running-speed trace
    and aren't independent, so their slopes are averaged first to one beta1
    per recording. The recording-level slopes are then tested with a
    one-sample t-test and a Wilcoxon signed-rank test (H0: mean/median slope
    = 0). Per-animal mean slopes are returned too, since recordings from the
    same animal aren't fully independent either.
    """
    fits = fits.merge(meta, on=group, how="left")
    per_rec = (fits.groupby(["Animal", "Recording"], as_index=False)
                   .agg(beta1=("beta1", "mean"), n_channels=("beta1", "size")))
    per_animal = (per_rec.groupby("Animal", as_index=False)
                     .agg(beta1_mean=("beta1", "mean"), beta1_sd=("beta1", "std"),
                          n_recordings=("beta1", "size")))
    per_animal = (per_animal.set_index("Animal")
                     .loc[ordered_animals(per_animal["Animal"])].reset_index())

    slopes = per_rec["beta1"].to_numpy()
    n = len(slopes)
    t_res = ttest_1samp(slopes, 0.0) if n >= 2 else None
    try:
        w_res = wilcoxon(slopes)
    except ValueError:  # n too small or all slopes exactly 0
        w_res = None

    stats = {
        "n_recordings": n,
        "n_animals": per_rec["Animal"].nunique(),
        "beta1_mean": slopes.mean() if n else np.nan,
        "beta1_sem": slopes.std(ddof=1) / np.sqrt(n) if n >= 2 else np.nan,
        "t": t_res.statistic if t_res else np.nan,
        "t_pvalue": t_res.pvalue if t_res else np.nan,
        "wilcoxon_W": w_res.statistic if w_res else np.nan,
        "wilcoxon_pvalue": w_res.pvalue if w_res else np.nan,
        "n_positive": int((slopes > 0).sum()),
    }
    return stats, per_rec, per_animal


def plot_recording_slopes(per_rec, grp, ylabel, title, out_path):
    """One dot per recording (its OLS slope, channels averaged), grouped and
    coloured by animal (ANIMAL_COLORS), with each animal's mean as a black bar
    and the group-level test result annotated."""
    rng = np.random.default_rng(0)
    animals_here = ordered_animals(per_rec["Animal"])

    fig, ax = plt.subplots(figsize=(1.4 * len(animals_here) + 2, 4.5))
    for i, a in enumerate(animals_here):
        vals = per_rec.loc[per_rec["Animal"] == a, "beta1"].to_numpy()
        x = i + rng.uniform(-0.12, 0.12, len(vals))
        ax.scatter(x, vals, s=45, color=animal_color(a), edgecolor='k', linewidth=0.6, zorder=3)
        ax.hlines(vals.mean(), i - 0.25, i + 0.25, color='black', lw=2, zorder=4)
    ax.axhline(0, color='grey', ls='--', lw=1)
    ax.set_xticks(range(len(animals_here)))
    ax.set_xticklabels(animals_here)
    ax.set_xlim(-0.6, len(animals_here) - 0.4)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.grid(True, axis='y', linestyle='--', alpha=0.4)
    ax.set_title(title, fontsize=13, weight='bold')
    # all stats go below the plot, so they can't overlap the title or hide points
    details = "\n".join([
        f"Mean β₁ = {grp['beta1_mean']:.3g} ± {grp['beta1_sem']:.2g} SEM",
        f"One-sample t({grp['n_recordings'] - 1}) = {grp['t']:.2f},  p = {grp['t_pvalue']:.3g}",
        f"Wilcoxon W = {grp['wilcoxon_W']:.4g},  p = {grp['wilcoxon_pvalue']:.3g}",
        f"{grp['n_positive']}/{grp['n_recordings']} recordings with positive slope",
        f"n = {grp['n_recordings']} recordings, {grp['n_animals']} animals",
        "Black bars: per-animal mean",
    ])
    add_details_below(fig, ax, details)
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


def run_speed_vs_theta_persession_stats(df, n_channels_for_bonferroni=1):
    """Reproduce Dunn et al.'s Fig. 3 speed-theta statistics: bin each session's
    data into FIG3_SPEED_BIN_WIDTH_CMS-wide speed bins (median Frequency/Power per
    bin, after dropping speeds above the FIG3_SPEED_UPPER_PCTILE percentile within
    that session, as in the paper), fit one OLS regression per session (not a mixed
    model), and summarise the fitted slopes as mean +/- SD across sessions -- the
    number the paper actually reports in text -- plus the count/proportion of
    sessions individually significant at a Bonferroni-corrected threshold
    (0.05 / n_channels_for_bonferroni; the paper used 32, its probe's channel
    count -- leave this at 1 if you're not correcting across multiple
    simultaneously-recorded channels per session).
    """
    _df_clean, df_binned = fig3_trim_and_bin(df)
    df_binned.to_excel(OUTPUT_DIR / "Fig3_speed_binned_medians.xlsx", index=False)

    alpha_bonf = 0.05 / n_channels_for_bonferroni

    meta = (df[["Session", "Recording", "Animal"]].drop_duplicates("Session")
              .sort_values("Session").reset_index(drop=True))

    units = {"Frequency": "Hz", **{m[0]: m[4] for m in POWER_MEASURES}}
    summary_lines = []
    for response in units:
        fits = fit_per_session_ols(df_binned, response)
        fits.to_excel(OUTPUT_DIR / f"Fig3_persession_OLS_{response}.xlsx", index=False)

        n_sig = int((fits["pvalue"] < alpha_bonf).sum())
        lines = [(f"{response} vs Speed (per-session OLS, n={len(fits)} sessions): "
                  f"beta1 = {fits['beta1'].mean():.4g} +/- {fits['beta1'].std():.4g} (mean +/- SD), "
                  f"{n_sig}/{len(fits)} sessions significant at Bonferroni p < {alpha_bonf:.4g}")]

        if unit_is_file():
            # group-level result across all files: one dot per file, significant
            # files (p < INDIV_ALPHA / k) outlined; t / Wilcoxon on the files and
            # LMM beta1 ~ 1 + (1 | Recording)
            rows = classify_file_fits(fits, meta)
            grp, f, per_animal = summarise_file_slopes(rows)
            with pd.ExcelWriter(OUTPUT_DIR / f"Fig3_group_slopes_{response}.xlsx") as xw:
                rows.rename(columns={"Session": "File"}).to_excel(xw, sheet_name="per_file", index=False)
                per_animal.to_excel(xw, sheet_name="per_animal", index=False)
                pd.DataFrame([grp]).to_excel(xw, sheet_name="group_test", index=False)
            plot_file_slopes(f, grp, ylabel=f"β₁ ({units[response]} per cm/s)",
                             title=f"Theta {response} vs. Speed slope (per file)",
                             out_path=OUTPUT_DIR / f"{slopes_stem()}_{response}.png")
            lines.append(
                f"  Group level (n={grp['n_files']} files from {grp['n_recordings']} recordings, "
                f"{grp['n_animals']} animals): beta1 = {grp['beta1_mean']:.4g} +/- {grp['beta1_sem']:.4g} "
                f"(mean +/- SEM); files as independent: t({grp['n_files'] - 1}) = {grp['t']:.3f}, "
                f"p = {grp['t_pvalue']:.3g}; Wilcoxon W = {grp['wilcoxon_W']:.4g}, "
                f"p = {grp['wilcoxon_pvalue']:.3g}; LMM beta1 ~ 1 + (1 | Recording): "
                f"{grp['lmm_beta1']:.4g}, p = {grp['lmm_pvalue']:.3g}; {grp['n_positive']}/"
                f"{grp['n_files']} files with positive slope (significant: +{grp['n_sig_positive']} / "
                f"-{grp['n_sig_negative']})")
            for _, r in per_animal.iterrows():
                lines.append(f"    {r['Animal']}: beta1 = {r['beta1_mean']:.4g} +/- {r['beta1_sd']:.4g} "
                             f"(mean +/- SD, n={r['n_files']} files)")
            for line in lines:
                print(line)
            summary_lines.extend(lines)
            continue

        # group-level result across all recordings
        grp, per_rec, per_animal = summarise_slopes_across_recordings(fits, meta)
        with pd.ExcelWriter(OUTPUT_DIR / f"Fig3_group_slopes_{response}.xlsx") as xw:
            per_rec.to_excel(xw, sheet_name="per_recording", index=False)
            per_animal.to_excel(xw, sheet_name="per_animal", index=False)
            pd.DataFrame([grp]).to_excel(xw, sheet_name="group_test", index=False)
        plot_recording_slopes(
            per_rec, grp, ylabel=f"β₁ ({units[response]} per cm/s)",
            title=f"Theta {response} vs. Speed slope",
            out_path=OUTPUT_DIR / f"{slopes_stem()}_{response}.png")

        lines.append(
            f"  Group level (n={grp['n_recordings']} recordings from {grp['n_animals']} animals, "
            f"channels averaged within recording): beta1 = {grp['beta1_mean']:.4g} +/- "
            f"{grp['beta1_sem']:.4g} (mean +/- SEM); one-sample t({grp['n_recordings'] - 1}) = "
            f"{grp['t']:.3f}, p = {grp['t_pvalue']:.3g}; Wilcoxon W = {grp['wilcoxon_W']:.4g}, "
            f"p = {grp['wilcoxon_pvalue']:.3g}; {grp['n_positive']}/{grp['n_recordings']} "
            f"recordings with positive slope")
        for _, r in per_animal.iterrows():
            lines.append(f"    {r['Animal']}: beta1 = {r['beta1_mean']:.4g} +/- {r['beta1_sd']:.4g} "
                         f"(mean +/- SD, n={r['n_recordings']} recordings)")

        for line in lines:
            print(line)
        summary_lines.extend(lines)

    with open(OUTPUT_DIR / "Fig3_persession_OLS_summary.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(summary_lines) + "\n")

    return df_binned


# %% ==================== Individual-recording correlations (per-file OLS plots + % positive) ====
#
# The fits are exactly the per-file OLS of the Dunn Fig. 3 analysis above
# (fig3_trim_and_bin with its defaults -> fit_per_session_ols: mobile speeds,
# per-file 90th-percentile cut, FIG3_SPEED_BIN_WIDTH_CMS speed-bin medians), so
# every slope equals the one in Fig3_persession_OLS_<measure>.xlsx, and each
# recording's mean slope is its dot in Fig3_recording_slopes_<measure>.png.
#
# Significance follows Dunn et al. (theta-paper-code,
# Paper-figure-plotting/supfigure2_depth_profiles.m and
# figure3_single_session_theta_depth_plot_side_by_side.m): the slope p-value of
# each channel's own linear fit (fitlm; = scipy linregress's two-sided t-test of
# beta1) is compared with a Bonferroni threshold over the channels recorded
# together in that session (their 0.05/32 = 0.0016). Here a recording's channels
# are its analysed .ncs files: a file is significant if p < INDIV_ALPHA / k, k =
# the number of files of that recording fitted for the measure (1-3). No FDR.
#
# Unit = one FILE (REC_SIG_RULE = 'file', since 9 Dec 2026): every .ncs file is
# counted on its own, significant if its p < INDIV_ALPHA / k, classed by the
# sign of its own slope; the % summary uses every analysed file as the
# denominator, and Fig3_file_slopes_<measure>.png has one dot per file. A
# recording folder (a "session") enters only in k and in
# IndividualCorrel_AllFilesSignificant (sessions whose fitted files are all
# significant, see all_files_significant_table).
#
# Before (REC_SIG_RULE = 'any'): unit = one recording (one dot of the slope
# plot). A recording is significant
# if at least one of its files is (REC_SIG_RULE = 'any'; this keeps the
# per-recording family-wise error at INDIV_ALPHA -- the stricter '> 50% of
# files' and 'all files' rules are drawn by
# StndAln_ThetaVsSpeed_RecordingSigRules.py); its sign is the sign of the mean slope of its fitted
# files (the slope-plot dot), so a significant recording is classed by that
# mean even if its significant file has the other sign (counted in the
# workbook, n_sig_files_opposite). Recordings with no fitted file (every file
# < 3 speed bins) are "Not fitted" (with the file unit: files with < 3 speed
# bins); the % summary figures and their pct_* table columns use the fitted
# units only as the denominator (not-fitted units are left out of the bars,
# their count is given in the figure text). Power is the dB-baseline power PowerdB.

INDIV_DIR = OUTPUT_DIR / 'IndivdualCorrel'
# (column, panel title, y-axis label)
INDIV_MEASURES = [
    ("Frequency", "Theta frequency", "Theta Frequency [Hz]"),
    ("PowerdB", "Theta power (dB)", POWER_MEASURES[1][2]),
]
# family-wise alpha per recording, Bonferroni-split over its fitted files
INDIV_ALPHA = 0.05
# How a recording's files are combined into the recording-level verdict. The
# file test (p < INDIV_ALPHA / k, k = the recording's fitted files) is the same
# for every rule; k is also the denominator of the rule:
#   'any'      >= 1 fitted file significant (keeps the per-recording
#              family-wise error at INDIV_ALPHA)
#   'majority' > 50% of the fitted files significant (1/1, 2/2, 2/3 or 3/3)
#   'all'      every fitted file significant
#   'file'     no recording verdict: the unit is the file itself (its own slope
#              sign and p < INDIV_ALPHA / k), counted with file_level_classes
#              (default since 9 Dec 2026)
# The sign is the sign of the mean slope under every recording rule. Read at
# call time by individual_fit_classes, classify_recordings, the comparisons and
# the figure texts (unit names 'recordings' / 'files'), so a script can switch it.
REC_SIG_RULE = 'file'
# rule: (text used in the figure notes, short form for figure titles)
REC_SIG_RULES = {
    'any':      ('≥ 1 of its fitted files', '≥ 1 file'),
    'majority': ('> 50% of its fitted files', '> 50% of files'),
    'all':      ('all of its fitted files', 'all files'),
    'file':     ('the file itself', 'unit = file'),
}


def recording_significant(n_sig, k, rule=None):
    """Recording-level verdict from n_sig significant of k fitted files under
    `rule` (default REC_SIG_RULE); a recording with no fitted file is not significant."""
    rule = REC_SIG_RULE if rule is None else rule
    if k == 0:
        return False
    if rule == 'any':
        return n_sig >= 1
    if rule == 'majority':
        return n_sig > k / 2
    if rule == 'all':
        return n_sig == k
    raise ValueError(f'no recording-level verdict for rule {rule!r} '
                     f'(one of {[r for r in REC_SIG_RULES if r != "file"]})')


def rec_sig_text(rule=None):
    """Figure-note wording of the rule, e.g. '≥ 1 of its fitted files'."""
    return REC_SIG_RULES[REC_SIG_RULE if rule is None else rule][0]


def rec_sig_suffix(rule=None):
    """Figure-title suffix naming the rule; '' for the default 'any' rule."""
    rule = REC_SIG_RULE if rule is None else rule
    if rule == 'file':
        return ' [unit = file]'
    return '' if rule == 'any' else f' [recording significant: {REC_SIG_RULES[rule][1]}]'


def unit_is_file(rule=None):
    return (REC_SIG_RULE if rule is None else rule) == 'file'


def unit_name(plural=True, rule=None):
    """'recordings' / 'files' (singular with plural=False): the counted unit."""
    n = 'file' if unit_is_file(rule) else 'recording'
    return n + 's' if plural else n


def unit_abbr(rule=None):
    """Short unit for tick labels: 'rec' / 'files'."""
    return 'files' if unit_is_file(rule) else 'rec'


def slopes_stem(rule=None):
    """File-name stem of the Fig. 3 slope plots: one dot per file or per recording."""
    return 'Fig3_file_slopes' if unit_is_file(rule) else 'Fig3_recording_slopes'


def sig_definition(rule=None):
    """Figure-note definition of a significant unit and of its sign."""
    if unit_is_file(rule):
        return (f"file with OLS slope p < {INDIV_ALPHA:g} / k (Bonferroni over the k fitted files of its "
                f"recording); sign = sign of the file's own slope")
    return (f"{rec_sig_text(rule)} with OLS slope p < {INDIV_ALPHA:g} / k (Bonferroni over the k fitted "
            f"files of the recording); sign = sign of the recording's mean slope")
# (class, colour), in bar-stacking order from the baseline up
CORREL_CATEGORIES = [
    ("Positive, significant", "#c43c3b"),
    ("Positive, n.s.",        "#f2b0ae"),
    ("Negative, n.s.",        "#9ec5f4"),
    ("Negative, significant", "#1c5cab"),
    ("Not fitted",            "#d9d8d4"),
]
# Classes shown in the % summary bars: fitted units only
FITTED_CATEGORIES = [(c, col) for c, col in CORREL_CATEGORIES if c != "Not fitted"]
_DARK_CATEGORIES = {"Positive, significant", "Negative, significant"}
# Epoch cloud behind the speed-bin medians (individual plots only): every
# 0.25 s time bin that went into the fit, drawn as a small borderless gray dot
# with low opacity, so the gray gets darker where epochs overlap (denser).
INDIV_EPOCH_COLOR = '0.35'      # darkest gray reached where many dots stack
# opacity of a single epoch dot = INDIV_EPOCH_ALPHA_K / sqrt(n epochs), clipped
# to INDIV_EPOCH_ALPHA_RANGE: files with few epochs still show each dot, files
# with thousands don't turn into a solid block
INDIV_EPOCH_ALPHA_K = 4.0
INDIV_EPOCH_ALPHA_RANGE = (0.04, 0.35)
INDIV_EPOCH_SIZE = 9            # marker area (pt^2)
# y-axis limited to this percentile range of the epochs (plus the medians,
# whiskers and fit), so a few extreme epochs can't flatten the plot; the
# number of epochs outside the axis is given in the panel text.
INDIV_EPOCH_YLIM_PCTILE = (1.0, 99.0)


def _slope_class(beta1, sig):
    """CORREL_CATEGORIES class of one slope (NaN slope = not fitted)."""
    if not np.isfinite(beta1):
        return "Not fitted"
    if beta1 > 0:
        return "Positive, significant" if sig else "Positive, n.s."
    return "Negative, significant" if sig else "Negative, n.s."


def classify_file_fits(fits, meta, alpha=INDIV_ALPHA):
    """Per-file Bonferroni test (Dunn et al.): `fits` (fit_per_session_ols
    output) re-indexed onto every file of `meta` (Session, Recording, Animal),
    with k_files = files of the recording fitted for this measure, the
    threshold alpha / k_files, whether the file's slope p is below it, and the
    file's own class (used for the per-file plots)."""
    out = meta.merge(fits, on="Session", how="left")
    fitted = out["pvalue"].notna()
    out["k_files"] = fitted.groupby(out["Recording"]).transform("sum").astype(int)
    out["alpha_bonf"] = np.where(fitted, alpha / out["k_files"].clip(lower=1), np.nan)
    out["significant"] = fitted & (out["pvalue"] < out["alpha_bonf"])
    out["Category"] = [_slope_class(b, s) for b, s in zip(out["beta1"], out["significant"])]
    return out


def classify_recordings(file_cls, rule=None):
    """One row per recording from classify_file_fits rows: mean slope of its
    fitted files (= its dot in the Fig. 3 slope plot), significant by `rule`
    (default REC_SIG_RULE; 'any' = >= 1 of them is), class by the sign of the
    mean slope."""
    rule = REC_SIG_RULE if rule is None else rule
    rows = []
    for (animal, rec), g in file_cls.groupby(["Animal", "Recording"], sort=True):
        f = g[g["pvalue"].notna()]
        s = f[f["significant"]]
        beta1 = f["beta1"].mean() if len(f) else np.nan
        sig = recording_significant(len(s), len(f), rule)
        rows.append({
            "Recording": rec, "Animal": animal,
            "beta1": beta1,                                  # mean over fitted files
            "beta1_min": f["beta1"].min() if len(f) else np.nan,
            "beta1_max": f["beta1"].max() if len(f) else np.nan,
            "n_files": len(g), "n_files_fitted": len(f),
            "alpha_bonf": INDIV_ALPHA / len(f) if len(f) else np.nan,
            "min_pvalue": f["pvalue"].min() if len(f) else np.nan,
            "n_sig_files": len(s),
            "n_sig_files_pos": int((s["beta1"] > 0).sum()),
            "n_sig_files_neg": int((s["beta1"] <= 0).sum()),
            # significant files whose slope sign differs from the recording's mean slope
            "n_sig_files_opposite": int((np.sign(s["beta1"]) != np.sign(beta1)).sum()) if sig else 0,
            "sig_rule": rule,
            "significant": sig,
            "Category": _slope_class(beta1, sig),
        })
    return pd.DataFrame(rows)


def file_level_classes(files_long):
    """One row per file and measure from classify_file_fits rows, in the column
    layout of classify_recordings with Recording = the file id (Session) and
    Folder = its recording, so the recording-level figure functions count files
    instead (set REC_SIG_RULE = 'file' for their texts): the file's own slope,
    significant if p < INDIV_ALPHA / k, class by its own sign."""
    f = files_long
    sig = f["significant"].astype(bool)
    return pd.DataFrame({
        "Measure": f["Measure"], "Recording": f["Session"], "Folder": f["Recording"],
        "Animal": f["Animal"], "beta1": f["beta1"], "min_pvalue": f["pvalue"],
        "k_files": f["k_files"], "alpha_bonf": f["alpha_bonf"],
        "n_files_fitted": f["pvalue"].notna().astype(int), "n_sig_files": sig.astype(int),
        "sig_rule": "file", "significant": sig, "Category": f["Category"],
    }).reset_index(drop=True)


def plot_individual_correlation(ses_id, raw, binned, cls_rows, out_path):
    """One file: per measure, its FIG3_SPEED_BIN_WIDTH_CMS speed-bin medians (whiskers = IQR of
    the 0.25 s time bins in that speed bin) against the bin's median speed,
    with the file's own OLS line (solid if p < INDIV_ALPHA / k files of its
    recording, dashed if not).
    Behind them, every 0.25 s time bin (epoch) used in the fit is drawn at its
    own speed as a faint gray dot; overlapping dots add up, so denser regions
    are darker (INDIV_EPOCH_*)."""
    fig, axes = plt.subplots(1, len(INDIV_MEASURES), figsize=(5.5 * len(INDIV_MEASURES), 4.6))
    axes = np.atleast_1d(axes)
    for ax, (col, panel_title, ylabel) in zip(axes, INDIV_MEASURES):
        b = binned.dropna(subset=[col]).sort_values("Speed")
        r = raw.dropna(subset=[col])
        fit = cls_rows[col]
        animal = fit["Animal"]
        y_keep = []  # values the y-axis must show

        if len(r):
            alpha = float(np.clip(INDIV_EPOCH_ALPHA_K / np.sqrt(len(r)), *INDIV_EPOCH_ALPHA_RANGE))
            ax.scatter(r["Speed"], r[col], s=INDIV_EPOCH_SIZE, color=INDIV_EPOCH_COLOR,
                       alpha=alpha, linewidths=0, zorder=1, rasterized=True)
            y_keep += list(np.percentile(r[col], INDIV_EPOCH_YLIM_PCTILE))

        if len(b):
            q = (r.assign(SpeedBin=np.floor(r["Speed"] / FIG3_SPEED_BIN_WIDTH_CMS))
                  .groupby("SpeedBin")[col].quantile([0.25, 0.75]).unstack())
            sb = np.floor(b["Speed"] / FIG3_SPEED_BIN_WIDTH_CMS)
            lo = q.reindex(sb)[0.25].to_numpy()
            hi = q.reindex(sb)[0.75].to_numpy()
            y = b[col].to_numpy()
            ax.errorbar(b["Speed"], y, yerr=[np.maximum(y - lo, 0), np.maximum(hi - y, 0)],
                        fmt='none', ecolor='0.2', elinewidth=1, capsize=3, zorder=2)
            ax.scatter(b["Speed"], y, s=55, color=animal_color(animal), edgecolor='k',
                       linewidth=0.7, zorder=3)
            y_keep += [np.nanmin(lo), np.nanmax(hi), y.min(), y.max()]

        if fit["Category"] != "Not fitted":
            x = np.linspace(b["Speed"].min(), b["Speed"].max(), 50)
            y_fit = fit["intercept"] + fit["beta1"] * x
            ax.plot(x, y_fit, color='black', lw=2,
                    ls='-' if fit["significant"] else '--', zorder=4)
            y_keep += [y_fit.min(), y_fit.max()]
            details = [
                f"β₁ = {fit['beta1']:.4g} ± {fit['beta1_se']:.2g} SE per cm/s",
                f"r = {fit['r']:.3f},  R² = {fit['r2']:.3f}",
                f"p = {fit['pvalue']:.3g}  (Bonferroni threshold {INDIV_ALPHA:g}/{int(fit['k_files'])} "
                f"files of the recording = {fit['alpha_bonf']:.3g})",
                f"n = {int(fit['n_bins'])} speed bins ({len(r)} time bins)",
                f"File class: {fit['Category']}",
            ]
        else:
            why = (f"no finite {col} values" if r.empty and not raw.empty
                   else f"{len(b)} speed bins (< 3)")
            details = [f"Not fitted: {why}"]

        y_keep = np.asarray(y_keep, dtype=float)
        y_keep = y_keep[np.isfinite(y_keep)]
        if len(y_keep):
            y0, y1 = y_keep.min(), y_keep.max()
            pad = 0.05 * (y1 - y0) if y1 > y0 else 1.0
            ax.set_ylim(y0 - pad, y1 + pad)
            n_out = int(((r[col] < y0 - pad) | (r[col] > y1 + pad)).sum())
            details.append(f"Gray: {len(r)} epochs ({BINSIZE:g} s), darker = denser"
                           + (f"; {n_out} outside y-axis" if n_out else ""))
        details = "\n".join(details)
        ax.set_title(panel_title, fontsize=12, weight='bold')
        ax.set_xlabel(f"Speed (cm/s); points = median per {FIG3_SPEED_BIN_WIDTH_CMS:g} cm/s bin",
                      fontsize=10)
        ax.set_ylabel(ylabel, fontsize=10)
        ax.grid(True, linestyle='--', alpha=0.4)
        add_details_below(fig, ax, details)
    fig.suptitle(ses_id, fontsize=11)
    fig.savefig(out_path, dpi=150, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


def _stacked_percent_bars(ax, groups):
    """`groups`: list of (x label, Series of class counts). One 100% bar each,
    over the fitted units only ("Not fitted" ones are left out of the bar and
    of the denominator; n above the bar = fitted units)."""
    cats = [c for c, _ in FITTED_CATEGORIES]
    for i, (_label, counts) in enumerate(groups):
        counts = counts.reindex(cats, fill_value=0)
        total = counts.sum()
        bottom = 0.0
        for cat, color in FITTED_CATEGORIES:
            pct = 100 * counts[cat] / total if total else 0
            if pct > 0:
                ax.bar(i, pct, bottom=bottom, width=0.7, color=color,
                       edgecolor='white', linewidth=1.5)
                if pct >= 4:  # count on a second line only where the segment has room
                    label = f"{pct:.0f}%\n({counts[cat]})" if pct >= 9 else f"{pct:.0f}% ({counts[cat]})"
                    ax.text(i, bottom + pct / 2, label, ha='center',
                            va='center', fontsize=8,
                            color='white' if cat in _DARK_CATEGORIES else '0.15')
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


def plot_percent_positive(cls_long, out_path):
    """% of fitted units (files, or recordings with a recording rule) in each
    class (file_level_classes / classify_recordings rows): one bar per measure
    (all units), then one bar per animal for each measure. Not-fitted units are
    excluded from the bars and the denominators; their number is in the text."""
    animals = ordered_animals(cls_long["Animal"])
    n_panels = 1 + len(INDIV_MEASURES)
    fig = plt.figure(figsize=(3 + 2.2 * len(animals) * len(INDIV_MEASURES), 7.2))
    gs = fig.add_gridspec(2, n_panels, height_ratios=[4, 1.25],
                          width_ratios=[len(INDIV_MEASURES)] + [len(animals)] * len(INDIV_MEASURES))
    ax0 = fig.add_subplot(gs[0, 0])
    _stacked_percent_bars(ax0, [(title, cls_long.loc[cls_long["Measure"] == col, "Category"].value_counts())
                                for col, title, _ in INDIV_MEASURES])
    ax0.set_ylabel(f"% of fitted {unit_name()}", fontsize=11)
    ax0.set_title(f"All {unit_name()}", fontsize=12, weight='bold')
    for k, (col, title, _) in enumerate(INDIV_MEASURES, start=1):
        ax = fig.add_subplot(gs[0, k], sharey=ax0)
        sub = cls_long[cls_long["Measure"] == col]
        _stacked_percent_bars(ax, [(a, sub.loc[sub["Animal"] == a, "Category"].value_counts())
                                   for a in animals])
        ax.set_title(f"{title}, by animal", fontsize=12, weight='bold')
        ax.tick_params(labelleft=False)

    lines = []
    for col, title, _ in INDIV_MEASURES:
        sub = cls_long[cls_long["Measure"] == col]
        c = sub["Category"].value_counts()
        n_all = int(c.sum())
        n_nf = int(c.get("Not fitted", 0))
        n = n_all - n_nf                      # fitted units = denominator
        pct = (lambda k: 100 * k / n) if n else (lambda k: float('nan'))
        n_pos = int(c.get("Positive, significant", 0) + c.get("Positive, n.s.", 0))
        n_files = int(sub["n_files_fitted"].sum())
        lines.append(f"{title}: {'slope' if unit_is_file() else 'mean slope'} > 0 in {n_pos}/{n} "
                     f"fitted {unit_name()} ({pct(n_pos):.1f}%); "
                     f"significantly positive in {c.get('Positive, significant', 0)}/{n} "
                     f"({pct(c.get('Positive, significant', 0)):.1f}%); "
                     f"significantly negative in {c.get('Negative, significant', 0)}/{n} "
                     f"({pct(c.get('Negative, significant', 0)):.1f}%); "
                     f"{n_nf}/{n_all} {unit_name()} not fitted and excluded"
                     + ("" if unit_is_file() else f"  ({n_files} fitted files)"))
    lines.append(f"Per-file OLS of {FIG3_SPEED_BIN_WIDTH_CMS:g} cm/s speed-bin medians (speeds ≥ "
                 f"{MIN_SPEED_CMS:g} cm/s, top {100 - FIG3_SPEED_UPPER_PCTILE:g}% of each file's mobile "
                 f"speeds dropped; files with < 3 speed bins are not fitted; = {slopes_stem()}). "
                 f"A file is significant if its slope p < "
                 f"{INDIV_ALPHA:g} / k (Bonferroni over the k fitted files of its recording, Dunn et al.);")
    if unit_is_file():
        lines.append("unit = file: every file counted on its own; sign = sign of the file's own slope.")
    else:
        lines.append(f"recording significant = {rec_sig_text()} significant; sign = sign of the mean slope "
                     "of its files (its dot in Fig3_recording_slopes).")
    axl = fig.add_subplot(gs[1, :])
    axl.axis('off')
    handles = [plt.Rectangle((0, 0), 1, 1, color=color) for _, color in FITTED_CATEGORIES]
    axl.legend(handles, [c for c, _ in FITTED_CATEGORIES], loc='upper center',
               ncol=len(FITTED_CATEGORIES), frameon=False, fontsize=9)
    axl.text(0.5, 0.55, "\n".join(lines), transform=axl.transAxes, ha='center', va='top',
             fontsize=9, linespacing=1.5)
    fig.suptitle(f"Theta vs. running speed: individual-{unit_name(False)} correlations" + rec_sig_suffix(),
                 fontsize=13, weight='bold')
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


# ---- Recordings significant for both measures (frequency AND dB power) ----
# Only recordings classed significant (CORREL_CATEGORIES "... significant", see
# classify_recordings) for every measure in INDIV_MEASURES are kept; each is put
# in one class by the signs of its two mean slopes. Colours: the significant-positive red and
# significant-negative blue of CORREL_CATEGORIES, and their exact 50/50 RGB
# mixture (violet) for opposite signs.
def _mix_hex(c1, c2):
    """Per-channel RGB average of two '#rrggbb' colours."""
    a = [int(c1[i:i + 2], 16) for i in (1, 3, 5)]
    b = [int(c2[i:i + 2], 16) for i in (1, 3, 5)]
    return '#' + ''.join(f'{round((x + y) / 2):02x}' for x, y in zip(a, b))


_CORREL_COLOR = dict(CORREL_CATEGORIES)
BOTH_SIG_CATEGORIES = [
    ("Both positive",  _CORREL_COLOR["Positive, significant"]),
    ("Opposite signs", _mix_hex(_CORREL_COLOR["Positive, significant"],
                                _CORREL_COLOR["Negative, significant"])),
    ("Both negative",  _CORREL_COLOR["Negative, significant"]),
]
_SIG_SIGN = {"Positive, significant": 1, "Negative, significant": -1}


def both_significant_table(cls_long):
    """One row per recording: each measure's mean slope, smallest file p-value,
    Bonferroni threshold and class, whether the recording is significant for all
    INDIV_MEASURES, and its sign combination (BOTH_SIG_CATEGORIES; empty if not
    significant for both)."""
    cols = [m[0] for m in INDIV_MEASURES]
    vals = ["beta1", "min_pvalue", "alpha_bonf", "n_sig_files", "Category"]
    meta = cls_long.drop_duplicates("Recording").set_index("Recording")[["Animal"]]
    wide = cls_long.pivot(index="Recording", columns="Measure", values=vals)
    out = meta.copy()
    for col in cols:
        for v in vals:
            out[f"{v}_{col}"] = wide[(v, col)]
    signs = pd.DataFrame({col: out[f"Category_{col}"].map(_SIG_SIGN) for col in cols})
    both = signs.notna().all(axis=1)
    out["BothSignificant"] = both
    out["Combination"] = ""
    out.loc[both & (signs > 0).all(axis=1), "Combination"] = "Both positive"
    out.loc[both & (signs < 0).all(axis=1), "Combination"] = "Both negative"
    opp = both & (out["Combination"] == "")
    out.loc[opp, "Combination"] = "Opposite signs"
    out["Direction"] = ""
    out.loc[opp, "Direction"] = signs[opp].apply(
        lambda r: ", ".join(f"{c} {'+' if r[c] > 0 else '−'}" for c in cols), axis=1)
    return out.reset_index()


def plot_both_significant(both_tbl, out_path):
    """Number of recordings significant for both measures, per sign combination:
    all recordings (left) and by animal (right)."""
    sig = both_tbl[both_tbl["BothSignificant"]]
    cats = [c for c, _ in BOTH_SIG_CATEGORIES]
    animals = ordered_animals(both_tbl["Animal"])
    n_all = int(len(both_tbl))
    counts_all = sig["Combination"].value_counts().reindex(cats, fill_value=0)
    counts_an = (sig.groupby("Animal")["Combination"].value_counts().unstack(fill_value=0)
                    .reindex(index=animals, columns=cats, fill_value=0))
    ymax = max(1, int(counts_all.max()))

    fig = plt.figure(figsize=(4 + 1.6 * len(animals), 6.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[4, 1.1], width_ratios=[1.3, len(animals)])
    ax0 = fig.add_subplot(gs[0, 0])
    for i, (cat, color) in enumerate(BOTH_SIG_CATEGORIES):
        ax0.bar(i, counts_all[cat], width=0.7, color=color, edgecolor='k', linewidth=0.6)
        ax0.text(i, counts_all[cat] + 0.02 * ymax, str(counts_all[cat]),
                 ha='center', va='bottom', fontsize=10)
    ax0.set_xticks(range(len(cats)))
    ax0.set_xticklabels(cats, rotation=30, ha='right', fontsize=9)
    ax0.set_ylabel(f"Number of {unit_name()}", fontsize=11)
    ax0.set_title(f"All {unit_name()}\n({len(sig)} of {n_all} significant for both)", fontsize=11, weight='bold')

    ax1 = fig.add_subplot(gs[0, 1], sharey=ax0)
    w = 0.8 / len(cats)
    for j, (cat, color) in enumerate(BOTH_SIG_CATEGORIES):
        x = np.arange(len(animals)) + (j - (len(cats) - 1) / 2) * w
        ax1.bar(x, counts_an[cat], width=w, color=color, edgecolor='k', linewidth=0.6)
        for xi, n in zip(x, counts_an[cat]):
            ax1.text(xi, n + 0.02 * ymax, str(n), ha='center', va='bottom', fontsize=9)
    n_files_an = both_tbl.groupby("Animal").size().reindex(animals, fill_value=0)
    ax1.set_xticks(range(len(animals)))
    ax1.set_xticklabels([f"{a}\n({int(counts_an.loc[a].sum())} of {n_files_an[a]})" for a in animals],
                        fontsize=9)
    ax1.set_title("By animal", fontsize=11, weight='bold')
    ax1.tick_params(labelleft=False)
    for ax in (ax0, ax1):
        ax.set_ylim(0, ymax * 1.15 + 0.5)
        ax.yaxis.get_major_locator().set_params(integer=True)
        ax.spines[['top', 'right']].set_visible(False)

    titles = {col: title for col, title, _ in INDIV_MEASURES}
    opp = sig.loc[sig["Combination"] == "Opposite signs", "Direction"].value_counts()
    opp_txt = "; ".join(f"{d}: {n}" for d, n in opp.items()) if len(opp) else "none"
    lines = [
        f"Kept: {unit_name()} significant for both " + " and ".join(titles.values())
        + f" ({len(sig)} of {n_all} analysed {unit_name()}).",
        f"Significant {unit_name(False)} = {sig_definition()}.",
        f"Opposite signs split: {opp_txt}.",
    ]
    axl = fig.add_subplot(gs[1, :])
    axl.axis('off')
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=c, edgecolor='k', linewidth=0.6)
               for _, c in BOTH_SIG_CATEGORIES]
    axl.legend(handles, cats, loc='upper center', ncol=len(cats), frameon=False, fontsize=9)
    axl.text(0.5, 0.5, "\n".join(lines), transform=axl.transAxes, ha='center', va='top',
             fontsize=9, linespacing=1.5)
    fig.suptitle("Theta frequency and power both modulated by speed: direction" + rec_sig_suffix(),
                 fontsize=12, weight='bold')
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


def save_both_significant(cls_long, out_dir=None):
    """IndividualCorrel_BothSignificant.png + .xlsx (per-recording table and counts)
    -> `out_dir` (None: OUTPUT_DIR)."""
    out_dir = out_dir if out_dir is not None else OUTPUT_DIR
    tbl = both_significant_table(cls_long)
    plot_both_significant(tbl, Path(out_dir) / "IndividualCorrel_BothSignificant.png")
    cats = [c for c, _ in BOTH_SIG_CATEGORIES]
    sig = tbl[tbl["BothSignificant"]]
    counts = (sig.groupby("Animal")["Combination"].value_counts().unstack(fill_value=0)
                 .reindex(index=ordered_animals(tbl["Animal"]), columns=cats, fill_value=0))
    counts.loc[f"All {unit_name()}"] = counts.sum()
    n_recs = tbl.groupby("Animal").size()
    counts["n_both_significant"] = counts[cats].sum(axis=1)
    counts[f"n_{unit_name()}"] = [n_recs.get(a, 0) for a in counts.index[:-1]] + [len(tbl)]
    with pd.ExcelWriter(Path(out_dir) / "IndividualCorrel_BothSignificant.xlsx") as xw:
        tbl.to_excel(xw, sheet_name=f"per_{unit_name(False)}", index=False)
        counts.rename_axis("Animal").reset_index().to_excel(xw, sheet_name="counts", index=False)
    print(counts.to_string())
    return tbl


def individual_fit_classes(df):
    """Per-file OLS fits of every INDIV_MEASURES column (the Dunn Fig. 3 fits:
    fig3_trim_and_bin defaults), the per-file Bonferroni test and the
    classes of the counted unit (REC_SIG_RULE). Returns (cls_long: one row per
    unit -- file with REC_SIG_RULE = 'file' (file_level_classes), else recording
    -- and measure, files_long: one row per file and measure, {measure: its file
    rows}, the fitted time-bin rows, the speed-bin rows, the sorted session ids)."""
    df_clean, df_binned = fig3_trim_and_bin(df)
    meta = (df[["Session", "Recording", "Animal"]].drop_duplicates("Session")
              .sort_values("Session").reset_index(drop=True))
    sessions = meta["Session"].tolist()

    per_file, per_rec = {}, []
    for col, _title, _ylabel in INDIV_MEASURES:
        f = classify_file_fits(fit_per_session_ols(df_binned, col), meta).assign(Measure=col)
        per_file[col] = f
        if not unit_is_file():
            per_rec.append(classify_recordings(f).assign(Measure=col))
    files_long = pd.concat(per_file.values(), ignore_index=True)
    cls_long = file_level_classes(files_long) if unit_is_file() else pd.concat(per_rec, ignore_index=True)
    return cls_long, files_long, per_file, df_clean, df_binned, sessions


# ---- Sessions whose files are ALL significant (IndividualCorrel_AllFilesSignificant) ----
# A session = one recording folder (its .ncs files were recorded together). Per
# INDIV_MEASURES measure, a session counts if every one of its FITTED files is
# significant (file p < INDIV_ALPHA / k, k = its fitted files); files with no
# fit (< 3 speed bins) are left out of k. The count is split by the signs of
# the files' slopes. Denominator = every analysed session (sessions with no
# fitted file are 'Not all significant'); sessions with a single fitted file
# count if that file is significant (their number is given in the figure).
ALL_SIG_CATEGORIES = [
    ("All files significant, positive",    _CORREL_COLOR["Positive, significant"]),
    ("All files significant, negative",    _CORREL_COLOR["Negative, significant"]),
    ("All files significant, mixed signs", _mix_hex(_CORREL_COLOR["Positive, significant"],
                                                    _CORREL_COLOR["Negative, significant"])),
]


def all_files_significant_table(files_long, sig_col="significant", alpha_text=None):
    """One row per session (Recording) and INDIV_MEASURES measure from per-file
    rows (`files_long`: Measure, Session, Recording, Animal, beta1, pvalue and
    the boolean `sig_col`): number of files / fitted files / significant files
    (+ / -), and its class -- ALL_SIG_CATEGORIES if every fitted file is
    significant (split by sign), else 'Not all significant'."""
    rows = []
    for (col, animal, rec), g in files_long.groupby(["Measure", "Animal", "Recording"], sort=True):
        f = g[g["pvalue"].notna()]
        s = f[f[sig_col].astype(bool)]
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


# The rest of the sessions (not all files significant): one light neutral gray,
# the 'Not fitted' gray of CORREL_CATEGORIES lightened, so it cannot be taken for
# any shade of the red / blue / violet file-number gradients.
NOT_ALL_SIG_COLOR = '#e8e7e3'


def _file_count_shade(color, k, k_max):
    """Shade of `color` for a session with k fitted files (1..k_max): light
    (55% white) for 1 file, the colour itself in the middle, darker (70%
    brightness) for k_max files -- more files, darker. One level = the colour."""
    import matplotlib.colors as mcolors
    base = np.array(mcolors.to_rgb(color))
    light, dark = base + 0.55 * (1 - base), base * 0.7
    if k_max <= 1:
        return tuple(base)
    f = (k - 1) / (k_max - 1)          # 0 (1 file) .. 1 (k_max files)
    rgb = light + (base - light) * (2 * f) if f <= 0.5 else base + (dark - base) * (2 * f - 1)
    return tuple(np.clip(rgb, 0, 1))


def plot_all_files_significant(tbl, measures, out_path, sig_text, xname="running speed", note=''):
    """% of sessions whose fitted files are all significant: one 100% bar per
    measure (`measures`: [(column, title), ...]); `sig_text` = the file test,
    `xname` = the correlate, `note` = an extra text line.
    The all-significant part is split by sign (ALL_SIG_CATEGORIES colours) and,
    within each sign, by the session's number of fitted files (lighter = fewer,
    darker = more files); the rest of the sessions are one light gray segment
    (NOT_ALL_SIG_COLOR). Broken y-axis: the lower panel runs from 0 to the
    largest all-significant % of the measures + 2, then '~', and a short upper
    panel ends at 100 %, so the small all-significant segments stay readable."""
    from matplotlib.ticker import MaxNLocator
    n_ses = tbl["Recording"].nunique()
    k_max = int(max(tbl["n_files_fitted"].max() if len(tbl) else 1, 1))
    levels = list(range(1, k_max + 1))
    step = 1.7                         # bar spacing: room for the side labels
    pct_all = [100 * tbl.loc[tbl["Measure"] == c, "AllFilesSignificant"].mean()
               for c, _t in measures if (tbl["Measure"] == c).any()]
    y_top = min(max(pct_all, default=0.0) + 2.0, 100.0)   # upper limit of the lower panel
    broken = y_top < 90                # otherwise one plain 0-100 % axis
    y_hi_lo = 100 - 0.16 / 0.84 * y_top  # lower limit of the upper panel: same % per inch as the lower one

    fig = plt.figure(figsize=(3.0 + 2.0 * len(measures), 7.6))
    outer = fig.add_gridspec(2, 1, height_ratios=[4, 2.1], hspace=0.18)
    if broken:
        inner = outer[0].subgridspec(2, 1, height_ratios=[0.16, 0.84], hspace=0.07)
        ax_hi = fig.add_subplot(inner[0])
        ax = fig.add_subplot(inner[1], sharex=ax_hi)
        axes = (ax_hi, ax)
    else:
        ax_hi, ax = None, fig.add_subplot(outer[0])
        axes = (ax,)
    y_span = y_top if broken else 100.0
    inside_min = 0.07 * y_span         # segments thinner than this are labelled beside the bar

    notes = []
    for i, (col, title) in enumerate(measures):
        t = tbl[tbl["Measure"] == col]
        n_t = len(t)
        x = i * step
        bottom = 0.0
        side = []                      # (segment centre, text) of segments too thin for a label
        for cat, color in ALL_SIG_CATEGORIES:
            cat_bottom = bottom
            for k in levels:
                n = int(((t["Category"] == cat) & (t["n_files_fitted"] == k)).sum())
                if not n:
                    continue
                pct = 100 * n / n_t
                shade = _file_count_shade(color, k, k_max)
                for a in axes:
                    # edge in the segment's own colour: no line between file counts of one sign class
                    a.bar(x, pct, bottom=bottom, width=0.6, color=shade, edgecolor=shade, linewidth=0.4)
                if pct >= inside_min:
                    lum = 0.299 * shade[0] + 0.587 * shade[1] + 0.114 * shade[2]
                    ax.text(x, bottom + pct / 2, str(n), ha='center', va='center', fontsize=8,
                            color='white' if lum < 0.6 else '0.15')
                else:
                    side.append((bottom + pct / 2, f"{cat.split(', ')[1]}, {k} file{'s' if k > 1 else ''}: "
                                                   f"{n} ({pct:.1f}%)"))
                bottom += pct
            if cat_bottom < bottom < 100:   # white line only where the sign class changes
                for a in axes:
                    a.plot([x - 0.3, x + 0.3], [bottom, bottom], color='white', lw=1, solid_capstyle='butt',
                           zorder=3)
        # labels of the thin segments right of the bar, pushed apart so they don't overlap
        y_prev = -np.inf
        for yc, txt in side:
            yl = max(yc, y_prev + 0.06 * y_span)
            ax.annotate(txt, xy=(x + 0.3, yc), xytext=(x + 0.4, yl), fontsize=6.5, va='center', ha='left',
                        color='0.2', arrowprops=dict(arrowstyle='-', color='0.55', lw=0.5))
            y_prev = yl
        n_all = int(t["AllFilesSignificant"].sum())
        rest = 100 - bottom
        if rest > 0:
            for a in axes:
                a.bar(x, rest, bottom=bottom, width=0.6, color=NOT_ALL_SIG_COLOR, edgecolor='white', linewidth=1)
            # label in the upper panel (the gray segment always reaches 100 %)
            a_lab = ax_hi if broken else ax
            y_lab = (y_hi_lo + 100) / 2 if broken else bottom + rest / 2
            a_lab.text(x, y_lab, f"Not all significant: {n_t - n_all} ({100 * (n_t - n_all) / n_t:.0f}%)",
                       ha='center', va='center', fontsize=7.5, color='0.35')
        (ax_hi if broken else ax).annotate(
            f"{n_all}/{n_t} all significant ({100 * n_all / n_t:.0f}%)" if n_t else "",
            xy=(x, 100), xytext=(0, 4), textcoords='offset points', ha='center', va='bottom',
            fontsize=8.5, annotation_clip=False)
        notes.append(f"{title}: {n_all} of {n_t} sessions; "
                     + ", ".join(f"{cat.split(', ')[1]} {int((t['Category'] == cat).sum())}"
                                 for cat, _c in ALL_SIG_CATEGORIES)
                     + "; by fitted files per session: "
                     + ", ".join(f"{k} file{'s' if k > 1 else ''} "
                                 f"{int((t['AllFilesSignificant'] & (t['n_files_fitted'] == k)).sum())}"
                                 f"/{int((t['n_files_fitted'] == k).sum())}" for k in levels))

    ax.set_xticks([i * step for i in range(len(measures))])
    ax.set_xticklabels([title for _c, title in measures], fontsize=10)
    ax.set_xlim(-0.6, (len(measures) - 1) * step + 1.4)
    ax.spines[['top', 'right']].set_visible(False)
    if broken:
        # lower panel 0 .. y_top (its limit is a tick), upper panel a short stretch up to 100
        ax.set_ylim(0, y_top)
        ticks = [v for v in MaxNLocator(nbins=5, steps=[1, 2, 2.5, 5, 10]).tick_values(0, y_top)
                 if 0 <= v <= y_top - 0.08 * y_top]
        ax.set_yticks(ticks + [y_top])
        ax.set_yticklabels([f"{v:g}" for v in ticks] + [f"{y_top:.1f}"])
        ax_hi.set_ylim(y_hi_lo, 100)
        ax_hi.set_yticks([100])
        ax_hi.spines[['top', 'right', 'bottom']].set_visible(False)
        ax_hi.tick_params(axis='x', bottom=False, labelbottom=False)
        # '~' on the y-axis between the panels
        ax.annotate('~', xy=(0, 1), xycoords='axes fraction', xytext=(0, 7), textcoords='offset points',
                    ha='center', va='center', fontsize=17, annotation_clip=False)
        ax.set_ylabel("% of sessions", fontsize=11)
        ax.yaxis.set_label_coords(-0.11, 0.6)
    else:
        ax.set_ylim(0, 100)
        ax.set_yticks(range(0, 101, 20))
        ax.set_ylabel("% of sessions", fontsize=11)

    axl = fig.add_subplot(outer[1])
    axl.axis('off')
    # legend: one column per number of fitted files, one row per sign class
    handles, labels = [], []
    for k in levels:
        for cat, color in ALL_SIG_CATEGORIES:
            handles.append(plt.Rectangle((0, 0), 1, 1, color=_file_count_shade(color, k, k_max)))
            labels.append(f"{cat.split(', ')[1]}, {k} file{'s' if k > 1 else ''}")
    leg = axl.legend(handles, labels, loc='upper center', ncol=len(levels), frameon=False, fontsize=7.5,
                     title="All fitted files significant (darker = more files in the session)",
                     title_fontsize=8, columnspacing=1.0, handlelength=1.4)
    axl.add_artist(leg)
    axl.legend([plt.Rectangle((0, 0), 1, 1, color=NOT_ALL_SIG_COLOR)], ["Not all files significant"],
               loc='upper center', bbox_to_anchor=(0.5, 0.56), frameon=False, fontsize=7.5, handlelength=1.4)
    lines = notes + [
        f"Session = recording folder (its files recorded together); n = {n_ses} analysed sessions = 100%.",
        f"All significant = every fitted file significant ({sig_text}); files with no fit left out. "
        "Numbers in the bars = sessions."
        + (f" y-axis broken (~) between {y_top:.1f}% and 100%." if broken else ""),
        *([note] if note else []),
    ]
    axl.text(0.5, 0.40, "\n".join(textwrap.fill(l, 80) for l in lines), transform=axl.transAxes,
             ha='center', va='top', fontsize=7.5, linespacing=1.4)
    fig.suptitle(f"Sessions with all theta files\nsignificantly correlated with {xname}",
                 fontsize=12, weight='bold', y=0.99)
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


def save_all_files_significant(files_long, out_dir=None):
    """IndividualCorrel_AllFilesSignificant.png + .xlsx (per-session rows, counts
    overall and by animal) -> `out_dir` (None: OUTPUT_DIR)."""
    out_dir = Path(out_dir) if out_dir is not None else OUTPUT_DIR
    tbl = all_files_significant_table(files_long)
    measures = [(col, title) for col, title, _y in INDIV_MEASURES]
    plot_all_files_significant(
        tbl, measures, out_dir / "IndividualCorrel_AllFilesSignificant.png",
        sig_text=f"file slope p < {INDIV_ALPHA:g} / k, k = fitted files of the session")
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
            if name == "counts_all_sessions":
                print(t.to_string())
    return tbl


def run_individual_correlations(df):
    """Per-file OLS fits, Bonferroni tests and the classes of the counted unit
    (REC_SIG_RULE; files by default), one PNG per file in INDIV_DIR, the %
    summary figure, the both-significant figure, the sessions-with-all-files-
    significant figure and IndividualCorrel_per_file.xlsx. With a recording
    unit, RecFileStats/ adds the file-unit versions (with the file unit they
    would repeat the figures here)."""
    INDIV_DIR.mkdir(parents=True, exist_ok=True)
    cls_long, files_long, per_measure, df_clean, df_binned, sessions = individual_fit_classes(df)

    raw_by_ses = dict(tuple(df_clean.groupby("Session")))
    bin_by_ses = dict(tuple(df_binned.groupby("Session")))
    empty_raw, empty_bin = df_clean.iloc[:0], df_binned.iloc[:0]
    for i, ses_id in enumerate(sessions, start=1):
        rows = {col: per_measure[col].set_index("Session").loc[ses_id] for col in per_measure}
        fname = re.sub(r'[^\w.-]', '_', ses_id) + '.png'
        plot_individual_correlation(ses_id, raw_by_ses.get(ses_id, empty_raw),
                                    bin_by_ses.get(ses_id, empty_bin), rows, INDIV_DIR / fname)
        if i % 25 == 0 or i == len(sessions):
            print(f'  individual correlation plots: {i}/{len(sessions)}')

    plot_percent_positive(cls_long, OUTPUT_DIR / "IndividualCorrel_PercentPositive.png")
    save_both_significant(cls_long, OUTPUT_DIR)   # units significant for both measures
    save_all_files_significant(files_long, OUTPUT_DIR)   # sessions with every file significant
    save_individual_correl_tables(cls_long, files_long, OUTPUT_DIR / "IndividualCorrel_per_file.xlsx")
    if not unit_is_file():
        run_recfile_stats(files_long)             # the same with the file as the unit -> RecFileStats/
    return cls_long


def _add_fitted_pcts(t, cats, n_col):
    """Class-count table `t` (one column per class in `cats`): adds n_col (all
    units), <n_col>_fitted and the pct_* columns over the FITTED units only (as
    in the % figures; "Not fitted" stays as a count)."""
    t[n_col] = t[cats].sum(axis=1)
    t[f"{n_col}_fitted"] = t[n_col] - t["Not fitted"]
    n_fit = t[f"{n_col}_fitted"].replace(0, np.nan)
    t["pct_slope_positive"] = 100 * (t["Positive, significant"] + t["Positive, n.s."]) / n_fit
    t["pct_sig_positive"] = 100 * t["Positive, significant"] / n_fit
    t["pct_sig_negative"] = 100 * t["Negative, significant"] / n_fit


def save_individual_correl_tables(cls_long, files_long, out_path):
    """Per-unit (recording, or file with REC_SIG_RULE = 'file') and per-file
    rows plus class counts (all units / by animal) -> `out_path` (.xlsx)."""
    cats = [c for c, _ in CORREL_CATEGORIES]
    n_col = f"n_{unit_name()}"
    overall = (cls_long.groupby("Measure")["Category"].value_counts().unstack(fill_value=0)
                       .reindex(columns=cats, fill_value=0))
    by_animal = (cls_long.groupby(["Measure", "Animal"])["Category"].value_counts()
                         .unstack(fill_value=0).reindex(columns=cats, fill_value=0))
    for t in (overall, by_animal):
        _add_fitted_pcts(t, cats, n_col)
    file_cols = ["Measure", "Session", "Animal", "Recording", "beta1", "beta1_se", "intercept",
                 "r", "r2", "pvalue", "k_files", "alpha_bonf", "significant", "n_bins", "Category"]
    with pd.ExcelWriter(out_path) as xw:
        if not unit_is_file():
            rec_cols = ["Measure", "Recording", "Animal", "beta1", "beta1_min", "beta1_max", "n_files",
                        "n_files_fitted", "alpha_bonf", "min_pvalue", "n_sig_files", "n_sig_files_pos",
                        "n_sig_files_neg", "n_sig_files_opposite", "sig_rule", "significant", "Category"]
            cls_long[rec_cols].to_excel(xw, sheet_name="per_recording", index=False)
        files_long[file_cols].to_excel(xw, sheet_name="per_file", index=False)
        overall.reset_index().to_excel(xw, sheet_name=f"counts_all_{unit_name()}", index=False)
        by_animal.reset_index().to_excel(xw, sheet_name="counts_by_animal", index=False)
    print(overall.to_string())


# %% ==================== Per-file statistics (RecFileStats) ====================
#
# The slope plot and the % figure above count recordings (one dot / one unit per
# recording folder). RecFileStats/ draws them again with the .ncs FILE as the
# unit, from the same per-file fits (classify_file_fits rows):
#   FileSlopes_<measure>.png/.xlsx   one dot per fitted file (its own OLS slope),
#       coloured by animal; significant files (p < INDIV_ALPHA / k, k = fitted
#       files of its recording) outlined in black; black bar = per-animal mean
#       of the file slopes. Group tests of the file slopes against 0:
#         * one-sample t-test and Wilcoxon signed-rank on all fitted files,
#           files treated as independent;
#         * linear mixed model beta1 ~ 1 + (1 | Recording), which allows for
#           files of one recording (same running-speed trace) being alike.
#   IndividualCorrel_PercentPositive_Files.png   the 4 slope classes as % of the
#       fitted files (not-fitted files excluded), all + by animal; each file
#       classed by its own slope sign and its own p < INDIV_ALPHA / k.
#   IndividualCorrel_FileClasses.xlsx   per-file rows and class counts.
# Only INDIV_MEASURES (Frequency, PowerdB). Re-draw from the saved parquet with
# StndAln_ThetaVsSpeed_RecFileStats.py.

REC_FILE_DIR = OUTPUT_DIR / 'RecFileStats'


def _darker(color, factor=0.6):
    """`color` with its RGB scaled by `factor` (thin edge of the n.s. dots)."""
    import matplotlib.colors as mcolors
    return tuple(c * factor for c in mcolors.to_rgb(color))


def summarise_file_slopes(file_rows):
    """Group tests of the per-file OLS slopes (fitted files of classify_file_fits
    rows) against 0: one-sample t and Wilcoxon on the files as independent
    points, and the LMM beta1 ~ 1 + (1 | Recording). Returns (stats dict,
    fitted file rows, per-animal table)."""
    f = file_rows[file_rows["beta1"].notna()].copy()
    slopes = f["beta1"].to_numpy()
    n = len(slopes)
    t_res = ttest_1samp(slopes, 0.0) if n >= 2 else None
    try:
        w_res = wilcoxon(slopes)
    except ValueError:
        w_res = None

    lmm = dict(lmm_beta1=np.nan, lmm_se=np.nan, lmm_z=np.nan, lmm_pvalue=np.nan,
               lmm_var_recording=np.nan, lmm_var_residual=np.nan, lmm_converged=False)
    # the recording variance needs >= 1 recording with several files
    if n >= 3 and 2 <= f["Recording"].nunique() < n:
        # slopes are rescaled to unit SD for the fit (the optimiser struggles with
        # tiny values such as Hz per cm/s); estimate and SE are scaled back, z and p
        # are unchanged by the scaling
        scale = slopes.std(ddof=1) or 1.0
        d = f.assign(y=f["beta1"] / scale)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            res = smf.mixedlm("y ~ 1", d, groups=d["Recording"]).fit(reml=True)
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
        "n_files_not_fitted": int(file_rows["beta1"].isna().sum()),
        "n_recordings": f["Recording"].nunique(),
        "n_animals": f["Animal"].nunique(),
        "beta1_mean": slopes.mean() if n else np.nan,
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


def plot_file_slopes(f, grp, ylabel, title, out_path):
    """One dot per fitted file (its own OLS slope), grouped and coloured by
    animal; significant files (p < INDIV_ALPHA / k) outlined in black; black bar =
    per-animal mean of the file slopes; group tests below the plot."""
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
                          label=f"Significant (p < {INDIV_ALPHA:g} / k): black outline"),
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
        f"Significant = file slope p < {INDIV_ALPHA:g} / k (k = fitted files of its recording). "
        "Black bars: per-animal mean of file slopes",
    ])
    add_details_below(fig, ax, details, legend_handles=handles, legend_ncol=2)
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


def run_recfile_stats(files_long, out_dir=None):
    """Per-file versions of Fig3_recording_slopes_<measure>.png (INDIV_MEASURES
    only) and IndividualCorrel_PercentPositive.png -> `out_dir` (RecFileStats).
    `files_long`: classify_file_fits rows of every INDIV_MEASURES measure.
    `out_dir` None: REC_FILE_DIR."""
    global REC_SIG_RULE
    out_dir = Path(out_dir) if out_dir is not None else REC_FILE_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    units = {"Frequency": "Hz", **{m[0]: m[4] for m in POWER_MEASURES}}
    for col, _title, _ylabel in INDIV_MEASURES:
        rows = files_long[files_long["Measure"] == col]
        grp, f, per_animal = summarise_file_slopes(rows)
        plot_file_slopes(f, grp, ylabel=f"β₁ ({units[col]} per cm/s)",
                         title=f"Theta {col} vs. Speed slope (per file)",
                         out_path=out_dir / f"FileSlopes_{col}.png")
        file_cols = ["Session", "Recording", "Animal", "beta1", "beta1_se", "intercept", "r", "r2",
                     "pvalue", "k_files", "alpha_bonf", "significant", "n_bins", "Category"]
        with pd.ExcelWriter(out_dir / f"FileSlopes_{col}.xlsx") as xw:
            rows[file_cols].rename(columns={"Session": "File"}).to_excel(xw, sheet_name="per_file", index=False)
            per_animal.to_excel(xw, sheet_name="per_animal", index=False)
            pd.DataFrame([grp]).to_excel(xw, sheet_name="group_test", index=False)
        print(f"{col} per file: beta1 = {grp['beta1_mean']:.4g} +/- {grp['beta1_sem']:.3g} SEM, "
              f"n = {grp['n_files']} files; t p = {grp['t_pvalue']:.3g}, Wilcoxon p = "
              f"{grp['wilcoxon_pvalue']:.3g}; LMM beta1 = {grp['lmm_beta1']:.4g}, p = {grp['lmm_pvalue']:.3g}"
              f"{'' if grp['lmm_converged'] else ' (not converged)'}; significant +{grp['n_sig_positive']} "
              f"/ -{grp['n_sig_negative']}")

    prev_rule = REC_SIG_RULE
    REC_SIG_RULE = 'file'        # read by the % figure's texts
    try:
        cls_f = file_level_classes(files_long)
        plot_percent_positive(cls_f, out_dir / "IndividualCorrel_PercentPositive_Files.png")
        cats = [c for c, _ in CORREL_CATEGORIES]
        with pd.ExcelWriter(out_dir / "IndividualCorrel_FileClasses.xlsx") as xw:
            cls_f.rename(columns={"Recording": "File", "Folder": "Recording"}).to_excel(
                xw, sheet_name="per_file", index=False)
            for name, keys in (("counts_all_files", ["Measure"]), ("counts_by_animal", ["Measure", "Animal"])):
                t = (cls_f.groupby(keys)["Category"].value_counts().unstack(fill_value=0)
                          .reindex(columns=cats, fill_value=0))
                _add_fitted_pcts(t, cats, "n_files")
                t.reset_index().to_excel(xw, sheet_name=name, index=False)
                if name == "counts_all_files":
                    print(t.to_string())
    finally:
        REC_SIG_RULE = prev_rule
    print(f"Per-file statistics -> {out_dir}")


# %% ==================== Arena / session-type / animal-controlled comparisons =========
#
# The figures above pool every file (some also split it by animal). This section
# draws each of them again split into groups, at the three levels of
# ACG_ArenaSessionType_StatsComparison_v2.py (arena and session type parsed from
# the recording folder the same way), into COMPARISON_DIR/<level>:
#   SessionType/<arena>         session types within each arena
#                                 Open: Cntrl, Rotate, Zero | Linear: 0, 90, 180, 270
#                                 Circle: Stnd, NoRot, Rot
#   ArenaType                   Circle / Linear / Open, session types pooled
#   AnimalControlledArenaType   only the animals recorded in both arenas,
#                                 Circle vs Open (Fa8477, Fa5834) and Linear vs
#                                 Open (Fa1059, Fa23BD), side by side, each with
#                                 its own statistics (they are not tested
#                                 against each other)
# Figures per level (same names as the pooled ones):
#   * <measure>_vs_Speed_MixedModel.png -- one panel per group, each with its own
#     LMM (response ~ Speed + (1 | file), REML, mobile speed bins). Whether the
#     slopes differ: response ~ Speed * group + (1 | file), fit by ML, likelihood-
#     ratio test against a common slope (response ~ Speed + group + (1 | file)),
#     and pairwise Wald contrasts of the group slopes, Holm-corrected.
#   * Fig3_recording_slopes_<measure>.png -- the Dunn Fig. 3 per-file OLS slopes
#     (90th-percentile cut), channels averaged within a recording; per group the
#     one-sample t / Wilcoxon test against 0 (as the pooled figure), across groups
#     Kruskal-Wallis + pairwise Mann-Whitney U, Holm-corrected (recordings treated
#     as independent).
#   * IndividualCorrel_PercentPositive.png -- the 5 slope classes per group.
#   * SpeedModulated_Proportion.png -- % of recordings speed-modulated
#     (significant, either sign -- classify_recordings) per group, split into
#     significantly positive and negative; per-animal % as markers.
#   * IndividualCorrel_BothSignificant.png -- % of recordings significant for
#     both Frequency and PowerdB, split by the signs of the two mean slopes.
# UNIT: since 9 Dec 2026 (REC_SIG_RULE = 'file') the slope figures are
# Fig3_file_slopes_<measure>.png with one dot per FILE, and every proportion
# below counts FILES (each classed by its own slope and p < INDIV_ALPHA / k);
# read "file" for "recording" in the rest of this header. The mixed models are
# unchanged.
# Proportions (MODULATION_TESTS, and 'both significant'): unit = one recording,
# denominator = every analysed recording of the group (not-fitted recordings
# included, as in the pooled % figure); each recording keeps its class from the
# per-recording Bonferroni test (a recording's group is set by its folder, so
# all its files are in one group). Test: chi-square of independence on
# groups x (yes, no), then pairwise chi-square (Yates for 2 x 2), Holm-corrected
# within each measure and test. Recordings are treated as independent, although
# several come from the same animal and day.
# Every table -> ThetaVsSpeed_Comparison_Stats.xlsx (sheets '<prefix>_<table>',
# prefix 'Ses<arena>', 'Arena', 'AC<A><B>') + ThetaVsSpeed_Comparison_AllStats.csv.

COMPARISON_DIR = OUTPUT_DIR / 'Comparisons'
CMP_ARENA_TYPES = ['Circle', 'Linear', 'Open']
CMP_ARENA_SESSION_TYPES = {
    'Open':   ['Cntrl', 'Rotate', 'Zero'],
    'Linear': ['0', '90', '180', '270'],
    'Circle': ['Stnd', 'NoRot', 'Rot'],
}
# {name: (animals, arenas)} -- each uses only the animals recorded in all its arenas
CMP_ANIMAL_CONTROLLED = {
    'Circle_vs_Open': (['Fa8477', 'Fa5834'], ['Circle', 'Open']),
    'Linear_vs_Open': (['Fa1059', 'Fa23BD'], ['Linear', 'Open']),
}
CMP_ALPHA = 0.05
# Speed-modulation proportions, per INDIV_MEASURES measure: (key, label, classes counted as 'yes')
MODULATION_TESTS = [
    ("modulated",    "Speed-modulated (significant, either sign)",
     {"Positive, significant", "Negative, significant"}),
    ("sig_positive", "Significantly positive", {"Positive, significant"}),
    ("sig_negative", "Significantly negative", {"Negative, significant"}),
]
BOTH_TEST_LABEL = "Significant for both " + " and ".join(t for _c, t, _y in INDIV_MEASURES)
ANIMAL_MARKERS = {'Fa8477': 'o', 'Fa1059': 's', 'Fa23BD': '^', 'Fa5834': 'v'}
# figure layout (inches / points)
CMP_PLOT_H = 4.3
CMP_LINE_IN = 0.17           # stats text height per line
CMP_LEGEND_ROW_IN = 0.27     # legend height per row
CMP_CHARS_PER_IN = 16        # stats text wrap width
CMP_STATS_FS = 8
CMP_LEGEND_NCOL = 4
CMP_DPI = 200


def extract_arena_type(path):
    """'Circle' / 'Linear' / 'Open' from a recording folder (a path component), else None."""
    for part in re.split(r'[\\/]+', str(path)):
        for arena in CMP_ARENA_TYPES:
            if part.strip().lower() == arena.lower():
                return arena
    return None


def extract_session_type(path, arena):
    """Session type from the last folder name (as ACG_ArenaSessionType_StatsComparison_v2.py)."""
    if arena is None:
        return None
    label = re.split(r'[\\/]+', str(path).strip())[-1].strip().lower()
    if arena == 'Open':
        for t in CMP_ARENA_SESSION_TYPES['Open']:
            if t.lower() in label:
                return t
    elif arena == 'Linear':
        m = re.search(r'_(270|180|90|0)$', label)
        if m:
            return m.group(1)
    elif arena == 'Circle':
        if 'norot' in label:          # before 'rot', which it contains
            return 'NoRot'
        if 'stnd' in label:
            return 'Stnd'
        if 'rot' in label:
            return 'Rot'
    return None


def session_table(df):
    """One row per analysed file (Session): Recording, Animal, ArenaType, SessionType."""
    meta = (df[["Session", "Recording", "Animal"]].drop_duplicates("Session")
              .sort_values("Session").reset_index(drop=True))
    meta["ArenaType"] = meta["Recording"].map(extract_arena_type)
    meta["SessionType"] = [extract_session_type(r, a)
                           for r, a in zip(meta["Recording"], meta["ArenaType"])]
    for col, what in (("ArenaType", "arena type"), ("SessionType", "session type")):
        bad = meta.loc[meta[col].isna(), "Recording"].unique()
        if len(bad):
            print(f'WARNING: {len(bad)} recording(s) with no recognizable {what} '
                  f'(left out of the comparisons that need it): {sorted(bad)}')
    return meta


def _group_label(g):
    """Display label: Linear session types are angles."""
    return f'{g}°' if str(g).isdigit() else str(g)


def animal_marker(label, default='P'):
    label = str(label).upper()
    for animal_id, marker in ANIMAL_MARKERS.items():
        if animal_id[2:].upper() in label:
            return marker
    return default


@dataclass
class Comparison:
    """One set of groups compared with each other. `meta`: its files (session_table
    rows) with the group label in column 'Group'."""
    name: str        # workbook sheet prefix
    title: str
    noun: str        # plural, e.g. 'arena types'
    order: list      # groups present, in plotting order
    meta: pd.DataFrame

    def sessions(self, group=None):
        m = self.meta if group is None else self.meta[self.meta["Group"] == group]
        return set(m["Session"])


def _make_comparison(name, title, noun, col, wanted, meta):
    m = meta[meta[col].isin(wanted)].copy()
    m["Group"] = m[col]
    return Comparison(name, title, noun, [g for g in wanted if (m["Group"] == g).any()], m)


def build_comparison_levels(meta, out_dir):
    """[(level name, output folder, [Comparison, ...]), ...]: session types per arena,
    arena types, animal-controlled arena types."""
    levels = []
    for arena in CMP_ARENA_TYPES:
        c = _make_comparison(f'Ses{arena}', f'{arena} arena', 'session types', 'SessionType',
                             CMP_ARENA_SESSION_TYPES[arena], meta[meta["ArenaType"] == arena])
        if len(c.meta):
            levels.append((f'Session types, {arena}', Path(out_dir) / 'SessionType' / arena, [c]))
    levels.append(('Arena types', Path(out_dir) / 'ArenaType',
                   [_make_comparison('Arena', 'Arena types', 'arena types', 'ArenaType',
                                     CMP_ARENA_TYPES, meta)]))
    ac = []
    for _name, (animals, arenas) in CMP_ANIMAL_CONTROLLED.items():
        sel = meta[meta["Animal"].str.lower().isin({a.lower() for a in animals})]
        order = [a for a in CMP_ARENA_TYPES if a in arenas]
        c = _make_comparison('AC' + ''.join(order), f'{" + ".join(animals)} only', 'arena types',
                             'ArenaType', order, sel)
        for arena in order:
            missing = [a for a in animals
                       if not ((c.meta["Animal"].str.lower() == a.lower()) & (c.meta["Group"] == arena)).any()]
            if missing:
                print(f'WARNING ({c.name}): no files of {missing} in the {arena} arena.')
        if len(c.meta):
            ac.append(c)
    if ac:
        levels.append(('Animal-controlled arena types', Path(out_dir) / 'AnimalControlledArenaType', ac))
    return levels


# ---- statistics ----

def _holm(p):
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.any():
        out[ok] = multipletests(p[ok], method='holm')[1]
    return out


def _insufficient(note=''):
    return {'test': 'insufficient data', 'stat_name': '', 'statistic': np.nan, 'dof': np.nan,
            'p_raw': np.nan, 'note': note}


def _finish_pairs(rows):
    if rows:
        p_holm = _holm([r['p_raw'] for r in rows])
        for r, ph in zip(rows, p_holm):
            r['p_holm'] = ph
            r['significant'] = bool(np.isfinite(ph) and ph < CMP_ALPHA)
    return rows


def chi_square_by_group(counts):
    """`counts`: [(group, n_yes, n_total), ...]. Chi-square test of independence on
    groups x (yes, no), then pairwise chi-square tests (Yates-corrected, 2 x 2),
    Holm-corrected. Returns (omnibus dict, pairwise rows)."""
    present = [(g, k, n) for g, k, n in counts if n > 0]
    arr = np.array([[k, n - k] for _g, k, n in present], dtype=float).reshape(-1, 2)
    if len(present) < 2:
        return _insufficient('fewer than 2 groups'), []
    if (arr.sum(axis=0) == 0).any():
        return _insufficient('all files in the same class'), []
    c2, p, dof, expected = chi2_contingency(arr)
    note = f'Chi-square, {unit_name()} treated as independent ({int(arr.sum())} {unit_name()})'
    n_low = int((expected < 5).sum())
    if n_low:
        note += f'; {n_low} of {expected.size} expected counts < 5, approximation may be unreliable'
    omni = {'test': 'Chi-square test of independence', 'stat_name': 'χ²', 'statistic': c2,
            'dof': dof, 'p_raw': p, 'note': note}
    rows = []
    for i, j in combinations(range(len(present)), 2):
        sub = arr[[i, j]]
        if (sub.sum(axis=0) == 0).any():
            c, pp, d = np.nan, np.nan, np.nan
        else:
            c, pp, d, _e = chi2_contingency(sub)
        rows.append({'comparison': f'{present[i][0]} vs {present[j][0]}',
                     'test': 'Pairwise chi-square (Yates)', 'stat_name': 'χ²',
                     'statistic': c, 'dof': d, 'p_raw': pp})
    return omni, _finish_pairs(rows)


def kw_mwu_by_group(values):
    """`values`: {group: array}. Kruskal-Wallis omnibus + pairwise two-sided
    Mann-Whitney U, Holm-corrected. Returns (omnibus dict, pairwise rows)."""
    groups = {g: np.asarray(v, dtype=float)[np.isfinite(np.asarray(v, dtype=float))]
              for g, v in values.items()}
    groups = {g: v for g, v in groups.items() if len(v)}
    if len(groups) < 2 or any(len(v) < 2 for v in groups.values()):
        return _insufficient('fewer than 2 groups with >= 2 values'), []
    try:
        h, p = kruskal(*groups.values())
    except ValueError as e:            # e.g. all values identical
        return _insufficient(str(e)), []
    omni = {'test': 'Kruskal-Wallis', 'stat_name': 'H', 'statistic': h,
            'dof': len(groups) - 1, 'p_raw': p,
            'note': f'{unit_name().capitalize()} treated as independent (several {unit_name()} per animal)'}
    rows = []
    for a, b in combinations(groups, 2):
        u = mannwhitneyu(groups[a], groups[b], alternative='two-sided')
        rows.append({'comparison': f'{a} vs {b}', 'test': 'Mann-Whitney U', 'stat_name': 'U',
                     'statistic': u.statistic, 'dof': np.nan, 'p_raw': u.pvalue})
    return omni, _finish_pairs(rows)


def mixed_model_slope_test(d, response, order):
    """Do the speed slopes differ between the groups (column 'Group') of `d`?
    response ~ Speed * group + (1 | Session) against response ~ Speed + group +
    (1 | Session), both fit by ML: likelihood-ratio test, plus pairwise Wald
    contrasts of the group slopes of the interaction model, Holm-corrected.
    Returns (omnibus dict, pairwise rows)."""
    d = d.dropna(subset=[response, "Speed"]).copy()
    present = [g for g in order if (d["Group"] == g).any()]
    if len(present) < 2:
        return _insufficient('fewer than 2 groups'), []
    ks = range(1, len(present))
    for k in ks:                       # treatment coding, first group = reference
        d[f"g{k}"] = (d["Group"] == present[k]).astype(float)
        d[f"sg{k}"] = d[f"g{k}"] * d["Speed"]
    base = f"{response} ~ Speed" + "".join(f" + g{k}" for k in ks)
    full = base + "".join(f" + sg{k}" for k in ks)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r_full = smf.mixedlm(full, d, groups=d["Session"]).fit(reml=False)
            r_base = smf.mixedlm(base, d, groups=d["Session"]).fit(reml=False)
    except Exception as e:  # noqa: BLE001
        return _insufficient(f'fit failed: {type(e).__name__}: {e}'), []
    lr = max(2 * (r_full.llf - r_base.llf), 0.0)
    dof = len(present) - 1
    omni = {'test': 'LMM likelihood-ratio test, Speed x group vs common slope (ML)',
            'stat_name': 'χ²', 'statistic': lr, 'dof': dof, 'p_raw': float(chi2.sf(lr, dof)),
            'converged': bool(r_full.converged and r_base.converged),
            'n_bins': int(r_full.nobs), 'n_files': int(d["Session"].nunique()),
            'note': f'{response} ~ Speed * group + (1 | file), ML, {int(r_full.nobs)} speed bins '
                    f'from {d["Session"].nunique()} files'}
    fe = r_full.fe_params
    cov = r_full.cov_params().loc[fe.index, fe.index].to_numpy()

    def _slope_vec(k):
        v = np.zeros(len(fe))
        v[fe.index.get_loc("Speed")] = 1.0
        if k:
            v[fe.index.get_loc(f"sg{k}")] = 1.0
        return v

    rows = []
    for i, j in combinations(range(len(present)), 2):
        c = _slope_vec(i) - _slope_vec(j)
        diff = float(c @ fe.to_numpy())
        se = float(np.sqrt(c @ cov @ c))
        z = diff / se if se > 0 else np.nan
        rows.append({'comparison': f'{present[i]} vs {present[j]}', 'test': 'Wald contrast of slopes',
                     'stat_name': 'z', 'statistic': z, 'dof': np.nan,
                     'p_raw': float(2 * norm.sf(abs(z))) if np.isfinite(z) else np.nan,
                     'slope_a': float(_slope_vec(i) @ fe.to_numpy()),
                     'slope_b': float(_slope_vec(j) @ fe.to_numpy()),
                     'slope_diff': diff, 'slope_diff_se': se})
    return omni, _finish_pairs(rows)


def _fmt_p(p):
    if p is None or not np.isfinite(p):
        return 'n/a'
    return '< 0.001' if p < 0.001 else f'{p:.3f}'


def _stars(p):
    if p is None or not np.isfinite(p):
        return ''
    return '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < CMP_ALPHA else 'n.s.'


def _pair_label(cmp):
    return ' vs '.join(_group_label(g) for g in str(cmp).split(' vs '))


def _test_lines(omni, rows, pairwise=True):
    """Omnibus test (+ the Holm-corrected pairwise tests) as text lines."""
    if omni['test'] == 'insufficient data':
        return ['Insufficient data for a test' + (f" ({omni['note']})" if omni.get('note') else '')]
    dof = f"({int(omni['dof'])})" if np.isfinite(omni.get('dof', np.nan)) else ''
    lines = [f"{omni['test']}: {omni['stat_name']}{dof} = {omni['statistic']:.3f}, "
             f"p = {_fmt_p(omni['p_raw'])} {_stars(omni['p_raw'])}"]
    if pairwise and rows:
        lines.append(f"Pairwise ({rows[0]['test'].replace('Pairwise ', '')}, Holm):")
        for r in rows:
            extra = (f"Δβ = {r['slope_diff']:+.3g}, " if 'slope_diff' in r else '')
            fmt = '.1f' if r['stat_name'] == 'U' else '.3f'
            lines.append(f"  {_pair_label(r['comparison'])}: {extra}{r['stat_name']} = "
                         f"{r['statistic']:{fmt}}, p = {_fmt_p(r['p_raw'])}, "
                         f"p(Holm) = {_fmt_p(r['p_holm'])} {_stars(r['p_holm'])}")
    return lines


def _test_rows(omni, rows, **tags):
    """Omnibus + pairwise rows of one test as a table."""
    out = [{**tags, 'comparison': 'omnibus', **omni}]
    out += [{**tags, **r} for r in rows]
    return out


# ---- figure layout ----

def _draw_brackets(ax, pairs, y_base, y_step, y_text):
    """Line + stars over every (x1, x2, p) with p < CMP_ALPHA, narrower spans lowest.
    Returns the y of the highest line, or None."""
    sig = sorted((abs(x2 - x1), min(x1, x2), max(x1, x2), _stars(p))
                 for x1, x2, p in pairs if p is not None and np.isfinite(p) and p < CMP_ALPHA)
    y = y_base
    for _span, x1, x2, stars in sig:
        ax.plot([x1, x2], [y, y], color='k', lw=1, clip_on=False, zorder=5)
        ax.text((x1 + x2) / 2, y + y_text, stars, ha='center', va='center', fontsize=12,
                fontweight='bold', clip_on=False, zorder=5)
        y += y_step
    return y - y_step if sig else None


def _fit_ylim(ax, y_lo, top, pairs):
    """Brackets above `top` and a y-range that holds them."""
    span = max(top - y_lo, 1e-9)
    y_hi = _draw_brackets(ax, pairs, top + 0.06 * span, 0.09 * span, 0.03 * span)
    ax.set_ylim(y_lo, max(top, y_hi if y_hi is not None else top) + 0.08 * span)


def _pairs_at(rows, pos):
    """(x1, x2, p_holm) of pairwise rows whose two groups are in `pos` {group: x}."""
    out = []
    for r in rows:
        a, b = [s.strip() for s in str(r['comparison']).split(' vs ')]
        if a in pos and b in pos:
            out.append((pos[a], pos[b], r['p_holm']))
    return out


def _wrap_lines(lines, width_in):
    width = max(40, int(width_in * CMP_CHARS_PER_IN))
    return [w for line in lines for w in (textwrap.wrap(line, width, subsequent_indent='    ') or [''])]


def _comparison_figure(comps, panels, draw_panel, info, panel_w, out_path, suptitle, share_y=True):
    """One subfigure per Comparison in `comps`, side by side. Each holds a row of
    panels -- `panels(comp)` -> panel keys, `draw_panel(ax, comp, key, i)` -> labelled
    artists for the legend, `panel_w(comp, key)` -> width (in) -- with its legend and
    the `info(comp)` text lines underneath. share_y: one y-range over every panel."""
    keys = [panels(c) for c in comps]
    widths = [max(4.2, sum(panel_w(c, k) for k in ks)) for c, ks in zip(comps, keys)]
    # throw-away pass to count each subfigure's legend entries
    probe = plt.figure()
    n_handles = []
    for c, ks in zip(comps, keys):
        labels = set()
        for i, k in enumerate(ks):
            labels |= {a.get_label() for a in draw_panel(probe.add_subplot(), c, k, i)}
        n_handles.append(len(labels))
    plt.close(probe)
    lines = [_wrap_lines(info(c), w - 0.3) for c, w in zip(comps, widths)]
    n_leg = [int(np.ceil(n / CMP_LEGEND_NCOL)) for n in n_handles]
    info_h = max(len(l) * CMP_LINE_IN + n * CMP_LEGEND_ROW_IN for l, n in zip(lines, n_leg)) + 0.3

    fig = plt.figure(figsize=(sum(widths) + 0.3 * (len(comps) - 1), CMP_PLOT_H + info_h + 0.6),
                     layout='constrained')
    subfigs = fig.subfigures(1, len(comps), width_ratios=widths, wspace=0.03, squeeze=False)[0]
    data_axes = []
    for sf, c, ks, ls, n in zip(subfigs, comps, keys, lines, n_leg):
        gs = sf.add_gridspec(2, len(ks), height_ratios=[CMP_PLOT_H, info_h],
                             width_ratios=[panel_w(c, k) for k in ks])
        handles = {}
        for i, k in enumerate(ks):
            ax = sf.add_subplot(gs[0, i])
            for a in draw_panel(ax, c, k, i):
                handles.setdefault(a.get_label(), a)
            ax.spines[['top', 'right']].set_visible(False)
            data_axes.append(ax)
        ax_info = sf.add_subplot(gs[1, :])
        ax_info.axis('off')
        if handles:
            ax_info.legend(list(handles.values()), list(handles.keys()), loc='upper center',
                           ncol=CMP_LEGEND_NCOL, fontsize=8, frameon=False)
        ax_info.text(0.5, 1 - (n * CMP_LEGEND_ROW_IN + 0.08) / info_h, '\n'.join(ls),
                     transform=ax_info.transAxes, ha='center', va='top', fontsize=CMP_STATS_FS,
                     linespacing=1.3)
        sf.suptitle(c.title, fontsize=11, weight='bold')
    if share_y:
        plu.match_ylims(data_axes)
    fig.suptitle(suptitle, fontsize=12, weight='bold')
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=CMP_DPI, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)
    print(f'  saved {out_path}')


def _animal_scatter(ax, x, y, animals, s=25, **kw):
    """Points coloured by animal (ANIMAL_COLORS), one labelled artist per animal."""
    out = []
    animals = pd.Series(list(animals))
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    for a in ordered_animals(animals):
        m = (animals == a).to_numpy()
        out.append(ax.scatter(x[m], y[m], s=s, color=animal_color(a), marker=animal_marker(a),
                              edgecolor='k', linewidth=0.5, label=a, **kw))
    return out


# ---- 1. mixed model per group ----

def _cmp_mixed_models(comps, df_stats, df_excl, out_dir, tables):
    """<measure>_vs_Speed_MixedModel.png: per group its own LMM, plus the Speed x
    group slope test."""
    measures = [("Frequency", "Theta Frequency [Hz]", "Theta frequency vs. speed",
                 "ThetaFrequency_vs_Speed_MixedModel")]
    measures += [(col, ylabel, title, f"ThetaPower{suffix}_vs_Speed_MixedModel")
                 for col, suffix, ylabel, title, _u in POWER_MEASURES]
    fit_rows, test_rows = [], []
    for col, ylabel, title, stem in measures:
        fits, data, tests = {}, {}, {}
        for c in comps:
            grp = c.meta.set_index("Session")["Group"]
            d_all = df_stats[df_stats["Session"].isin(grp.index)].dropna(subset=[col])
            d_all = d_all.assign(Group=d_all["Session"].map(grp))
            e_all = df_excl[df_excl["Session"].isin(grp.index)].dropna(subset=[col])
            e_all = e_all.assign(Group=e_all["Session"].map(grp))
            for g in c.order:
                d, e = d_all[d_all["Group"] == g], e_all[e_all["Group"] == g]
                data[c.name, g] = (d, e)
                row = {'comparison_set': c.name, 'measure': col, 'group': g, 'n_bins': len(d),
                       'n_files': d["Session"].nunique(), 'n_recordings': d["Recording"].nunique(),
                       'n_animals': d["Animal"].nunique()}
                res = None
                if d["Session"].nunique() >= 2 and len(d) >= 5:
                    try:
                        with warnings.catch_warnings():
                            warnings.simplefilter("ignore")
                            res = fit_mixed_model(d, col)
                        lo, hi = res.conf_int().loc["Speed"]
                        row.update(slope=res.params["Speed"], slope_se=res.bse["Speed"],
                                   ci_low=lo, ci_high=hi, z=res.tvalues["Speed"],
                                   p=res.pvalues["Speed"], intercept=res.params["Intercept"],
                                   re_var=res.cov_re.iloc[0, 0], resid_var=res.scale,
                                   converged=res.converged)
                    except Exception as ex:  # noqa: BLE001
                        res = None
                        row['error'] = f'{type(ex).__name__}: {ex}'
                else:
                    row['error'] = 'fewer than 2 files or 5 speed bins'
                fits[c.name, g] = res
                fit_rows.append(row)
            tests[c.name] = mixed_model_slope_test(d_all, col, c.order)
            test_rows += _test_rows(*tests[c.name], comparison_set=c.name, measure=col)

        def draw(ax, c, g, i):
            d, e = data[c.name, g]
            res = fits[c.name, g]
            out = []
            if len(e):
                out.append(ax.scatter(e["Speed"], e[col], color=EXCLUDED_COLOR, edgecolor='#707070',
                                      linewidth=0.5, alpha=0.8, s=18,
                                      label=f"< {MIN_SPEED_CMS:g} cm/s (not in fit)"))
                ax.axvline(MIN_SPEED_CMS, color='#707070', linestyle=':', linewidth=1)
            out += _animal_scatter(ax, d["Speed"], d[col], d["Animal"], s=18, alpha=0.8)
            if res is not None:
                x = np.linspace(d["Speed"].min(), d["Speed"].max(), 100)
                y, lo, hi = fixed_effect_line(res, x)
                out += ax.plot(x, y, color='black', lw=2, label="Mixed linear fit")
                out.append(ax.fill_between(x, lo, hi, color='grey', alpha=0.5, label="95% CI"))
            ax.set_title(f"{_group_label(g)}\n({d['Session'].nunique()} files, "
                         f"{d['Animal'].nunique()} animals)", fontsize=10, weight='bold')
            ax.set_xlabel("Speed bin center (cm/s)", fontsize=9)
            if i == 0:
                ax.set_ylabel(ylabel, fontsize=10)
            ax.grid(True, linestyle='--', alpha=0.4)
            ax.tick_params(labelsize=8)
            return out

        def info(c):
            lines = [f"Per panel: {col} ~ Speed + (1 | file), REML, mobile speed bins "
                     f"(≥ {MIN_SPEED_CMS:g} cm/s, {SPEED_BIN_WIDTH_CMS:g} cm/s bins, {BIN_AGG_METHOD}):"]
            for g in c.order:
                r = next(x for x in fit_rows if x['comparison_set'] == c.name and x['measure'] == col
                         and x['group'] == g)
                if 'slope' in r:
                    lines.append(f"  {_group_label(g)} (n = {r['n_bins']} bins, {r['n_files']} files, "
                                 f"{r['n_animals']} animals): β = {r['slope']:.4g} ± {r['slope_se']:.2g} "
                                 f"SE per cm/s, 95% CI [{r['ci_low']:.3g}, {r['ci_high']:.3g}], "
                                 f"p = {_fmt_p(r['p'])} {_stars(r['p'])}"
                                 + ('' if r['converged'] else ' (not converged)'))
                else:
                    lines.append(f"  {_group_label(g)}: not fitted ({r.get('error', '')})")
            lines.append(f"Slopes compared between {c.noun}:")
            lines += _test_lines(*tests[c.name])
            lines.append("Gray: immobility speed bins, shown but not fitted.")
            return lines

        for c in comps:
            print(f"  {c.name} {col}: " + _test_lines(*tests[c.name], pairwise=False)[0])
        _comparison_figure(comps, lambda c: c.order, draw, info, lambda c, g: 3.0,
                           Path(out_dir) / f"{stem}.png", f"{title} (mixed model)")
    for c in comps:
        tables[f'{c.name}_MM_Fits'] = pd.DataFrame([r for r in fit_rows if r['comparison_set'] == c.name])
        tables[f'{c.name}_MM_SlopeTest'] = pd.DataFrame(
            [r for r in test_rows if r['comparison_set'] == c.name])


# ---- 2. per-recording OLS slopes (Dunn Fig. 3) ----

def _cmp_recording_slopes(comps, slope_fits, units, out_dir, tables):
    """Fig3_file_slopes_<measure>.png (Fig3_recording_slopes_ with a recording
    unit): per group the slopes of the counted unit (REC_SIG_RULE; a file, or a
    recording with its channels averaged -- the comparisons' meta carries the unit
    in Recording) and their test against 0; across groups Kruskal-Wallis +
    Mann-Whitney U."""
    per_rec_all, desc_rows, test_rows = [], [], []
    for col, unit in units.items():
        fits = slope_fits[col][["Session", "beta1"]]
        per_rec, tests = {}, {}
        for c in comps:
            m = c.meta[["Session", "Recording", "Animal", "Group"]]
            f = fits.merge(m, on="Session", how="inner")
            pr = (f.groupby(["Group", "Animal", "Recording"], as_index=False)
                   .agg(beta1=("beta1", "mean"), n_channels=("beta1", "size")))
            per_rec[c.name] = pr
            per_rec_all.append(pr.assign(comparison_set=c.name, measure=col))
            for g in c.order:
                fg = f[f["Group"] == g]
                if fg.empty:
                    continue
                grp, _pr, _pa = summarise_slopes_across_recordings(
                    fg[["Session", "beta1"]], m[["Session", "Recording", "Animal"]])
                desc_rows.append({'comparison_set': c.name, 'measure': col, 'group': g,
                                  'n_files': len(fg), **grp,
                                  'beta1_median': float(np.median(pr.loc[pr["Group"] == g, "beta1"]))})
            tests[c.name] = kw_mwu_by_group({g: pr.loc[pr["Group"] == g, "beta1"] for g in c.order})
            test_rows += _test_rows(*tests[c.name], comparison_set=c.name, measure=col)

        def draw(ax, c, _key, _i):
            pr = per_rec[c.name]
            rng = np.random.default_rng(0)
            pos = {g: i for i, g in enumerate(c.order)}
            x = pr["Group"].map(pos).to_numpy(float) + rng.uniform(-0.12, 0.12, len(pr))
            out = _animal_scatter(ax, x, pr["beta1"], pr["Animal"], s=40, zorder=3)
            for g, i in pos.items():
                v = pr.loc[pr["Group"] == g, "beta1"]
                if len(v):
                    ax.hlines(v.mean(), i - 0.25, i + 0.25, color='black', lw=2, zorder=4)
            ax.axhline(0, color='grey', ls='--', lw=1)
            ax.set_xticks(range(len(c.order)))
            ax.set_xticklabels([f"{_group_label(g)}\n({int((pr['Group'] == g).sum())} {unit_abbr()})"
                                for g in c.order], fontsize=9)
            ax.set_xlim(-0.6, len(c.order) - 0.4)
            ax.set_ylabel(f"β₁ ({unit} per cm/s)", fontsize=10)
            ax.grid(True, axis='y', linestyle='--', alpha=0.4)
            if len(pr):
                lo, hi = pr["beta1"].min(), pr["beta1"].max()
                span = hi - lo if hi > lo else 1.0
                _fit_ylim(ax, lo - 0.05 * span, hi, _pairs_at(tests[c.name][1], pos))
            return out

        def info(c):
            lines = ["Per file: OLS of speed-bin medians (Dunn Fig. 3, top "
                     f"{100 - FIG3_SPEED_UPPER_PCTILE:g}% of mobile speeds dropped); "
                     + ("one dot per file (files treated as independent)." if unit_is_file()
                        else "channels averaged per recording.") + " Against 0, per group:"]
            for r in desc_rows:
                if r['comparison_set'] == c.name and r['measure'] == col:
                    lines.append(f"  {_group_label(r['group'])} (n = {r['n_recordings']} {unit_abbr()}, "
                                 f"{r['n_animals']} animals): mean β₁ = {r['beta1_mean']:.3g} ± "
                                 f"{r['beta1_sem']:.2g} SEM; t p = {_fmt_p(r['t_pvalue'])}, Wilcoxon "
                                 f"p = {_fmt_p(r['wilcoxon_pvalue'])}; {r['n_positive']}/"
                                 f"{r['n_recordings']} positive")
            lines.append(f"Between {c.noun} (one slope per {unit_name(False)}):")
            lines += _test_lines(*tests[c.name])
            lines.append("Black bars: group mean; brackets: Holm p < 0.05.")
            return lines

        _comparison_figure(comps, lambda c: ['slopes'], draw, info,
                           lambda c, k: 1.1 * len(c.order) + 1.8,
                           Path(out_dir) / f"{slopes_stem()}_{col}.png",
                           f"Theta {col} vs. speed slope (per {unit_name(False)})")
    per_rec_all = pd.concat(per_rec_all, ignore_index=True)
    for c in comps:
        tables[f'{c.name}_Slopes_PerRec'] = per_rec_all[per_rec_all["comparison_set"] == c.name]
        tables[f'{c.name}_Slopes_Desc'] = pd.DataFrame([r for r in desc_rows if r['comparison_set'] == c.name])
        tables[f'{c.name}_Slopes_Tests'] = pd.DataFrame(
            [r for r in test_rows if r['comparison_set'] == c.name])


# ---- 3. proportion of speed-modulated recordings ----

def _comp_recordings(c):
    """Recording -> group of Comparison `c` (its files' group; one per recording)."""
    return c.meta.drop_duplicates("Recording").set_index("Recording")["Group"]


def _cmp_modulation(comps, recs, out_dir, tables):
    """SpeedModulated_Proportion.png, IndividualCorrel_PercentPositive.png and
    IndividualCorrel_BothSignificant.png per group, with chi-square tests of the
    proportions. `recs`: both_significant_table rows (one per recording; one
    per file with REC_SIG_RULE = 'file', file_level_classes rows and the
    comparisons' meta with Recording = the file id)."""
    # yes/no per recording for every (measure, test)
    files = recs.set_index("Recording")
    flags = {}
    for col, _t, _y in INDIV_MEASURES:
        for key, _label, cats in MODULATION_TESTS:
            flags[col, key] = files[f"Category_{col}"].isin(cats)
    flags["Both", "both_significant"] = files["BothSignificant"].astype(bool)

    desc_rows, animal_rows, test_rows, tests = [], [], [], {}
    for c in comps:
        rec_grp = _comp_recordings(c)
        f = files.loc[files.index.intersection(rec_grp.index)].copy()
        f["Group"] = rec_grp
        for (col, key), flag in flags.items():
            yes = flag.reindex(f.index).fillna(False).astype(bool)
            counts = []
            for g in c.order:
                in_g = f["Group"] == g
                k, n = int((yes & in_g).sum()), int(in_g.sum())
                counts.append((g, k, n))
                desc_rows.append({'comparison_set': c.name, 'measure': col, 'test': key, 'group': g,
                                  'n_recordings': n, 'n_yes': k, 'pct': 100 * k / n if n else np.nan,
                                  'n_files': int(c.meta["Group"].eq(g).sum()),
                                  'n_animals': f.loc[in_g, "Animal"].nunique()})
                for a in ordered_animals(f.loc[in_g, "Animal"]):
                    m = in_g & (f["Animal"] == a)
                    animal_rows.append({'comparison_set': c.name, 'measure': col, 'test': key, 'group': g,
                                        'animal': a, 'n_recordings': int(m.sum()),
                                        'n_yes': int((yes & m).sum()),
                                        'pct': 100 * (yes & m).sum() / m.sum()})
            tests[c.name, col, key] = chi_square_by_group(counts)
            test_rows += _test_rows(*tests[c.name, col, key], comparison_set=c.name, measure=col,
                                    test_measure=key)
    desc = pd.DataFrame(desc_rows)
    animal = pd.DataFrame(animal_rows)

    def _d(c, col, key):
        return desc[(desc["comparison_set"] == c.name) & (desc["measure"] == col)
                    & (desc["test"] == key)].set_index("group").reindex(c.order)

    def _animal_markers(ax, c, col, key, x):
        """Per-animal % of a group as small markers right of the bar; returns their max."""
        a = animal[(animal["comparison_set"] == c.name) & (animal["measure"] == col) & (animal["test"] == key)]
        out, top = [], 0.0
        for j, an in enumerate(ordered_animals(a["animal"])):
            s = a[a["animal"] == an]
            xs = [x[g] + 0.36 + 0.07 * j for g in s["group"]]
            out.append(ax.scatter(xs, s["pct"], s=22, marker=animal_marker(an), color=animal_color(an),
                                  edgecolor='k', linewidth=0.5, zorder=4, label=f"{an} (% of its {unit_name()})"))
            top = max(top, s["pct"].max())
        return out, top

    titles = {col: t for col, t, _y in INDIV_MEASURES}
    sig_pos_c = dict(CORREL_CATEGORIES)["Positive, significant"]
    sig_neg_c = dict(CORREL_CATEGORIES)["Negative, significant"]

    # SpeedModulated_Proportion.png: significant + / - stacked, total = % modulated
    def draw_prop(ax, c, col, i):
        dp, dn = _d(c, col, "sig_positive"), _d(c, col, "sig_negative")
        dm = _d(c, col, "modulated")
        x = np.arange(len(c.order))
        pos = dict(zip(c.order, x))
        out = []
        b1 = ax.bar(x, dp["pct"].fillna(0), width=0.6, color=sig_pos_c, edgecolor='white',
                    label="Positive, significant")
        b2 = ax.bar(x, dn["pct"].fillna(0), bottom=dp["pct"].fillna(0), width=0.6, color=sig_neg_c,
                    edgecolor='white', label="Negative, significant")
        out += [b1, b2]
        for bars, d_ in ((b1, dp), (b2, dn)):     # no label in segments too thin for text
            v = d_["pct"].to_numpy(float)
            plu.label_bars(ax, bars, values=np.where(v >= 3, v, np.nan), inside=True, fontsize=7)
        a_out, a_top = _animal_markers(ax, c, col, "modulated", pos)
        out += a_out
        top = max(np.nanmax(dm["pct"].to_numpy(float)) if dm["pct"].notna().any() else 0, a_top, 1)
        _fit_ylim(ax, 0, top, _pairs_at(tests[c.name, col, "modulated"][1], pos))
        ax.set_xticks(x)
        ax.set_xticklabels([f"{_group_label(g)}\n{r.pct:.1f}%\n({r.n_yes}/{r.n_recordings} {unit_abbr()})"
                            for g, r in zip(c.order, dm.itertuples())], fontsize=8)
        ax.set_xlim(-0.6, len(c.order) - 0.1)
        ax.set_title(titles[col], fontsize=10, weight='bold')
        if i == 0:
            ax.set_ylabel(f"% of {unit_name()}", fontsize=10)
        return out

    def info_prop(c):
        lines = [f"Speed-modulated {unit_name(False)} = {sig_definition()}; either sign; denominator = "
                 f"every {unit_name(False)} of the group. Markers: % of each animal's {unit_name()} "
                 f"in that group."]
        for col in titles:
            lines.append(f"{titles[col]}, % modulated, between {c.noun}:")
            lines += ['  ' + l for l in _test_lines(*tests[c.name, col, "modulated"])]
            for key, label, _cats in MODULATION_TESTS[1:]:
                lines.append(f"  {label}: " + _test_lines(*tests[c.name, col, key], pairwise=False)[0])
        note = tests[c.name, next(iter(titles)), "modulated"][0].get('note', '')
        if note:
            lines.append(note + '.')
        return lines

    _comparison_figure(comps, lambda c: list(titles), draw_prop, info_prop,
                       lambda c, k: 1.0 * len(c.order) + 1.6,
                       Path(out_dir) / "SpeedModulated_Proportion.png",
                       f"Theta vs. running speed: proportion of speed-modulated {unit_name()}" + rec_sig_suffix())

    # IndividualCorrel_PercentPositive.png: the 5 slope classes per group
    def draw_classes(ax, c, col, i):
        rec_grp = _comp_recordings(c)
        f = files.loc[files.index.intersection(rec_grp.index)]
        grp = rec_grp.reindex(f.index)
        _stacked_percent_bars(ax, [(_group_label(g), f.loc[grp == g, f"Category_{col}"].value_counts())
                                   for g in c.order])
        ax.set_title(titles[col], fontsize=10, weight='bold')
        if i == 0:
            ax.set_ylabel(f"% of fitted {unit_name()}", fontsize=10)
        return [plt.Rectangle((0, 0), 1, 1, color=color, label=cat) for cat, color in FITTED_CATEGORIES]

    def info_classes(c):
        lines = []
        for col in titles:
            lines.append(f"{titles[col]}, % speed-modulated (significant, either sign) between {c.noun}: "
                         + _test_lines(*tests[c.name, col, "modulated"], pairwise=False)[0])
        lines.append(f"Significant {unit_name(False)} = {sig_definition()}. Pairwise tests: "
                     f"SpeedModulated_Proportion.png / workbook.")
        return lines

    _comparison_figure(comps, lambda c: list(titles), draw_classes, info_classes,
                       lambda c, k: 1.0 * len(c.order) + 1.4,
                       Path(out_dir) / "IndividualCorrel_PercentPositive.png",
                       f"Theta vs. running speed: individual-{unit_name(False)} correlations" + rec_sig_suffix())

    # IndividualCorrel_BothSignificant.png: % significant for both, by sign combination
    def draw_both(ax, c, _key, _i):
        rec_grp = _comp_recordings(c)
        f = files.loc[files.index.intersection(rec_grp.index)]
        grp = rec_grp.reindex(f.index)
        x = np.arange(len(c.order))
        pos = dict(zip(c.order, x))
        db = _d(c, "Both", "both_significant")
        bottom = np.zeros(len(c.order))
        out = []
        for cat, color in BOTH_SIG_CATEGORIES:
            pct = np.array([100 * ((grp == g) & (f["Combination"] == cat)).sum() / max((grp == g).sum(), 1)
                            for g in c.order])
            bars = ax.bar(x, pct, bottom=bottom, width=0.6, color=color, edgecolor='white', label=cat)
            plu.label_bars(ax, bars, values=np.where(pct >= 3, pct, np.nan), inside=True, fontsize=7)
            out.append(bars)
            bottom += pct
        a_out, a_top = _animal_markers(ax, c, "Both", "both_significant", pos)
        out += a_out
        _fit_ylim(ax, 0, max(bottom.max(), a_top, 1), _pairs_at(tests[c.name, "Both", "both_significant"][1], pos))
        ax.set_xticks(x)
        ax.set_xticklabels([f"{_group_label(g)}\n{r.pct:.1f}%\n({r.n_yes}/{r.n_recordings} {unit_abbr()})"
                            for g, r in zip(c.order, db.itertuples())], fontsize=8)
        ax.set_xlim(-0.6, len(c.order) - 0.1)
        ax.set_ylabel(f"% of {unit_name()}", fontsize=10)
        return out

    def info_both(c):
        lines = [f"{BOTH_TEST_LABEL}, per measure: significant {unit_name(False)} = {sig_definition()}.",
                 f"Split by the signs of the two slopes; markers: % of each animal's {unit_name()}. "
                 f"Between {c.noun}:"]
        lines += _test_lines(*tests[c.name, "Both", "both_significant"])
        return lines

    _comparison_figure(comps, lambda c: ['both'], draw_both, info_both,
                       lambda c, k: 1.1 * len(c.order) + 1.8,
                       Path(out_dir) / "IndividualCorrel_BothSignificant.png",
                       "Theta frequency and power both modulated by speed" + rec_sig_suffix())

    for c in comps:
        print(f"  {c.name} speed-modulated: " + "; ".join(
            f"{col} " + ", ".join(f"{_group_label(r.Index)} {r.pct:.1f}%" for r in _d(c, col, 'modulated').itertuples())
            + f" (χ² p = {_fmt_p(tests[c.name, col, 'modulated'][0]['p_raw'])})" for col in titles))
        tables[f'{c.name}_Prop_Desc'] = desc[desc["comparison_set"] == c.name]
        tables[f'{c.name}_Prop_Animal'] = animal[animal["comparison_set"] == c.name]
        tables[f'{c.name}_Prop_Tests'] = pd.DataFrame([r for r in test_rows if r['comparison_set'] == c.name])
        rec_grp = _comp_recordings(c)
        tables[f'{c.name}_Recs'] = (files.loc[files.index.intersection(rec_grp.index)]
                                    .assign(Group=rec_grp).reset_index())


def run_arena_session_comparisons(df, out_dir=None):
    """Every figure of the pooled analysis split by session type (per arena), arena
    type and animal-controlled arena type, with the group tests (see the section
    header). `df`: the per-time-bin rows (OUTPUT_PARQUET). Fits that do not depend on
    the grouping (per-file OLS, Bonferroni recording classes, speed binning) are
    computed once over all files, exactly as in the pooled analysis."""
    out_dir = Path(out_dir) if out_dir is not None else COMPARISON_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    meta = session_table(df)
    print('\nFiles by arena and session type:')
    print(pd.crosstab(meta["ArenaType"].fillna('?'), meta["SessionType"].fillna('?'), margins=True))

    df_all = mixed_model_speed_bins(df)
    df_stats, df_excl = df_all[df_all["InAnalysis"]], df_all[~df_all["InAnalysis"]]
    units = {"Frequency": "Hz", **{m[0]: m[4] for m in POWER_MEASURES}}
    _clean, fig3_binned = fig3_trim_and_bin(df)
    slope_fits = {col: fit_per_session_ols(fig3_binned, col) for col in units}
    cls_long = individual_fit_classes(df)[0]
    # the counted unit: with REC_SIG_RULE = 'file' every file is its own unit, so
    # the slope and proportion comparisons see Recording = the file id
    unit_meta = meta.assign(Recording=meta["Session"]) if unit_is_file() else meta
    recs = both_significant_table(cls_long).merge(
        unit_meta[["Recording", "ArenaType", "SessionType"]].drop_duplicates("Recording"),
        on="Recording", how="left")

    tables = {'Files_ArenaSession': meta}
    for level, level_dir, comps in build_comparison_levels(meta, out_dir):
        print(f'\n{"=" * 70}\n{level}: ' + ' | '.join(
            f'{c.title}: ' + ', '.join(f'{_group_label(g)} ({len(c.sessions(g))} files)' for g in c.order)
            for c in comps) + f'\n{"=" * 70}')
        unit_comps = ([replace(c, meta=c.meta.assign(Recording=c.meta["Session"])) for c in comps]
                      if unit_is_file() else comps)
        _cmp_mixed_models(comps, df_stats, df_excl, level_dir, tables)
        _cmp_recording_slopes(unit_comps, slope_fits, units, level_dir, tables)
        _cmp_modulation(unit_comps, recs, level_dir, tables)

    xlsx = out_dir / 'ThetaVsSpeed_Comparison_Stats.xlsx'
    with pd.ExcelWriter(xlsx) as xw:
        for sheet, t in tables.items():
            t.to_excel(xw, sheet_name=sheet[:31], index=False)
    long = pd.concat([t.assign(table=s) for s, t in tables.items() if len(t) and s != 'Files_ArenaSession'],
                     ignore_index=True)
    long.insert(0, 'table', long.pop('table'))
    long.to_csv(out_dir / 'ThetaVsSpeed_Comparison_AllStats.csv', index=False, encoding='utf-8-sig')
    print(f'\nComparison statistics -> {xlsx}')
    return tables


# %% ==================== Run metadata ===============================================

def _script_path():
    """Absolute path of this script (falls back to the working directory when
    run cell-by-cell/interactively, where __file__ isn't defined)."""
    try:
        return Path(__file__).resolve()
    except NameError:
        return Path(NCS_REPAIR_DIR) / 'ThetaVsSpeed_v11_Ferret_Mobility.py'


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
        'MIN_SPEED_CMS':            f'{MIN_SPEED_CMS} (time bins below are excluded from all fits, '
                                    'drawn gray on the mixed-model figures)',
        'DROP_DUPLICATE_LFP':       DROP_DUPLICATE_LFP,
        'NCS_FILE_LIST_CSV':        NCS_FILE_LIST_CSV,
        'duplicate_signature':      'SHA-1 of ADBitVolts + record timestamp/n_valid/samples, '
                                    'per recording folder; first in natural name order kept',
        'fig3_order':               'drop < MIN_SPEED_CMS, then per-session 90th percentile of '
                                    'mobile speeds; bins anchored at 0',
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
        # ---- statistics ----
        'mixed_model':              'response ~ Speed + (1 | Session), REML; Speed = speed-bin center',
        'FIG3_SPEED_BIN_WIDTH_CMS': FIG3_SPEED_BIN_WIDTH_CMS,
        'FIG3_SPEED_UPPER_PCTILE':  FIG3_SPEED_UPPER_PCTILE,
        'n_channels_for_bonferroni': 1,
        'ols_min_speed_bins':       3,
        'INDIV_ALPHA':              INDIV_ALPHA,
        'individual_correl':        f'per-file OLS of {[m[0] for m in INDIV_MEASURES]} = the Fig. 3 fits '
                                    '(90th-percentile cut); file significant if slope p < INDIV_ALPHA / k '
                                    '(k = fitted files of its recording, Bonferroni as Dunn et al.); '
                                    + ('unit = file (REC_SIG_RULE = \'file\'): its own slope sign and test; '
                                       '% denominator = all analysed files' if unit_is_file() else
                                       f'unit = recording: significant if {rec_sig_text()} are '
                                       f'(REC_SIG_RULE = {REC_SIG_RULE!r}), sign of the mean '
                                       'slope of its files; % denominator = all analysed recordings'),
        'fig3_slope_plot':          'one dot per file; t + Wilcoxon on files, LMM beta1 ~ 1 + (1 | Recording)'
                                    if unit_is_file() else 'one dot per recording (files averaged)',
        'all_files_significant':    'sessions (recording folders) whose fitted files all have p < INDIV_ALPHA / k, '
                                    'per INDIV_MEASURES measure, split all + / all - / mixed; denominator = '
                                    'all analysed sessions, 1-fitted-file sessions included',
        # ---- arena / session-type comparisons ----
        'COMPARISON_DIR':           COMPARISON_DIR,
        'CMP_ARENA_SESSION_TYPES':  CMP_ARENA_SESSION_TYPES,
        'CMP_ANIMAL_CONTROLLED':    CMP_ANIMAL_CONTROLLED,
        'CMP_ALPHA':                CMP_ALPHA,
        'cmp_mixed_model':          'per group: response ~ Speed + (1 | file), REML; slopes compared: '
                                    'response ~ Speed * group + (1 | file) vs common slope, ML LRT, '
                                    'pairwise Wald contrasts (Holm)',
        'cmp_recording_slopes':     f'Fig. 3 OLS slopes, one per {unit_name(False)}'
                                    + ('' if unit_is_file() else ' (averaged per recording)')
                                    + '; vs 0: t / Wilcoxon; between groups: Kruskal-Wallis + '
                                    'Mann-Whitney U (Holm)',
        'cmp_proportions':          f'{[k for k, _l, _c in MODULATION_TESTS] + ["both_significant"]}; '
                                    f'unit = {unit_name(False)}, denominator = all {unit_name()} of the group, '
                                    f'classes from the per-{unit_name(False)} test (p < INDIV_ALPHA / k); '
                                    'chi-square + pairwise Yates (Holm)',
        # ---- plots ----
        'ANIMAL_COLORS':            ANIMAL_COLORS,
        'ANIMAL_MARKERS':           ANIMAL_MARKERS,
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

    df = process_root_directory(ROOT_DIR)
    df["Mobile"] = df["Speed"] >= MIN_SPEED_CMS
    df = add_normalized_power(df)
    df.to_parquet(OUTPUT_PARQUET, index=False)
    print(f'Saved {len(df)} rows -> {OUTPUT_PARQUET}')
    print(f'  {(~df["Mobile"]).mean():.1%} of time bins are < {MIN_SPEED_CMS:g} cm/s '
          f'(excluded from the fits)')
    save_baseline_coverage(df)

    if df["Session"].nunique() > 0:
        run_speed_vs_theta_stats(df)                    # mixed model (session as random intercept)
        run_speed_vs_theta_persession_stats(df)          # Dunn et al. Fig. 3's per-session OLS
        run_individual_correlations(df)                  # one OLS plot per file + % positive
        run_arena_session_comparisons(df)                # all of the above per session / arena type
    else:
        print('No sessions processed successfully -- skipping speed vs. theta statistics.')
