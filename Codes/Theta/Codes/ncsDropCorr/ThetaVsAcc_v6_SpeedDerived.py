"""
Theta frequency/power vs. running ACCELERATION -- v5: Dunn et al. 2022 Fig. 3 method.

v5 (13 Dec 2026) = ThetaVsAcc_v4.py with its statistics replaced by the
per-file analysis and figures of ThetaVsSpeed_v12_Ferret_Mobility.py, with
acceleration as the predictor. The pipeline (LFP repair/cleaning, theta
peak-trough frequency/power, ACG theta-epoch selection, saturation rejection,
speed and acceleration, the parquet) is v4's, unchanged. Choices (13 Dec 2026):
  * per .ncs file, ordinary least squares of the median theta frequency /
    power of each ACC_BIN_WIDTH (4 cm/s^2) acceleration bin, bins centred on 0,
    on the bin's median acceleration; >= 3 bins to fit;
  * epochs in the fit: speed >= MIN_SPEED_CMS (4 cm/s) and signed acceleration
    within the file's 5th-95th percentile of its moving epochs' acceleration
    (DUNN_ACC_PCTILES; the two-sided version of Dunn's 90th-percentile speed cut);
  * power in dB re 1 uV^2 (PowerAbsdB = 10*log10(Power));
  * significant: p < 0.05 / k, k = fitted files of the file's recording;
  * group summary: beta1 mean +/- SD (Dunn) and, in FileSlopes_<measure>.png,
    one-sample t, Wilcoxon and LMM beta1 ~ 1 + (1 | Recording) on file slopes;
  * Acc / Decel split kept: the percentile cut is taken on the signed
    acceleration first, then the kept epochs are split (a >= 2 -> Acc,
    a < -2 cm/s^2 -> Decel, predictor |a|) and analysed separately;
  * NOT run any more: the pooled mixed model, the speed-controlled model, the
    BH-FDR individual-file fits and the PowerRel / PowerdB % figures (results
    of v4 stay in Results/ThetaVsAcc_ACGTheta_v2).
Figures (as ThetaVsSpeed v12), in OUTPUT_DIR and in OUTPUT_DIR/Acc, /Decel:
DunnFig3_AllFiles(.png, _ByAnimal), FileSlopes_<measure>,
IndividualCorrel_PercentPositive / _BothSignificant / _AllFilesSignificant,
DunnFig3/PerFile/<file>.png; tables in DunnFig3/ and next to the figures.
Re-run the analysis alone from v4's parquet with StndAln_ThetaVsAcc_DunnFig3.py.

v4 description follows (pipeline unchanged; the statistics it lists are not run in v5).


ACCELERATION VARIANT of ThetaVsSpeed_v8_Ferret_Mobility.py (Mobility_v3). The
LFP pipeline, theta frequency/power estimate, speed calculation, saturation
rejection, duplicate-file handling and power normalizations are unchanged; the
predictor of every fit is acceleration instead of speed:

  * Acceleration (cm/s^2) is derived from the speed values the speed script
    already computes: the BIN_AGG_METHOD running speed of each BINSIZE
    (0.25 s) time bin, differentiated with a central difference,
    a[i] = (v[i+1] - v[i-1]) / (2 * BINSIZE)   (np.gradient; one-sided at the
    first/last bin). It is taken on the full, gap-free time-bin grid -- before
    any bin is dropped -- so the two neighbours are always the true adjacent
    0.25 s bins; a bin whose neighbour has no speed gets NaN and is dropped.
    Acceleration is SIGNED: speeding up > 0, slowing down < 0.
  * Immobility exclusion unchanged: time bins with speed < MIN_SPEED_CMS
    (4 cm/s) are kept in the parquet (Mobile = False) but left out of every
    fit; on the mixed-model figures their acceleration bins are drawn in gray.
  * Acceleration bins are ACC_BIN_WIDTH (4 cm/s^2) wide in every analysis,
    centred on 0: [-2, 2) is the 0 cm/s^2 bin, then [2, 6) -> 4, [-6, -2) -> -4 ...
  * Mixed model: response ~ Acceleration + (1 | Session), Acceleration = the
    acceleration-bin centre (one value per acceleration bin visited per session).
  * Speed-controlled mixed model (run_speed_controlled_model): response ~
    Acceleration + Speed + (1 | Session), fit on 2-D (speed bin x acceleration
    bin) medians per session -- 4 cm/s speed bins anchored at 0, ACC_BIN_WIDTH
    acceleration bins centred on 0 -- with the bin centres as predictors.
  * Dunn Fig. 3 per-session OLS: NO percentile cut (the speed script dropped
    each session's speeds above the 90th percentile); every mobile acceleration
    bin is used.
  * Individual-file fits: unchanged rule -- no percentile cut, an acceleration
    bin is kept only with >= INDIV_MIN_TIME_PER_BIN_S (5 s) of data.
  * PowerdB baseline unchanged (4-7 cm/s running SPEED), so Power/PowerdB/
    PowerRel values per time bin are the same as in the speed script
    (ThetaVsSpeed_v11_Ferret_Mobility.py, same ACG theta epochs and time bins).
  * Results are written to Results/ThetaVsAcc_ACGTheta (Results/ThetaVsAcc
    = no theta filter, bins anchored at the rounded first LFP second; that
    version is OldVers/ThetaVsAcc_v2_NoThetaFilt.py; Results/ThetaVsAcc_ACGThetaFilt
    = the earlier v3 filter, which removed only bins in ACG non-theta epochs).
  * ACG theta epochs only -- the same selection as ThetaVsSpeed_v11_Ferret_Mobility.py
    (12 Dec 2026). The ACG script (ACG_MODULE_NAME,
    Figc_ACG_ScalingCorrected_v12_SaturationReject.py) is imported and its
    process_ncs_for_acg is run on every .ncs file, with its own loading,
    cleaning and epoch rejection. It is used ONLY to find which 1 s epochs are
    theta: an epoch is kept if the ACG tested it and its ED_min reference
    frequency lies in 3-7 Hz (`skipped` False). Every other epoch is dropped:
    non-theta epochs, and epochs the ACG rejected before its test (short
    records, clipping, MAD artifacts, no speed).
    Frequency, power and speed come from this script's own pipeline as before.
    ACG epoch k covers [trace start + k s, trace start + (k+1) s) of the
    1 kHz trace (both scripts load the same repaired trace, same start time,
    same resampling). The 0.25 s time bins are laid on that grid -- bin b =
    [trace start + b * 0.25 s, + 0.25 s], epoch b // 4 -- so each theta epoch
    gives 4 bins, and only the bins of theta epochs are kept. Acceleration is
    taken on the full time-bin grid BEFORE the bins are selected, so a theta
    bin next to a non-theta bin keeps its true central difference. PowerRel's
    denominator (TotalPower) is the 1-100 Hz power of the theta epochs only;
    PowerdB's baseline comes from the kept (theta) bins.
    Per-file epoch/bin counts -> ACG_ThetaEpochs_summary.xlsx; every ACG epoch
    row (start time, freq_est, theta or not) -> ACG_epochs.parquet.
  * Fig. 3 slope plots with the FILE as the unit: Fig3_file_slopes_<measure>.png,
    one dot per .ncs file (before: Fig3_recording_slopes_, files averaged per
    session), files with BH-FDR q < INDIV_FDR_Q outlined; one-sample t +
    Wilcoxon on the files and LMM beta1 ~ 1 + (1 | Recording). The % summary
    and the both-significant figure already counted files.
  * New: IndividualCorrel_AllFilesSignificant.png + table -- number of sessions
    (recording folders) whose fitted files are ALL significant (individual-file
    BH-FDR rule), one bar for Frequency and one for PowerdB, split into all
    positive / all negative / mixed signs; denominator = every analysed
    session. Also in Acc/ and Decel/.
  * Acceleration and deceleration analysed separately (run_acc_decel_split):
    every analysis above is repeated on the time bins with a >= 2 cm/s^2
    (-> Results/ThetaVsAcc/Acc) and with a < -2 cm/s^2 (-> .../Decel), the
    near-zero bin [-2, 2) in neither; predictor = |a| in both, so a positive
    Decel slope means theta rises with harder braking. Tables there are .csv.
  * Individual-file % summary with dB power (run_percent_positive_dB): the
    IndividualCorrel_PercentPositive figure (Frequency + PowerRel) is also
    drawn with PowerdB in place of PowerRel -> IndividualCorrel_PercentPositive_dB.png
    + IndividualCorrel_per_file_dB.xlsx, in ThetaVsAcc, Acc and Decel. Same
    fits and BH-FDR rule. Re-plot alone from the parquet with
    StndAln_ThetaVsAcc_PercentPositive_dB.py.

Speed-script description (pipeline unchanged):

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
  * Relative power denominator unchanged: whole-session 1-100 Hz power
    (ThetaVsAcc_v3: ACG theta epochs only, see above).
  * Copied .ncs files dropped (DROP_DUPLICATE_LFP): within a recording folder,
    files with identical record timestamps / valid-sample counts / samples are
    copies of one signal; only the first in natural name order is analysed.
    The files are read from the list made once by Make_NcsFileList.py
    (NCS_FILE_LIST_CSV) -- no directory walk or file comparison per run.
  * Results are written to Results/ThetaVsSpeed/Mobility_v3 (v2 = 2 / 5 cm/s
    speed bins, PowerdB in the individual-file plots).
  * Individual-file correlations (run_individual_correlations): the Dunn
    Fig. 3 per-session OLS is drawn for every analysed .ncs file on its own
    (Frequency and PowerRel -- relative power -- vs speed)
    -> IndivdualCorrel/<session>.png. Each
    file's slope is classed as significantly positive / n.s. positive / n.s.
    negative / significantly negative (Benjamini-Hochberg FDR across files,
    per measure) or not fitted, and the % of all files in each class is
    plotted overall and per animal (IndividualCorrel_PercentPositive.png).
    The individual fits drop no upper tail of speeds (the group per-session
    OLS keeps the 90th-percentile cut); instead a speed bin is kept only with
    >= INDIV_MIN_TIME_PER_BIN_S (5 s) of data.
    Files significant for BOTH Frequency and PowerRel are counted by the
    signs of their two slopes (both positive = red, both negative = blue,
    opposite = violet, the RGB mix of the two), overall and per animal
    -> IndividualCorrel_BothSignificant.png/.xlsx. Re-plot this figure alone
    from the saved per-file workbook with IndividualCorrel_BothSignificant.py.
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
from scipy.stats import norm, linregress, ttest_1samp, wilcoxon
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
import matplotlib.patheffects as path_effects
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
import importlib


# %% ==================== Configuration ===========================================

# Root directory to search recursively for .ncs files. Every .ncs found
# anywhere under this tree (in any subfolder) is processed, paired with the
# single tracking .csv that lives in the same folder.
ROOT_DIR = r'X:\NMR_group_data\Runita\Analysis\Thesis\Corr_Data_SpkQltyFilt\SpikeQualityFilt\SpikeQualityFilt_v1_PlaceCellData\PC_True_SiSkaggsAdptBin_Final'

# Acceleration vs. theta results (Dunn et al. Fig. 3 method) are written here.
# Results/ThetaVsAcc_ACGTheta_v2 holds v4's results (mixed models, BH-FDR
# individual fits) on the same pipeline; Results/ThetaVsAcc the unfiltered ones.
OUTPUT_DIR = Path(ROOT_DIR) / 'Results' / 'ThetaVsAcc_ACGTheta_v3_DunnFig3'

# Per-time-bin rows of every analysed file, ACG theta epochs only (all speeds;
# Mobile flags the rows used in the fits).
OUTPUT_PARQUET = str(OUTPUT_DIR / 'ThetaVsAcc_out.parquet')

# ---- ACG theta epochs (see module header; same as ThetaVsSpeed_v11) ----
# The ACG script whose process_ncs_for_acg labels each 1 s epoch theta or not
# (module in NCS_REPAIR_DIR, imported, not copied: its own settings apply --
# ACG_FREQ_RANGE 3-7 Hz, EPOCH_SEC, FS_ACG, rejection switches).
ACG_MODULE_NAME = 'Figc_ACG_ScalingCorrected_v12_SaturationReject'
acg = importlib.import_module(ACG_MODULE_NAME)
# Every ACG epoch row of every file (start time, freq_est, theta or not)
ACG_EPOCHS_PARQUET = str(OUTPUT_DIR / 'ACG_epochs.parquet')

# ---- Acceleration ----
# Acceleration (cm/s^2) = central difference of the per-time-bin (BINSIZE)
# speed, see process_ncs_session. Signed: speeding up > 0, slowing down < 0.
ACC_UNIT = 'cm/s²'
# Acceleration-bin width (cm/s^2) for every analysis (mixed model, per-session
# OLS, individual-file fits, speed-controlled model). Bins are centred on 0:
# bin k = floor(a / w + 0.5) covers [(k - 0.5) w, (k + 0.5) w), centre k * w.
ACC_BIN_WIDTH = 4.0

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
# aggregate_by_acc_bin (the values the mixed model is fit on). 'median' or
# 'mean'.
BIN_AGG_METHOD = 'median'

# Acceleration-binning applied before the mixed model (see aggregate_by_acc_bin):
# with BINSIZE=0.25 s time bins, a session contributes thousands of
# Frequency/Power/Acceleration points, which are not independent samples of
# the relationship and inflate the mixed model's apparent significance.
# Grouping by ACC_BIN_WIDTH-wide acceleration bins and taking the median
# Frequency/Power within each (session, bin) group gives one value per
# acceleration bin visited per session; the mixed model's predictor is the
# bin center (..., -4, 0, 4, ... cm/s^2).
# Speed bins (cm/s, anchored at 0: [0,4), [4,8), ...) are used only for the
# speed axis of the speed-controlled model (run_speed_controlled_model).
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
     "Theta Power vs. Acceleration (no normalization)", "µV²"),
    ("PowerdB", "_dB",
     f"Theta Power [dB re {DB_BASELINE_SPEED_CMS[0]:g}–{DB_BASELINE_SPEED_CMS[1]:g} cm/s]",
     "Theta Power vs. Acceleration (dB baseline)", "dB"),
    ("PowerRel", "_Relative",
     f"Relative Theta Power [% of {REL_POWER_BAND[0]:g}–{REL_POWER_BAND[1]:g} Hz power]",
     "Theta Power vs. Acceleration (relative power)", "%"),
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
    start in both scripts); a file where it does not raises ValueError.
    (Same function as in ThetaVsSpeed_v11_Ferret_Mobility.py.)"""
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
    running speed and acceleration for that session, ACG theta epochs only
    (the selection of ThetaVsSpeed_v11_Ferret_Mobility.py).

    The ACG script labels the file's 1 s epochs (acg_theta_epochs). The
    BINSIZE time bins are laid on the ACG epoch grid (bin b starts at trace
    start + b * BINSIZE and lies in epoch b // (EPOCH_SEC / BINSIZE)).
    Acceleration is computed on this full grid, then only the bins of theta
    epochs are kept. TotalPower (PowerRel's denominator) is the REL_POWER_BAND
    power of the theta epochs only.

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
    inst_speed_binned = np.asarray(inst_speed_binned, dtype=np.float64)
    bin_sat = bin_any(near_clip, lfp_ts, bins)

    # acceleration (cm/s^2) of each time bin: central difference of the binned
    # speed, (v[i+1] - v[i-1]) / (2 * BINSIZE), one-sided at the two ends. Taken
    # here, on the full gap-free time-bin grid BEFORE the theta bins are
    # selected, so neighbours are the true adjacent bins; a NaN neighbour (no
    # tracking samples) gives NaN.
    inst_acc_binned = (np.gradient(inst_speed_binned, BINSIZE)
                       if len(inst_speed_binned) >= 2 else np.full(len(inst_speed_binned), np.nan))

    # keep the bins of ACG theta epochs only
    inst_freq_binned = np.asarray(inst_freq_binned)[is_theta_bin]
    inst_power_binned = np.asarray(inst_power_binned)[is_theta_bin]
    inst_speed_binned = inst_speed_binned[is_theta_bin]
    inst_acc_binned = inst_acc_binned[is_theta_bin]
    bin_centers = np.asarray(bin_centers)[is_theta_bin]
    bin_sat = bin_sat[is_theta_bin]

    # remove time bins within SATURATION_MARGIN_S of clipping: NaN here, then
    # dropped by drop_nan with the other NaN bins
    n_valid_before = int((np.isfinite(inst_power_binned) & np.isfinite(inst_speed_binned)).sum())
    inst_freq_binned[bin_sat] = np.nan
    inst_power_binned[bin_sat] = np.nan

    # drop_nan (shared with the speed script) only knows freq/power/speed; the
    # acceleration is carried through by dropping the same bins (by bin centre)
    acc_by_center = pd.Series(inst_acc_binned, index=bin_centers)
    inst_freq_binned, inst_power_binned, inst_speed_binned, bin_centers = drop_nan(
        inst_freq_binned, inst_power_binned, inst_speed_binned, bin_centers)
    inst_acc_binned = acc_by_center.loc[bin_centers].to_numpy()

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

    out = pd.DataFrame({
        "Power": inst_power_binned,
        "Frequency": inst_freq_binned,
        "Speed": inst_speed_binned,
        "Acceleration": inst_acc_binned,
        "Time": bin_centers,
        "TotalPower": total_power,
        "ACGEpoch": bin_epoch,
        "ACGFreq": epoch_freq.reindex(bin_epoch).to_numpy(),
    })
    # bins whose acceleration is undefined (a neighbouring bin has no speed)
    n_acc_nan = int(out["Acceleration"].isna().sum())
    sat_info["n_bins_dropped_no_acceleration"] = n_acc_nan
    out = out[out["Acceleration"].notna()].reset_index(drop=True)
    sat_info["n_bins_kept"] = len(out)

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
        "n_bins_dropped_no_acceleration": n_acc_nan,
        "n_bins_kept": len(out),
        "TotalPower_theta_uV2": total_power,
    }
    return out, sat_info, acg_info, acg_rows


def process_root_directory(root_dir):
    """Run process_ncs_session on every .ncs file to analyse under `root_dir`,
    and concatenate the per-bin results, tagging each row with a
    session id derived from the file's path (relative to `root_dir`), plus the
    recording folder it came from (channels in the same folder were recorded
    simultaneously) and the animal (first path component).

    With DROP_DUPLICATE_LFP, the files come from NCS_FILE_LIST_CSV (copies
    left out, see Make_NcsFileList.py); the left-out copies are written to
    OUTPUT_DIR. Without it, every .ncs under `root_dir` is used.

    Returns the per-time-bin DataFrame of every file (ACG theta epochs only).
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


# %% ==================== Analysis labels / table output ===========================
#
# The Dunn analysis below runs on every mobile epoch (LAB_ALL, written to
# OUTPUT_DIR as .xlsx) and again on the acceleration-only and the
# deceleration-only epochs (SPLIT_LABELS, see run_acc_decel_split; written to
# OUTPUT_DIR/Acc and OUTPUT_DIR/Decel as .csv). A label dict carries the text
# that differs:
#   key   : 'All' / 'Acc' / 'Decel'
#   name  : quantity in titles ('Acceleration' / 'Deceleration')
#   xname : x-axis quantity ('Acceleration' / '|Deceleration|')
#   note  : extra line under the figures describing the subset ('' = none)
#   fmt   : 'xlsx' (one workbook, a sheet per table) or 'csv' (one file per table)
LAB_ALL = dict(key='All', name='Acceleration', xname='Acceleration', note='', fmt='xlsx')


def save_tables(out_dir, stem, sheets, fmt='xlsx'):
    """Write `sheets` ({sheet name: DataFrame}) as <stem>.xlsx (one sheet each;
    a single table goes to the default sheet) or, with fmt='csv', as
    <stem>.csv (single table) / <stem>_<sheet>.csv (several)."""
    out_dir = Path(out_dir)
    if fmt == 'csv':
        for name, t in sheets.items():
            fname = f'{stem}.csv' if len(sheets) == 1 else f'{stem}_{name}.csv'
            t.to_csv(out_dir / fname, index=False, encoding='utf-8-sig')
    elif len(sheets) == 1:
        next(iter(sheets.values())).to_excel(out_dir / f'{stem}.xlsx', index=False)
    else:
        with pd.ExcelWriter(out_dir / f'{stem}.xlsx') as xw:
            for name, t in sheets.items():
                t.to_excel(xw, sheet_name=name, index=False)


def acc_bin_index(acc, width=ACC_BIN_WIDTH):
    """Acceleration-bin index, bins centred on 0: k = floor(a / w + 0.5), i.e.
    bin k covers [(k - 0.5) w, (k + 0.5) w) and has centre k * w."""
    return np.floor(np.asarray(acc, dtype=np.float64) / width + 0.5)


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


# %% ==================== Acceleration vs. theta: Dunn et al. 2022 Fig. 3 method (per-file OLS) ====
#
# v5 (13 Dec 2026): the analysis of ThetaVsSpeed_v12_Ferret_Mobility.py (Dunn et
# al. 2022, Nat Commun 13:5905, Fig. 3c,d,i,j; code:
# https://github.com/slsdunn/theta-paper-code) with ACCELERATION as the
# predictor. It is the only analysis of this script; everything above (LFP
# repair/cleaning, theta band-pass, peak-trough frequency/power, ACG theta-epoch
# selection, saturation rejection, speed and acceleration) is v4's, unchanged.
# Per .ncs file (user's choices, 13 Dec 2026):
#   * points: the 0.25 s time bins (epochs) of ACG theta epochs;
#   * in the fit: moving epochs (speed >= MIN_SPEED_CMS) whose signed
#     acceleration lies within the file's DUNN_ACC_PCTILES (5th-95th) percentiles
#     of its moving epochs' acceleration -- the two-sided version of Dunn's cut
#     of speeds above the 90th percentile. Immobile epochs (speed <
#     MIN_SPEED_CMS) are drawn gray and not fitted; moving epochs outside the
#     cut are neither fitted nor shown;
#   * the epochs are grouped in ACC_BIN_WIDTH (4 cm/s^2) acceleration bins
#     centred on 0 (v4's bins), drawn as box plots: median, interquartile range,
#     whiskers 9th-91st percentile;
#   * an ordinary least-squares line is fitted to the bin medians (median
#     frequency or power against the median acceleration of each bin, >=
#     DUNN_MIN_FIT_BINS bins); beta1, R^2 and p are printed as on the paper's
#     panels;
#   * power in dB re 1 uV^2, 10*log10(Power) (PowerAbsdB, as ThetaVsSpeed v12);
#     its per-file slope and p equal those of PowerdB (dB re the file's
#     baseline), which differs only by a constant per file;
#   * a file is significant if p < DUNN_ALPHA / k, k = the files of its
#     recording folder fitted for that measure (Dunn's 0.05 / number of
#     channels; v4 used BH-FDR across files).
# Acc / Decel split (run_acc_decel_split): the percentile cut is taken first, on
# the signed acceleration, then the kept epochs are split into a >=
# ACC_BIN_WIDTH / 2 (Acc) and a < -ACC_BIN_WIDTH / 2 (Decel), with the
# magnitude |a| as the predictor in both; the 0 bin is in neither. So the Acc +
# Decel epochs are those of the combined analysis minus its 0 bin.
# v4's pooled mixed model, speed-controlled model and BH-FDR individual-file
# analyses are not run here; their results stay in v4's folder
# (Results/ThetaVsAcc_ACGTheta_v2).
# Output per analysis folder (OUTPUT_DIR, OUTPUT_DIR/Acc, OUTPUT_DIR/Decel):
#   DunnFig3/DunnFig3_fits        per-file beta1, R^2, p, significance (a sheet /
#                                 file per measure) + summary (mean +/- SD, classes)
#   DunnFig3/DunnFig3_acc_bins    every file's acceleration bins (median, IQR, whiskers)
#   DunnFig3/DunnFig3_summary.txt
#   DunnFig3/PerFile/<file>.png   one Fig. 3c,d-style figure per file
#   + the summary figures over all files (next section) in the folder itself.

DUNN_SUBDIR = 'DunnFig3'
DUNN_ACC_PCTILES = (5.0, 95.0)         # per file, of its moving epochs' signed acceleration
DUNN_MIN_FIT_BINS = 3                  # fewer acceleration bins: file not fitted
DUNN_ALPHA = 0.05                      # Bonferroni-split over the k fitted files of a recording
DUNN_WHISKER_PCTILES = (9.0, 91.0)     # box-plot whiskers, as in the paper
# (column, panel title, y-axis label, slope unit)
DUNN_MEASURES = [
    ("Frequency", "Theta frequency", "Frequency (Hz)", "Hz"),
    ("PowerAbsdB", "Theta power (dB)", "Power (dB re 1 µV²)", "dB"),
]
DUNN_IMMOBILE_COLOR = '#BDBDBD'        # epochs with speed < MIN_SPEED_CMS (not in the fit)
DUNN_BOX_COLOR = '#E69F00'             # the paper's ferret orange
DUNN_FIT_COLOR = '#E6195A'             # the paper's pink regression line
DUNN_EPOCH_SIZE = 6                    # marker area (pt^2) of one 0.25 s epoch
DUNN_EPOCH_ALPHA = 0.5
# y-axis of the per-file panels: this percentile range of the epochs (plus every
# box and the fit line); the number of epochs outside the axis is in the note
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


def add_absolute_power_db(df):
    """Add PowerAbsdB = 10*log10(Power), Power in uV^2 (dB re 1 uV^2), the
    paper's power scale; non-positive Power gives NaN."""
    d = df.copy()
    with np.errstate(divide='ignore', invalid='ignore'):
        d["PowerAbsdB"] = 10 * np.log10(d["Power"].where(d["Power"] > 0))
    return d


def dunn_mark_epochs(df):
    """Per file: AccCutLo / AccCutHi = the DUNN_ACC_PCTILES percentiles of its
    moving epochs' signed acceleration, InFit = moving epoch (Mobile) with
    acceleration inside [AccCutLo, AccCutHi]. Rows without acceleration dropped."""
    d = df.dropna(subset=["Acceleration"]).copy()
    mob = d["Mobile"].astype(bool)
    q = (d[mob].groupby("Session")["Acceleration"]
               .quantile([p / 100 for p in DUNN_ACC_PCTILES]).unstack())
    d["AccCutLo"] = d["Session"].map(q.iloc[:, 0])
    d["AccCutHi"] = d["Session"].map(q.iloc[:, 1])
    d["InFit"] = mob & (d["Acceleration"] >= d["AccCutLo"]) & (d["Acceleration"] <= d["AccCutHi"])
    return d


_DUNN_BIN_COLUMNS = ["bin", "bin_lo", "bin_hi", "bin_centre", "n_epochs", "median_acc",
                     "median", "p25", "p75", "whisker_lo", "whisker_hi"]


def dunn_bin_table(rows, col):
    """Per ACC_BIN_WIDTH acceleration bin of one file's `rows`: number of
    epochs, median acceleration, and the median, quartiles and
    DUNN_WHISKER_PCTILES percentiles of `col`."""
    d = rows.dropna(subset=["Acceleration", col])
    out = []
    for k, gb in d.groupby(acc_bin_index(d["Acceleration"])):
        v = gb[col].to_numpy(dtype=float)
        w_lo, q25, q50, q75, w_hi = np.percentile(
            v, [DUNN_WHISKER_PCTILES[0], 25, 50, 75, DUNN_WHISKER_PCTILES[1]])
        out.append({"bin": int(k), "bin_lo": (k - 0.5) * ACC_BIN_WIDTH, "bin_hi": (k + 0.5) * ACC_BIN_WIDTH,
                    "bin_centre": k * ACC_BIN_WIDTH, "n_epochs": len(v),
                    "median_acc": float(np.median(gb["Acceleration"])), "median": q50,
                    "p25": q25, "p75": q75, "whisker_lo": w_lo, "whisker_hi": w_hi})
    return pd.DataFrame(out, columns=_DUNN_BIN_COLUMNS)


def dunn_fit(bins):
    """OLS of the bin medians on the bins' median acceleration, as the paper's
    regression line; NaN if fewer than DUNN_MIN_FIT_BINS bins."""
    res = {"n_bins": len(bins), "beta1": np.nan, "beta1_se": np.nan, "intercept": np.nan,
           "r2": np.nan, "pvalue": np.nan}
    if len(bins) >= DUNN_MIN_FIT_BINS and bins["median_acc"].nunique() > 1:
        lr = linregress(bins["median_acc"], bins["median"])
        res.update(beta1=lr.slope, beta1_se=lr.stderr, intercept=lr.intercept,
                   r2=lr.rvalue ** 2, pvalue=lr.pvalue)
    return res


def dunn_class(beta1, significant):
    """DUNN_SIGN_CLASSES class of one fit ('Not fitted' if beta1 is NaN)."""
    if not np.isfinite(beta1):
        return "Not fitted"
    sign = "Positive" if beta1 > 0 else "Negative"
    return f"{sign}, {'significant' if significant else 'n.s.'}"


def dunn_per_file(d):
    """Acceleration-bin tables and OLS fits of every file (Session) for every
    DUNN_MEASURES measure. `d`: dunn_mark_epochs rows (InFit, Mobile,
    Acceleration, AccCutLo/Hi, Session, Recording, Animal, the measures).

    Returns (fits: one row per file and measure, bins: one row per file,
    measure and acceleration bin of the fitted epochs)."""
    fit_rows, bin_parts = [], []
    for ses, g in d.groupby("Session", sort=True):
        rows_fit, imm = g[g["InFit"]], g[~g["Mobile"].astype(bool)]
        rows_cut = g[g["Mobile"].astype(bool) & ~g["InFit"]]
        meta = {"Session": ses, "Recording": g["Recording"].iloc[0], "Animal": g["Animal"].iloc[0]}
        for col, *_rest in DUNN_MEASURES:
            b = dunn_bin_table(rows_fit, col)
            fit_rows.append({
                **meta, "measure": col, **dunn_fit(b),
                "n_epochs_fit": int(rows_fit[col].notna().sum()),
                "n_epochs_immobile": int(imm[col].notna().sum()),
                "n_epochs_cut": int(rows_cut[col].notna().sum()),
                "acc_cut_lo": g["AccCutLo"].iloc[0], "acc_cut_hi": g["AccCutHi"].iloc[0],
                "fit_acc_min": b["median_acc"].min() if len(b) else np.nan,
                "fit_acc_max": b["median_acc"].max() if len(b) else np.nan,
            })
            bin_parts.append(b.assign(**meta, measure=col))
    fits = pd.DataFrame(fit_rows)
    bins = pd.concat(bin_parts, ignore_index=True)
    bins = bins[["Animal", "Recording", "Session", "measure"] + _DUNN_BIN_COLUMNS]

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


def _cut_text(lab):
    """How the epochs in the fit were chosen (figure notes)."""
    return (f"speed ≥ {MIN_SPEED_CMS:g} cm/s and signed acceleration within the file's "
            f"{DUNN_ACC_PCTILES[0]:g}th–{DUNN_ACC_PCTILES[1]:g}th percentile"
            + ("" if lab['key'] == 'All' else f", then {lab['name'].lower()} epochs only, x = |a|"))


def plot_dunn_file(g, bins, fits, out_path, lab=LAB_ALL):
    """Dunn et al. Fig. 3c,d-style figure of one file, one panel per
    DUNN_MEASURES measure: every 0.25 s epoch (black: in the fit; gray:
    speed < MIN_SPEED_CMS, not in the fit), box plots per acceleration bin
    (median, IQR, whiskers 9th-91st percentile), the OLS line through the bin
    medians (pink) and beta1, R^2, p as on the paper's panels.
    `g`: the file's dunn_mark_epochs rows; `bins` / `fits`: its dunn_per_file rows."""
    rows_fit, imm = g[g["InFit"]], g[~g["Mobile"].astype(bool)]
    n_cut = int((g["Mobile"].astype(bool) & ~g["InFit"]).sum())
    n = len(DUNN_MEASURES)
    fig, axes = plt.subplots(1, n, figsize=(4.8 * n, 4.4))
    axes = np.atleast_1d(axes)
    if len(bins):
        x_lo, x_hi = bins["bin_lo"].min(), bins["bin_hi"].max()
    else:
        x_lo, x_hi = -ACC_BIN_WIDTH, ACC_BIN_WIDTH
    outside = []
    for ax, (col, title, ylabel, unit) in zip(axes, DUNN_MEASURES):
        f = fits[fits["measure"] == col].iloc[0]
        b = bins[bins["measure"] == col].sort_values("bin")
        yi = imm[["Acceleration", col]].dropna()
        yi = yi[(yi["Acceleration"] >= x_lo) & (yi["Acceleration"] <= x_hi)]
        yf = rows_fit[["Acceleration", col]].dropna()
        ax.scatter(yi["Acceleration"], yi[col], s=DUNN_EPOCH_SIZE, color=DUNN_IMMOBILE_COLOR, linewidths=0,
                   alpha=DUNN_EPOCH_ALPHA, rasterized=True, zorder=1)
        ax.scatter(yf["Acceleration"], yf[col], s=DUNN_EPOCH_SIZE, color='black', linewidths=0,
                   alpha=DUNN_EPOCH_ALPHA, rasterized=True, zorder=2)
        if len(b):
            stats = [{"med": r.median, "q1": r.p25, "q3": r.p75, "whislo": r.whisker_lo,
                      "whishi": r.whisker_hi, "fliers": []} for r in b.itertuples()]
            bp = ax.bxp(stats, positions=b["bin_centre"].to_numpy(), widths=0.6 * ACC_BIN_WIDTH,
                        showfliers=False, manage_ticks=False)
            for art in (*bp["boxes"], *bp["medians"], *bp["whiskers"], *bp["caps"]):
                art.set_color(DUNN_BOX_COLOR)
                art.set_linewidth(1.3)
                art.set_zorder(3)
        y_extra = []
        if np.isfinite(f["beta1"]):
            xs = np.array([f["fit_acc_min"], f["fit_acc_max"]])
            ys = f["intercept"] + f["beta1"] * xs
            ax.plot(xs, ys, color=DUNN_FIT_COLOR, linewidth=2.5, zorder=4, solid_capstyle='round')
            y_extra = list(ys)
            star = "  *" if f["significant"] else ""
            ax.set_title(f"{title}\nβ₁ = {_fmt_e(f['beta1'])},  R² = {f['r2']:.2f},  "
                         f"p = {_fmt_e(f['pvalue'])}{star}", fontsize=10)
        else:
            ax.set_title(f"{title}\nnot fitted ({int(f['n_bins'])} acceleration bin(s) "
                         f"< {DUNN_MIN_FIT_BINS})", fontsize=10)
        if lab['key'] == 'All':
            ax.axvline(0, color='#707070', linestyle=':', linewidth=1, zorder=0)
        # y-axis: DUNN_YLIM_PCTILE of the epochs, widened to every box and the line
        vals = pd.concat([yi[col], yf[col]]).to_numpy(dtype=float)
        if len(vals):
            lo, hi = np.percentile(vals, DUNN_YLIM_PCTILE)
            if len(b):
                lo, hi = min(lo, b["whisker_lo"].min()), max(hi, b["whisker_hi"].max())
            if y_extra:
                lo, hi = min(lo, *y_extra), max(hi, *y_extra)
            pad = 0.05 * (hi - lo) if hi > lo else 1.0
            ax.set_ylim(lo - pad, hi + pad)
            outside.append(f"{title} {int(((vals < lo - pad) | (vals > hi + pad)).sum())}")
        ax.set_xlim(x_lo - 1, x_hi + 1)
        ax.set_xlabel(f"{lab['xname']} ({ACC_UNIT})", fontsize=11)
        ax.set_ylabel(ylabel, fontsize=11)
        ax.spines[['top', 'right']].set_visible(False)

    f0 = fits.iloc[0]
    k_txt = (f"p < {DUNN_ALPHA:g}/k = {f0['alpha']:.3g} (k = {int(f0['k_files'])} fitted file(s) of the "
             f"recording)" if np.isfinite(f0["alpha"]) else "no fitted file in the recording")
    note = "\n".join([
        f"Black: {len(rows_fit)} 0.25 s epochs in the fit ({_cut_text(lab)}; the file's cut: "
        f"{f0['acc_cut_lo']:.1f} to {f0['acc_cut_hi']:.1f} {ACC_UNIT}).  Gray: {len(yi)} epochs with speed "
        f"< {MIN_SPEED_CMS:g} cm/s, not in the fit.  {n_cut} moving epochs outside the cut not used or shown.",
        f"Boxes: {ACC_BIN_WIDTH:g} {ACC_UNIT} acceleration bins centred on 0; median, IQR, whiskers "
        f"{DUNN_WHISKER_PCTILES[0]:g}th–{DUNN_WHISKER_PCTILES[1]:g}th percentile.  Pink: OLS line through the "
        f"bin medians (vs the bins' median acceleration), as Dunn et al. 2022 Fig. 3.",
        f"* significant: {k_txt}.  Epochs outside the y-axis: {', '.join(outside)}.",
        *([lab['note']] if lab['note'] else []),
    ])
    fig.suptitle(f"{f0['Animal']}  —  {f0['Recording']}  —  {f0['Session']}", fontsize=10, y=1.02)
    fig.tight_layout()
    fig.text(0.5, -0.01, note, ha='center', va='top', fontsize=7.5, linespacing=1.4)
    fig.savefig(out_path, dpi=150, bbox_inches='tight', pad_inches=0.15)
    plt.close(fig)


def dunn_summary_lines(summary, lab=LAB_ALL):
    """Text summary (also printed) of dunn_summary."""
    lines = [f"Dunn et al. 2022 Fig. 3 method with {lab['xname'].lower()} as the predictor, per .ncs file: "
             f"OLS through the medians of {ACC_BIN_WIDTH:g} {ACC_UNIT} acceleration bins (centred on 0) of the "
             f"0.25 s epochs in the fit ({_cut_text(lab)}); significant if p < {DUNN_ALPHA:g}/k; "
             f">= {DUNN_MIN_FIT_BINS} bins to fit."]
    if lab['note']:
        lines.append(lab['note'])
    for col, title, _ylabel, unit in DUNN_MEASURES:
        lines.append(f"\n{title} [{col}] vs {lab['xname'].lower()} (beta1 in {unit} per {ACC_UNIT}):")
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


def run_dunn_acc_theta(d, out_dir=None, lab=LAB_ALL, plot_files=True):
    """The v5 analysis (see the section header) of `d` (dunn_mark_epochs rows,
    with PowerAbsdB): per-file fits, summary, the summary figures over all
    files -> `out_dir` (default OUTPUT_DIR), the per-file tables and figures ->
    `out_dir`/DunnFig3. Returns (fits, bins, summary)."""
    out_dir = Path(out_dir) if out_dir is not None else OUTPUT_DIR
    dunn_dir = out_dir / DUNN_SUBDIR
    dunn_dir.mkdir(parents=True, exist_ok=True)
    fits, bins = dunn_per_file(d)
    summary = dunn_summary(fits)

    cols = ["Animal", "Recording", "Session", "beta1", "beta1_se", "intercept", "r2", "pvalue",
            "n_bins", "k_files", "alpha", "significant", "class", "n_epochs_fit", "n_epochs_immobile",
            "n_epochs_cut", "acc_cut_lo", "acc_cut_hi", "fit_acc_min", "fit_acc_max"]
    sheets = {col: fits.loc[fits["measure"] == col, cols].rename(columns={"Session": "File"})
              for col, *_rest in DUNN_MEASURES}
    sheets["summary"] = summary
    save_tables(dunn_dir, "DunnFig3_fits", sheets, lab['fmt'])
    save_tables(dunn_dir, "DunnFig3_acc_bins", {"bins": bins.rename(columns={"Session": "File"})}, lab['fmt'])

    lines = dunn_summary_lines(summary, lab)
    with open(dunn_dir / "DunnFig3_summary.txt", "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    for line in lines:
        print(line)

    run_dunn_summary_figures(d, fits, out_dir, lab)

    if plot_files:
        file_dir = dunn_dir / "PerFile"
        file_dir.mkdir(exist_ok=True)
        fits_by, bins_by = dict(tuple(fits.groupby("Session"))), dict(tuple(bins.groupby("Session")))
        for i, (ses, g) in enumerate(d.groupby("Session", sort=True), start=1):
            plot_dunn_file(g, bins_by.get(ses, bins.iloc[0:0]), fits_by[ses],
                           file_dir / (re.sub(r'[^\w.-]', '_', ses) + ".png"), lab)
            if i % 50 == 0:
                print(f'  per-file figures: {i}/{d["Session"].nunique()}')
        print(f'Saved {d["Session"].nunique()} per-file figures -> {file_dir}')
    return fits, bins, summary


# %% ==================== Summary figures over all files ===============================
#
# Drawn by run_dunn_summary_figures from the per-file fits of dunn_per_file (unit
# = .ncs file; significant = p < DUNN_ALPHA / k; sign = the file's own slope),
# into the analysis folder -- the figures of ThetaVsSpeed_v12_Ferret_Mobility.py
# with acceleration on the x-axis:
#   DunnFig3_AllFiles.png          Fig. 3c,d-style panels with every file at once:
#                                  each epoch in the fit in the light (Pastel1)
#                                  colour of its animal, immobile epochs gray; one
#                                  OLS line per file in the saturated (Set1) version
#                                  of the animal's colour; significant files' lines
#                                  with a black outline. Below: mean +/- SD of the
#                                  slopes and the significant files, all + per animal.
#   DunnFig3_AllFiles_ByAnimal.png the same, one panel per animal (axes shared per row)
#   FileSlopes_<measure>.png       beta1 per file by animal (significant outlined,
#                                  per-animal mean bar) with one-sample t-test and
#                                  Wilcoxon (files independent) and the LMM
#                                  beta1 ~ 1 + (1 | Recording) (not part of Dunn et al.,
#                                  who give mean +/- SD only; as in ThetaVsSpeed v12)
#   IndividualCorrel_PercentPositive.png   % of fitted files per slope class
#   IndividualCorrel_BothSignificant.png   files significant for both measures,
#                                  by sign combination
#   IndividualCorrel_AllFilesSignificant.png   % of sessions (recording folders)
#                                  whose fitted files are all significant
#   + their tables (.xlsx in OUTPUT_DIR, .csv in Acc / Decel) and
#   IndividualCorrel_per_file (per-file rows + class counts).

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
DUNN_ALL_EPOCH_ALPHA = 0.45       # epochs in the fit, animal colour
DUNN_ALL_IMMOBILE_ALPHA = 0.35    # epochs with speed < MIN_SPEED_CMS, gray
DUNN_ALL_YLIM_PCTILE = (0.5, 99.5)  # y-axis: this range of the epochs (+ every line)
DUNN_ALL_XLIM_PCTILE = (0.1, 99.9)  # x-axis: this range of the fitted epochs' acceleration (+ every line)
DUNN_ALL_SEED = 0                 # random drawing order of the epochs (animals mixed)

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


def _all_files_limits(fit_ep, imm_ep, fits, col):
    """((x lo, x hi), (y lo, y hi)) of the all-files panels of measure `col`."""
    vals = pd.concat([fit_ep[col], imm_ep[col]]).dropna().to_numpy(dtype=float)
    lo, hi = np.percentile(vals, DUNN_ALL_YLIM_PCTILE)
    f = fits[(fits["measure"] == col) & fits["beta1"].notna()]
    ends = np.concatenate([f["intercept"] + f["beta1"] * f["fit_acc_min"],
                           f["intercept"] + f["beta1"] * f["fit_acc_max"]])
    if len(ends):
        lo, hi = min(lo, ends.min()), max(hi, ends.max())
    pad = 0.04 * (hi - lo) if hi > lo else 1.0
    x_lo, x_hi = np.percentile(fit_ep["Acceleration"].dropna(), DUNN_ALL_XLIM_PCTILE)
    if len(f):
        x_lo, x_hi = min(x_lo, f["fit_acc_min"].min()), max(x_hi, f["fit_acc_max"].max())
    return (x_lo - 1, x_hi + 1), (lo - pad, hi + pad)


def draw_all_files_panel(ax, fit_ep, imm_ep, fits, col, ylabel, ylim, xlim, rng, lab):
    """Every epoch of `fit_ep` / `imm_ep` and every file's OLS line of `fits`
    (measure `col`) on `ax`. Returns the number of epochs outside the axes."""
    yi = imm_ep[["Acceleration", col]].dropna()
    yi = yi[(yi["Acceleration"] >= xlim[0]) & (yi["Acceleration"] <= xlim[1])]
    ax.scatter(yi["Acceleration"], yi[col], s=DUNN_ALL_EPOCH_SIZE, color=DUNN_IMMOBILE_COLOR, linewidths=0,
               alpha=DUNN_ALL_IMMOBILE_ALPHA, rasterized=True, zorder=1)
    yf = fit_ep[["Acceleration", col, "Animal"]].dropna(subset=["Acceleration", col])
    yf = yf.iloc[rng.permutation(len(yf))]          # animals mixed, none drawn on top of the rest
    cmap = {a: animal_color(a) for a in yf["Animal"].unique()}
    ax.scatter(yf["Acceleration"], yf[col], s=DUNN_ALL_EPOCH_SIZE, c=yf["Animal"].map(cmap).tolist(),
               linewidths=0, alpha=DUNN_ALL_EPOCH_ALPHA, rasterized=True, zorder=2)

    f = fits[(fits["measure"] == col) & fits["beta1"].notna()]
    for sig in (False, True):                       # significant lines on top
        for r in f[f["significant"] == sig].itertuples():
            xs = np.array([r.fit_acc_min, r.fit_acc_max])
            ax.plot(xs, r.intercept + r.beta1 * xs, color=dunn_line_color(r.Animal),
                    lw=DUNN_SIG_LINE_W if sig else DUNN_LINE_W, alpha=1.0 if sig else DUNN_LINE_ALPHA,
                    solid_capstyle='round', zorder=4 if sig else 3,
                    path_effects=_sig_line_effects() if sig else None)

    if lab['key'] == 'All':
        ax.axvline(0, color='#707070', linestyle=':', linewidth=1, zorder=0)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xlabel(f"{lab['xname']} ({ACC_UNIT})", fontsize=11)
    ax.set_ylabel(ylabel, fontsize=11)
    ax.spines[['top', 'right']].set_visible(False)
    v = pd.concat([yi[col], yf[col]]).to_numpy(dtype=float)
    return int(((v < ylim[0]) | (v > ylim[1])).sum())


def _slope_text(f, name, unit):
    """'name: n, beta1 mean +/- SD, significant +a / -b' of fitted fit rows `f`."""
    sig = f["significant"].astype(bool)
    sd = f["beta1"].std(ddof=1) if len(f) >= 2 else np.nan
    return (f"{name}: n = {len(f)}, β₁ = {f['beta1'].mean():.3g} ± {sd:.2g} {unit}/({ACC_UNIT}) "
            f"(mean ± SD); significant +{int((sig & (f['beta1'] > 0)).sum())} / "
            f"−{int((sig & (f['beta1'] <= 0)).sum())}")


def _all_files_legend(animals, n_files):
    """(handles, labels): per animal its epoch and line colour side by side,
    then the immobile epochs and the two line styles."""
    h, lab = [], []
    for a in animals:
        h.append((plt.Line2D([], [], ls='', marker='o', ms=6, mfc=animal_color(a), mec='none'),
                  plt.Line2D([], [], color=dunn_line_color(a), lw=2)))
        lab.append(f"{a} ({n_files.get(a, 0)} files)")
    h.append(plt.Line2D([], [], ls='', marker='o', ms=6, mfc=DUNN_IMMOBILE_COLOR, mec='none'))
    lab.append(f"speed < {MIN_SPEED_CMS:g} cm/s (not in the fits)")
    h.append(plt.Line2D([], [], color='0.45', lw=DUNN_LINE_W))
    lab.append("file OLS line, n.s.")
    h.append(plt.Line2D([], [], color='0.45', lw=DUNN_SIG_LINE_W, path_effects=_sig_line_effects()))
    lab.append(f"file OLS line, p < {DUNN_ALPHA:g} / k")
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


def _all_files_method_lines(n_out, lab):
    return [
        f"Points: 0.25 s ACG theta epochs. Coloured: epochs in the fits ({_cut_text(lab)}), light colour of the "
        f"file's animal; gray: epochs with speed < {MIN_SPEED_CMS:g} cm/s. Moving epochs outside the cut not shown.",
        f"Lines: one per file, OLS through the medians of its {ACC_BIN_WIDTH:g} {ACC_UNIT} acceleration bins "
        f"(centred on 0; ≥ {DUNN_MIN_FIT_BINS} bins), drawn over the bins' median accelerations (Dunn et al. "
        f"2022 Fig. 3 method). Black outline: file slope p < {DUNN_ALPHA:g} / k, k = fitted files of its recording.",
        "Epochs outside the axes: " + ", ".join(n_out) + ".",
        *([lab['note']] if lab['note'] else []),
    ]


def plot_dunn_all_files(fit_ep, imm_ep, fits, out_path, lab=LAB_ALL):
    """DunnFig3_AllFiles.png: one panel per DUNN_MEASURES measure, every file together."""
    rng = np.random.default_rng(DUNN_ALL_SEED)
    animals = ordered_animals(fits["Animal"])
    n_files = fits.drop_duplicates("Session").groupby("Animal").size().to_dict()
    fig, axes = plt.subplots(1, len(DUNN_MEASURES), figsize=(6.2 * len(DUNN_MEASURES), 5.0))
    axes = np.atleast_1d(axes)
    stats, n_out = [], []
    for ax, (col, title, ylabel, unit) in zip(axes, DUNN_MEASURES):
        xlim, ylim = _all_files_limits(fit_ep, imm_ep, fits, col)
        n = draw_all_files_panel(ax, fit_ep, imm_ep, fits, col, ylabel, ylim, xlim, rng, lab)
        f = fits[(fits["measure"] == col) & fits["beta1"].notna()]
        n_nf = int((fits["measure"] == col).sum()) - len(f)
        ax.set_title(f"{title} vs. {lab['name'].lower()}\n{len(f)} fitted files ({n_nf} not fitted), "
                     f"{int(f['significant'].sum())} significant", fontsize=11, weight='bold')
        n_out.append(f"{title} {n}")
        stats.append(f"{title}  —  " + _slope_text(f, "all files", unit))
        stats += ["      " + _slope_text(f[f["Animal"] == a], a, unit)
                  for a in animals if (f["Animal"] == a).any()]
    fig.suptitle(f"Theta vs. {lab['name'].lower()}: every file (Dunn et al. 2022 Fig. 3 method)",
                 fontsize=13, weight='bold')
    fig.tight_layout()
    _legend_and_text_below(fig, axes, _all_files_legend(animals, n_files), ncol=len(animals) + 3,
                           lines=stats + [""] + _all_files_method_lines(n_out, lab))
    fig.savefig(out_path, dpi=250, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


def plot_dunn_all_files_by_animal(fit_ep, imm_ep, fits, out_path, lab=LAB_ALL):
    """DunnFig3_AllFiles_ByAnimal.png: rows = DUNN_MEASURES, columns = animals;
    a row's axes are those of DunnFig3_AllFiles.png."""
    rng = np.random.default_rng(DUNN_ALL_SEED)
    animals = ordered_animals(fits["Animal"])
    n_files = fits.drop_duplicates("Session").groupby("Animal").size().to_dict()
    fig, axes = plt.subplots(len(DUNN_MEASURES), len(animals),
                             figsize=(4.0 * len(animals), 3.9 * len(DUNN_MEASURES)), squeeze=False)
    n_out = []
    for i, (col, title, ylabel, _unit) in enumerate(DUNN_MEASURES):
        xlim, ylim = _all_files_limits(fit_ep, imm_ep, fits, col)
        n_tot = 0
        for j, a in enumerate(animals):
            ax = axes[i, j]
            n_tot += draw_all_files_panel(ax, fit_ep[fit_ep["Animal"] == a], imm_ep[imm_ep["Animal"] == a],
                                          fits[fits["Animal"] == a], col, ylabel, ylim, xlim, rng, lab)
            f = fits[(fits["measure"] == col) & (fits["Animal"] == a) & fits["beta1"].notna()]
            sig = f["significant"].astype(bool)
            ax.set_title(f"{a}: {title}\n{len(f)} fitted files; significant "
                         f"+{int((sig & (f['beta1'] > 0)).sum())} / −{int((sig & (f['beta1'] <= 0)).sum())}",
                         fontsize=10)
            if j:
                ax.set_ylabel("")
            if i < len(DUNN_MEASURES) - 1:
                ax.set_xlabel("")
        n_out.append(f"{title} {n_tot}")
    fig.suptitle(f"Theta vs. {lab['name'].lower()}: every file, by animal (Dunn et al. 2022 Fig. 3 method)",
                 fontsize=13, weight='bold')
    fig.tight_layout()
    _legend_and_text_below(fig, axes.ravel(), _all_files_legend(animals, n_files), ncol=len(animals) + 3,
                           lines=_all_files_method_lines(n_out, lab), width=170)
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


# ---- slopes per file: group tests (as ThetaVsSpeed v12 dunn_slope_tests / plot) ----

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
        # values); estimate and SE scaled back, z and p unchanged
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


def plot_dunn_file_slopes(f, grp, ylabel, title, out_path, note=''):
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
        *([note] if note else []),
    ])
    add_details_below(fig, ax, details, legend_handles=handles, legend_ncol=2)
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


def save_dunn_file_slopes(fits, out_dir, lab=LAB_ALL):
    """FileSlopes_<measure>.png + table for every DUNN_MEASURES measure."""
    file_cols = ["Session", "Recording", "Animal", "beta1", "beta1_se", "intercept", "r2", "pvalue",
                 "n_bins", "k_files", "alpha", "significant", "class"]
    for col, title, _ylabel, unit in DUNN_MEASURES:
        rows = fits[fits["measure"] == col]
        grp, f, per_animal = dunn_slope_tests(rows)
        plot_dunn_file_slopes(f, grp, ylabel=f"β₁ ({unit} per {ACC_UNIT})",
                              title=f"{title} vs. {lab['name'].lower()} slope (per file)",
                              out_path=out_dir / f"FileSlopes_{col}.png", note=lab['note'])
        save_tables(out_dir, f"FileSlopes_{col}", {
            "per_file": rows[file_cols].rename(columns={"Session": "File"}), "per_animal": per_animal,
            "group_test": pd.DataFrame([grp])}, lab['fmt'])
        print(f"{col} per file: beta1 = {grp['beta1_mean']:.4g} +/- {grp['beta1_sem']:.3g} SEM, "
              f"n = {grp['n_files']}; t p = {grp['t_pvalue']:.3g}, Wilcoxon p = {grp['wilcoxon_pvalue']:.3g}; "
              f"LMM beta1 = {grp['lmm_beta1']:.4g}, p = {grp['lmm_pvalue']:.3g}"
              f"{'' if grp['lmm_converged'] else ' (not converged)'}; "
              f"significant +{grp['n_sig_positive']} / -{grp['n_sig_negative']}")


# ---- % of files per slope class (unit = file) ----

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


def plot_dunn_percent_classes(fits, out_path, lab=LAB_ALL):
    """IndividualCorrel_PercentPositive.png: % of fitted files per slope class,
    one bar per measure (all files), then per animal for each measure."""
    animals = ordered_animals(fits["Animal"])
    n_m = len(DUNN_MEASURES)
    fig = plt.figure(figsize=(3 + 2.2 * len(animals) * n_m, 7.2))
    gs = fig.add_gridspec(2, 1 + n_m, height_ratios=[4, 1.25], width_ratios=[n_m] + [len(animals)] * n_m)
    ax0 = fig.add_subplot(gs[0, 0])
    _stacked_percent_bars(ax0, [(title, fits.loc[fits["measure"] == col, "class"].value_counts())
                                for col, title, _y, _u in DUNN_MEASURES])
    ax0.set_ylabel("% of fitted files", fontsize=11)
    ax0.set_title("All files", fontsize=12, weight='bold')
    for k, (col, title, _y, _u) in enumerate(DUNN_MEASURES, start=1):
        ax = fig.add_subplot(gs[0, k], sharey=ax0)
        sub = fits[fits["measure"] == col]
        _stacked_percent_bars(ax, [(a, sub.loc[sub["Animal"] == a, "class"].value_counts()) for a in animals])
        ax.set_title(f"{title}, by animal", fontsize=12, weight='bold')
        ax.tick_params(labelleft=False)

    lines = []
    for col, title, _y, _u in DUNN_MEASURES:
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
    lines += [
        f"Per-file OLS of {ACC_BIN_WIDTH:g} {ACC_UNIT} acceleration-bin medians (Dunn et al. 2022 Fig. 3 method; "
        f"bins centred on 0; epochs: {_cut_text(lab)}; files with < {DUNN_MIN_FIT_BINS} bins are not fitted).",
        f"A file is significant if its slope p < {DUNN_ALPHA:g} / k (k = fitted files of its recording); "
        "unit = file: every file counted on its own; sign = sign of the file's own slope.",
        *([lab['note']] if lab['note'] else []),
    ]
    axl = fig.add_subplot(gs[1, :])
    axl.axis('off')
    handles = [plt.Rectangle((0, 0), 1, 1, color=color) for _, color in DUNN_SIGN_CLASSES]
    axl.legend(handles, [c for c, _ in DUNN_SIGN_CLASSES], loc='upper center',
               ncol=len(DUNN_SIGN_CLASSES), frameon=False, fontsize=9)
    axl.text(0.5, 0.55, "\n".join(lines), transform=axl.transAxes, ha='center', va='top',
             fontsize=9, linespacing=1.5)
    fig.suptitle(f"Theta vs. {lab['name'].lower()}: individual-file correlations [unit = file]",
                 fontsize=13, weight='bold')
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


def save_dunn_class_tables(fits, out_dir, lab=LAB_ALL):
    """IndividualCorrel_per_file: per-file rows and class counts (all files /
    by animal); percentages over the fitted files."""
    cats = [c for c, _ in DUNN_SIGN_CLASSES] + ["Not fitted"]
    overall = (fits.groupby("measure")["class"].value_counts().unstack(fill_value=0)
                   .reindex(columns=cats, fill_value=0))
    by_animal = (fits.groupby(["measure", "Animal"])["class"].value_counts().unstack(fill_value=0)
                     .reindex(columns=cats, fill_value=0))
    for t in (overall, by_animal):
        t["n_files"] = t[cats].sum(axis=1)
        t["n_files_fitted"] = t["n_files"] - t["Not fitted"]
        n_fit = t["n_files_fitted"].replace(0, np.nan)
        t["pct_slope_positive"] = 100 * (t["Positive, significant"] + t["Positive, n.s."]) / n_fit
        t["pct_sig_positive"] = 100 * t["Positive, significant"] / n_fit
        t["pct_sig_negative"] = 100 * t["Negative, significant"] / n_fit
    file_cols = ["measure", "Session", "Animal", "Recording", "beta1", "beta1_se", "intercept", "r2",
                 "pvalue", "k_files", "alpha", "significant", "n_bins", "class", "n_epochs_fit",
                 "n_epochs_immobile", "n_epochs_cut", "acc_cut_lo", "acc_cut_hi", "fit_acc_min", "fit_acc_max"]
    save_tables(out_dir, "IndividualCorrel_per_file", {
        "per_file": fits[file_cols].rename(columns={"Session": "File"}),
        "counts_all_files": overall.reset_index(), "counts_by_animal": by_animal.reset_index()}, lab['fmt'])
    print(overall.to_string())


# ---- files significant for both measures ----

def dunn_both_significant_table(fits):
    """One row per file: each measure's slope, p, threshold and class, whether
    it is significant for every DUNN_MEASURES measure, and its sign
    combination (BOTH_SIG_CATEGORIES; empty if not significant for both)."""
    cols = [m[0] for m in DUNN_MEASURES]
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
    out.loc[both & (signs > 0).all(axis=1), "Combination"] = "Both positive"
    out.loc[both & (signs < 0).all(axis=1), "Combination"] = "Both negative"
    opp = both & (out["Combination"] == "")
    out.loc[opp, "Combination"] = "Opposite signs"
    out["Direction"] = ""
    out.loc[opp, "Direction"] = signs[opp].apply(
        lambda r: ", ".join(f"{c} {'+' if r[c] > 0 else '−'}" for c in cols), axis=1)
    return out.reset_index()


def plot_dunn_both_significant(both_tbl, out_path, lab=LAB_ALL):
    """Number of files significant for both measures, per sign combination:
    all files (left) and by animal (right)."""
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
        ax0.text(i, counts_all[cat] + 0.02 * ymax, str(counts_all[cat]), ha='center', va='bottom', fontsize=10)
    ax0.set_xticks(range(len(cats)))
    ax0.set_xticklabels(cats, rotation=30, ha='right', fontsize=9)
    ax0.set_ylabel("Number of files", fontsize=11)
    ax0.set_title(f"All files\n({len(sig)} of {n_all} significant for both)", fontsize=11, weight='bold')

    ax1 = fig.add_subplot(gs[0, 1], sharey=ax0)
    w = 0.8 / len(cats)
    for j, (cat, color) in enumerate(BOTH_SIG_CATEGORIES):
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

    titles = [title for _c, title, _y, _u in DUNN_MEASURES]
    opp = sig.loc[sig["Combination"] == "Opposite signs", "Direction"].value_counts()
    opp_txt = "; ".join(f"{d}: {n}" for d, n in opp.items()) if len(opp) else "none"
    lines = [
        "Kept: files significant for both " + " and ".join(titles) + f" ({len(sig)} of {n_all} analysed files).",
        f"Significant file = file with OLS slope p < {DUNN_ALPHA:g} / k (Bonferroni over the k fitted files of its "
        "recording); sign = sign of the file's own slope.",
        f"Opposite signs split: {opp_txt}.",
        *([lab['note']] if lab['note'] else []),
    ]
    axl = fig.add_subplot(gs[1, :])
    axl.axis('off')
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=c, edgecolor='k', linewidth=0.6)
               for _, c in BOTH_SIG_CATEGORIES]
    axl.legend(handles, cats, loc='upper center', ncol=len(cats), frameon=False, fontsize=9)
    axl.text(0.5, 0.5, "\n".join(lines), transform=axl.transAxes, ha='center', va='top',
             fontsize=9, linespacing=1.5)
    fig.suptitle(f"Theta frequency and power both modulated by {lab['name'].lower()}: direction [unit = file]",
                 fontsize=12, weight='bold')
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


def save_dunn_both_significant(fits, out_dir, lab=LAB_ALL):
    """IndividualCorrel_BothSignificant.png + table (per-file rows, counts)."""
    tbl = dunn_both_significant_table(fits)
    plot_dunn_both_significant(tbl, out_dir / "IndividualCorrel_BothSignificant.png", lab)
    cats = [c for c, _ in BOTH_SIG_CATEGORIES]
    sig = tbl[tbl["BothSignificant"]]
    counts = (sig.groupby("Animal")["Combination"].value_counts().unstack(fill_value=0)
                 .reindex(index=ordered_animals(tbl["Animal"]), columns=cats, fill_value=0))
    counts.loc["All files"] = counts.sum()
    n_files = tbl.groupby("Animal").size()
    counts["n_both_significant"] = counts[cats].sum(axis=1)
    counts["n_files"] = [n_files.get(a, 0) for a in counts.index[:-1]] + [len(tbl)]
    save_tables(out_dir, "IndividualCorrel_BothSignificant", {
        "per_file": tbl.rename(columns={"Session": "File"}),
        "counts": counts.rename_axis("Animal").reset_index()}, lab['fmt'])
    print(counts.to_string())
    return tbl


# ---- sessions whose fitted files are all significant ----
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


def plot_dunn_all_files_significant(tbl, out_path, lab=LAB_ALL):
    """% of sessions whose fitted files are all significant: one 100% bar per
    DUNN_MEASURES measure, split by sign and, within each sign, by the
    session's number of fitted files (darker = more files); the rest light
    gray. Broken y-axis (0 .. largest all-significant % + 2, '~', up to 100%)."""
    from matplotlib.ticker import MaxNLocator
    measures = [(col, title) for col, title, _y, _u in DUNN_MEASURES]
    sig_text = f"file slope p < {DUNN_ALPHA:g} / k, k = fitted files of the session"
    n_ses = tbl["Recording"].nunique()
    k_max = int(max(tbl["n_files_fitted"].max() if len(tbl) else 1, 1))
    levels = list(range(1, k_max + 1))
    pct_all = [100 * tbl.loc[tbl["Measure"] == c, "AllFilesSignificant"].mean()
               for c, _t in measures if (tbl["Measure"] == c).any()]
    y_top = min(max(pct_all, default=0.0) + 2.0, 100.0)   # upper limit of the lower panel
    # no break when no session is all significant (the lower panel would be empty)
    broken = max(pct_all, default=0.0) > 0 and y_top < 90

    # ---- figure laid out in inches ----
    left, right = 1.0, 0.5
    legend_h, notes_h = 1.0, 1.9 + (0.4 if lab['note'] else 0.0)   # below the x tick labels
    bottom = 0.35 + notes_h + legend_h + 0.45
    fig_w, fig_h = left + ALL_SIG_PLOT_W + right, bottom + ALL_SIG_PLOT_H + 0.9
    fig = plt.figure(figsize=(fig_w, fig_h))
    fx, fy = (lambda v: v / fig_w), (lambda v: v / fig_h)
    if broken:
        hi_h = ALL_SIG_HI_FRAC * (ALL_SIG_PLOT_H - ALL_SIG_GAP_IN)
        lo_h = ALL_SIG_PLOT_H - ALL_SIG_GAP_IN - hi_h
        ax = fig.add_axes([fx(left), fy(bottom), fx(ALL_SIG_PLOT_W), fy(lo_h)])
        ax_hi = fig.add_axes([fx(left), fy(bottom + lo_h + ALL_SIG_GAP_IN), fx(ALL_SIG_PLOT_W), fy(hi_h)],
                             sharex=ax)
        axes = (ax_hi, ax)
        y_hi_lo = 100 - hi_h / lo_h * y_top   # same % per inch as the lower panel
        y_span = y_top
    else:
        lo_h = ALL_SIG_PLOT_H
        ax_hi, ax = None, fig.add_axes([fx(left), fy(bottom), fx(ALL_SIG_PLOT_W), fy(ALL_SIG_PLOT_H)])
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
    title_ax.set_title(f"Sessions with all theta files\nsignificantly correlated with {lab['name'].lower()}",
                       fontsize=12, weight='bold', pad=10)

    # ---- legend + notes below the plot, centred on the plot area ----
    x_mid = fx(left + ALL_SIG_PLOT_W / 2)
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
        *([lab['note']] if lab['note'] else []),
    ]
    fig.text(x_mid, y_leg - fy(legend_h + 0.05), "\n".join(textwrap.fill(l, 75) for l in lines),
             ha='center', va='top', fontsize=7, linespacing=1.4)
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


def save_dunn_all_files_significant(fits, out_dir, lab=LAB_ALL):
    """IndividualCorrel_AllFilesSignificant.png + table (per-session rows,
    counts overall / by animal / by number of fitted files)."""
    tbl = dunn_all_files_significant_table(fits)
    plot_dunn_all_files_significant(tbl, out_dir / "IndividualCorrel_AllFilesSignificant.png", lab)
    cats = [c for c, _ in ALL_SIG_CATEGORIES] + ["Not all significant"]
    sheets = {"per_session": tbl.rename(columns={"Recording": "Session (recording folder)"})}
    for name, keys in (("counts_all_sessions", ["Measure"]), ("counts_by_animal", ["Measure", "Animal"]),
                       ("counts_by_n_files", ["Measure", "n_files_fitted"])):
        t = (tbl.groupby(keys)["Category"].value_counts().unstack(fill_value=0)
                .reindex(columns=cats, fill_value=0))
        t["n_sessions"] = t[cats].sum(axis=1)
        t["n_all_significant"] = t[cats[:-1]].sum(axis=1)
        t["pct_all_significant"] = 100 * t["n_all_significant"] / t["n_sessions"]
        sheets[name] = t.reset_index()
    save_tables(out_dir, "IndividualCorrel_AllFilesSignificant", sheets, lab['fmt'])
    return tbl


def run_dunn_summary_figures(d, fits, out_dir=None, lab=LAB_ALL):
    """Every figure / table of this section -> `out_dir` (default OUTPUT_DIR).
    `d`: dunn_mark_epochs rows with PowerAbsdB; `fits`: dunn_per_file fits of `d`."""
    out_dir = Path(out_dir) if out_dir is not None else OUTPUT_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    fit_ep, imm_ep = d[d["InFit"]], d[~d["Mobile"].astype(bool)]
    plot_dunn_all_files(fit_ep, imm_ep, fits, out_dir / "DunnFig3_AllFiles.png", lab)
    plot_dunn_all_files_by_animal(fit_ep, imm_ep, fits, out_dir / "DunnFig3_AllFiles_ByAnimal.png", lab)
    save_dunn_file_slopes(fits, out_dir, lab)
    plot_dunn_percent_classes(fits, out_dir / "IndividualCorrel_PercentPositive.png", lab)
    save_dunn_both_significant(fits, out_dir, lab)
    save_dunn_all_files_significant(fits, out_dir, lab)
    save_dunn_class_tables(fits, out_dir, lab)
    print(f"Saved the summary figures over all files -> {out_dir}")


# %% ==================== Acceleration vs. deceleration epochs, analysed separately ====
#
# The epochs kept by the combined analysis (dunn_mark_epochs: the percentile cut
# is taken on the signed acceleration first) are split by the sign of their
# acceleration and the Dunn analysis is run on each half on its own:
#   * Acc   : epochs with a >= ACC_BIN_WIDTH / 2 (bins centred 4, 8, 12 ... cm/s^2)
#             -> OUTPUT_DIR/Acc
#   * Decel : epochs with a < -ACC_BIN_WIDTH / 2 (bins centred -4, -8 ...)
#             -> OUTPUT_DIR/Decel
# An epoch is one 0.25 s time bin; the 0 bin [-ACC_BIN_WIDTH/2, ACC_BIN_WIDTH/2)
# -- near-constant speed -- is in neither. The predictor is the MAGNITUDE |a| in
# both halves, so the Decel x-axis runs from 0 to hard braking and a positive
# slope means theta rises with stronger deceleration (same reading as in Acc).
# The signed value is kept as AccelerationSigned. Immobile epochs are split the
# same way (drawn gray). Tables are written as .csv.

SPLIT_LABELS = {
    'Acc': dict(key='Acc', name='Acceleration', xname='Acceleration', fmt='csv',
                note=f'Acceleration epochs only: {BINSIZE:g} s epochs with a ≥ {ACC_BIN_WIDTH / 2:g} '
                     f'{ACC_UNIT} (near-zero bin excluded), after the combined analysis\'s percentile cut.'),
    'Decel': dict(key='Decel', name='Deceleration', xname='|Deceleration|', fmt='csv',
                  note=f'Deceleration epochs only: {BINSIZE:g} s epochs with a < −{ACC_BIN_WIDTH / 2:g} '
                       f'{ACC_UNIT} (near-zero bin excluded), after the combined analysis\'s percentile cut; '
                       f'x = |a|, so slope > 0 = theta rises with harder braking.'),
}


def split_acc_decel(d, key):
    """Epochs of one direction ('Acc' or 'Decel', see SPLIT_LABELS) of
    dunn_mark_epochs rows `d` (InFit kept), with Acceleration replaced by its
    magnitude and the signed value kept as AccelerationSigned. Uses the same
    0-centred bins as everywhere else, so the 0 bin is excluded from both."""
    k = acc_bin_index(d["Acceleration"])
    out = d[k >= 1 if key == 'Acc' else k <= -1].copy()
    out["AccelerationSigned"] = out["Acceleration"]
    out["Acceleration"] = out["Acceleration"].abs()
    return out


def run_acc_decel_split(d, out_root=OUTPUT_DIR, plot_files=True, source=''):
    """The Dunn analysis on the acceleration and on the deceleration epochs of
    `d` (dunn_mark_epochs rows) separately -> <out_root>/Acc and <out_root>/Decel.
    `source` (e.g. the parquet path) is recorded in each folder's Split_settings.csv."""
    import datetime
    k_all = acc_bin_index(d["Acceleration"])
    in_fit = d["InFit"].to_numpy()
    for key, lab in SPLIT_LABELS.items():
        out_dir = Path(out_root) / key
        out_dir.mkdir(parents=True, exist_ok=True)
        sub = split_acc_decel(d, key)
        n_fit = int(sub["InFit"].sum())
        print(f'\n===== {key}: {n_fit} epochs in the fit = {100 * n_fit / max(in_fit.sum(), 1):.1f}% of the '
              f'combined analysis\'s ({100 * ((k_all == 0) & in_fit).sum() / max(in_fit.sum(), 1):.1f}% are in '
              f'the excluded 0 bin) -> {out_dir}')
        settings = {
            'run_datetime': datetime.datetime.now().isoformat(timespec='seconds'),
            'input': source or 'in-memory DataFrame (ThetaVsAcc driver)',
            'subset': lab['note'],
            'epoch': f'one {BINSIZE:g} s time bin, classed by the sign of its acceleration; no minimum run length',
            'predictor': '|a| (magnitude) in cm/s^2; signed value kept as AccelerationSigned',
            'cut': f'DUNN_ACC_PCTILES {DUNN_ACC_PCTILES} of each file\'s moving epochs\' SIGNED acceleration, '
                   'taken before the split',
            'ACC_BIN_WIDTH': ACC_BIN_WIDTH, 'MIN_SPEED_CMS': MIN_SPEED_CMS,
            'DUNN_MIN_FIT_BINS': DUNN_MIN_FIT_BINS, 'DUNN_ALPHA': f'{DUNN_ALPHA} / k',
            'n_epochs_in_fit': n_fit, 'n_files': sub["Session"].nunique(), 'n_animals': sub["Animal"].nunique(),
            'abs_acc_in_fit_p5_p50_p95': ' / '.join(
                f'{v:.1f}' for v in sub.loc[sub["InFit"], "Acceleration"].quantile([0.05, 0.5, 0.95])),
        }
        pd.DataFrame({'parameter': list(settings), 'value': [str(v) for v in settings.values()]}
                     ).to_csv(out_dir / 'Split_settings.csv', index=False, encoding='utf-8-sig')
        run_dunn_acc_theta(sub, out_dir, lab, plot_files)


def run_dunn_analyses(df, out_root=OUTPUT_DIR, plot_files=True, source=''):
    """The whole v5 analysis of the per-time-bin rows `df` (process_root_directory
    output or the saved parquet): PowerAbsdB, the per-file percentile cut, the
    combined Dunn analysis -> `out_root`, and the Acc / Decel split ->
    `out_root`/Acc, /Decel."""
    d = dunn_mark_epochs(add_absolute_power_db(df))
    mob = d["Mobile"].astype(bool)
    print(f'Dunn epochs: {int(d["InFit"].sum())} in the fit of {int(mob.sum())} moving epochs '
          f'(per-file {DUNN_ACC_PCTILES[0]:g}th-{DUNN_ACC_PCTILES[1]:g}th percentile of acceleration); '
          f'median cut {d.groupby("Session")["AccCutLo"].first().median():.1f} to '
          f'{d.groupby("Session")["AccCutHi"].first().median():.1f} {ACC_UNIT}')
    run_dunn_acc_theta(d, out_root, LAB_ALL, plot_files)
    run_acc_decel_split(d, out_root, plot_files, source)
    return d



# %% ==================== Run metadata ===============================================

def _script_path():
    """Absolute path of this script (falls back to the working directory when
    run cell-by-cell/interactively, where __file__ isn't defined)."""
    try:
        return Path(__file__).resolve()
    except NameError:
        return Path(NCS_REPAIR_DIR) / 'ThetaVsAcc_v5.py'


def save_run_metadata(meta_dir=META_DIR, source=''):
    """Write every setting that determines this script's output (config block
    + hard-coded values used later in the file), the data directory it was
    run on, and the script's name/directory and run time to a 2-column
    (parameter, value) CSV in `meta_dir`, and save a copy of the script
    itself there, so the results folder records exactly how it was made.
    `source`: the parquet the analysis was run from ('' = this run's pipeline)."""
    import datetime
    import shutil
    script_path = _script_path()
    meta = {
        # ---- provenance ----
        'script_name':              script_path.name,
        'script_dir':               script_path.parent,
        'run_datetime':             datetime.datetime.now().isoformat(timespec='seconds'),
        'data_dir (ROOT_DIR)':      ROOT_DIR,
        'OUTPUT_DIR':               OUTPUT_DIR,
        'OUTPUT_PARQUET':           OUTPUT_PARQUET,
        'analysis_input':           source or 'this run (process_root_directory)',
        'ACG_EPOCHS_PARQUET':       ACG_EPOCHS_PARQUET,
        # ---- ACG theta epochs (as ThetaVsSpeed_v11 / v12) ----
        'ACG_MODULE_NAME':          ACG_MODULE_NAME,
        'acg_module_file':          Path(acg.__file__).resolve(),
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
        'time_bin_grid':            'bin b = [trace start + b * BINSIZE, + BINSIZE] (untrimmed trace start, '
                                    'as the ACG epochs), in ACG epoch b // (EPOCH_SEC / BINSIZE); bins of '
                                    'theta epochs kept; acceleration computed on the full grid before the '
                                    'selection; dB baseline from kept bins only',
        # ---- acceleration ----
        'predictor':                'Acceleration (signed, cm/s^2) = np.gradient(binned speed, BINSIZE): '
                                    'central difference of the BIN_AGG_METHOD speed of adjacent '
                                    'BINSIZE time bins, on the gap-free grid before bins are dropped',
        'ACC_BIN_WIDTH':            f'{ACC_BIN_WIDTH} cm/s^2, bins centred on 0 (k = floor(a/w + 0.5))',
        # ---- mobility ----
        'MIN_SPEED_CMS':            f'{MIN_SPEED_CMS} (time bins below are not fitted; drawn gray)',
        'DROP_DUPLICATE_LFP':       DROP_DUPLICATE_LFP,
        'NCS_FILE_LIST_CSV':        NCS_FILE_LIST_CSV,
        'duplicate_signature':      'SHA-1 of ADBitVolts + record timestamp/n_valid/samples, '
                                    'per recording folder; first in natural name order kept '
                                    '(Make_NcsFileList.py)',
        'rel_power_denominator':    'ACG theta epochs only (all speeds), samples near clipping excluded',
        # ---- acquisition ----
        'NATIVE_FS':                NATIVE_FS,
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
        # ---- theta-power columns of the parquet (PowerdB / PowerRel not used by v5's analysis) ----
        'DB_BASELINE_SPEED_CMS':    DB_BASELINE_SPEED_CMS,
        'REL_POWER_BAND':           REL_POWER_BAND,
        'REL_POWER_FILTER_ORDER':   REL_POWER_FILTER_ORDER,
        # ---- tracking ----
        'tracking_csv_columns':     'A=time_us, D=x_cm, E=y_cm',
        'POS_JUMP_THRESH_CMS':      POS_JUMP_THRESH_CMS,
        'POS_SMOOTH_SIGMA_SMP':     POS_SMOOTH_SIGMA_SMP,
        # ---- statistics: Dunn et al. 2022 Fig. 3 method (as ThetaVsSpeed_v12) ----
        'analysis':                 'per .ncs file: OLS of the acceleration-bin medians on the bins\' median '
                                    'acceleration (scipy linregress); no mixed model, no speed-controlled model',
        'DUNN_MEASURES':            [m[0] for m in DUNN_MEASURES],
        'PowerAbsdB':               '10*log10(Power), dB re 1 uV^2',
        'epochs_in_fit':            f'speed >= {MIN_SPEED_CMS} cm/s and signed acceleration within the file\'s '
                                    f'{DUNN_ACC_PCTILES} percentiles of its moving epochs\' acceleration',
        'DUNN_ACC_PCTILES':         DUNN_ACC_PCTILES,
        'DUNN_MIN_FIT_BINS':        DUNN_MIN_FIT_BINS,
        'DUNN_ALPHA':               f'{DUNN_ALPHA} / k, k = fitted files of the recording (per measure)',
        'DUNN_WHISKER_PCTILES':     DUNN_WHISKER_PCTILES,
        'summary':                  'beta1 mean +/- SD (Dunn); FileSlopes: one-sample t, Wilcoxon, '
                                    'LMM beta1 ~ 1 + (1 | Recording) (slopes scaled to unit SD for the fit)',
        'percent_denominator':      'fitted files (not-fitted files excluded)',
        'all_files_significant':    'sessions (recording folders) whose fitted files all have p < DUNN_ALPHA / k; '
                                    'denominator = all analysed sessions',
        'acc_decel_split':          'percentile cut on the signed acceleration first, then Acc (a >= ACC_BIN_WIDTH/2) '
                                    'and Decel (a < -ACC_BIN_WIDTH/2) epochs analysed separately, predictor |a|, '
                                    '0 bin in neither -> OUTPUT_DIR/Acc, OUTPUT_DIR/Decel (.csv tables)',
        # ---- plots ----
        'ANIMAL_COLORS':            ANIMAL_COLORS,
        'DUNN_LINE_COLORS':         DUNN_LINE_COLORS,
        'DUNN_SIG_OUTLINE_W':       DUNN_SIG_OUTLINE_W,
        'DUNN_ALL_YLIM_PCTILE':     DUNN_ALL_YLIM_PCTILE,
        'DUNN_ALL_XLIM_PCTILE':     DUNN_ALL_XLIM_PCTILE,
        'figure_dpi':               '150 per-file, 200 summaries, 250 DunnFig3_AllFiles',
    }
    meta_dir.mkdir(parents=True, exist_ok=True)
    out_path = meta_dir / 'run_metadata.csv'
    pd.DataFrame({'parameter': list(meta.keys()),
                  'value':     [str(v) for v in meta.values()]}).to_csv(out_path, index=False)
    print(f'Saved run metadata -> {out_path}')

    # this script, the ACG script that gave the theta epochs and the LFP preprocessing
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

    # ACG theta-epoch bins only; the dB baseline below is computed from them
    df = process_root_directory(ROOT_DIR)
    df["Mobile"] = df["Speed"] >= MIN_SPEED_CMS
    df = add_normalized_power(df)
    df.to_parquet(OUTPUT_PARQUET, index=False)
    print(f'Saved {len(df)} rows -> {OUTPUT_PARQUET}')
    print(f'  {(~df["Mobile"]).mean():.1%} of time bins are < {MIN_SPEED_CMS:g} cm/s '
          f'(excluded from the fits)')
    save_baseline_coverage(df)

    acc = df.loc[df["Mobile"], "Acceleration"]
    print(f'  Acceleration (mobile time bins): 5th/50th/95th percentile = '
          f'{acc.quantile(0.05):.1f} / {acc.median():.1f} / {acc.quantile(0.95):.1f} {ACC_UNIT}')

    if df["Session"].nunique() > 0:
        # Dunn et al. Fig. 3 per-file OLS: all epochs -> OUTPUT_DIR, Acc / Decel -> OUTPUT_DIR/Acc, /Decel
        run_dunn_analyses(df, OUTPUT_DIR, plot_files=True, source=OUTPUT_PARQUET)
    else:
        print('No sessions processed successfully -- skipping acceleration vs. theta statistics.')
