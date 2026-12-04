"""
Autocorrelogram (ACG) "theta continuity" analysis for Neuralynx .ncs LFP data.

Implements the peak-range oscillation-quantification method of:
    Dunn et al. 2022, Nature Communications 13:6997
    "A common neural code for social and solitary foraging behaviour..." (ferret theta paper)
    https://www.nature.com/articles/s41467-022-33507-2
    Method described in Supplementary Methods / Supplementary Figure 5 (peak-range
    measurement), used to produce Figure 4 (theta persists during immobility).
    Original MATLAB: quantify_xcorr_epochs.m / create_sine_ref_xcorrs.m
    https://github.com/slsdunn/theta-paper-code

Algorithm summary (Supplementary Fig. 5):
  1. Take a short (default 1 s) LFP epoch and compute its autocorrelogram,
     normalised so the zero-lag value is 1.
  2. Build a bank of reference sinusoids spanning a frequency range, and
     compute the (identically normalised) autocorrelogram of each.
  3. Find the reference sinusoid whose autocorrelogram has the smallest
     (normalised) Euclidean distance to the data epoch's autocorrelogram --
     its frequency is the epoch's frequency estimate.
  4. Using windows defined by the *matched reference sinusoid's* first side
     peak and its flanking troughs, find the corresponding peak/troughs in
     the *data* autocorrelogram. "Peak range" = peak height - mean trough
     height, normalised by the matched sinusoid's own peak range (peak range
     shrinks with frequency for a pure sinusoid -- Supp. Fig. 5h -- so this
     normalisation removes that frequency dependence).
  Peak range close to 1 => a clean, sinusoidal (theta-like) oscillation;
  close to 0 => a flat/non-oscillatory autocorrelogram.

Theta-epoch acceptance (broadband fitting): the reference bank spans a broad
1-20 Hz (ACG_REF_BANK, 0.1 Hz steps), every epoch is matched against all of
it, and an epoch is accepted as a theta epoch only if the frequency of its
closest-matching (ED_min) reference sinusoid lies in 3-7 Hz (ACG_FREQ_RANGE).
There is no threshold on the ED_min value itself.

LFP cleaning (clean_lfp): the whole trace is filtered before epoching, with
the noise reduction of LFP_Speed_Spectrogram_ScalingCorrected.py (after
SpeedSpectrogram_v2.m): timestamp-anchored .ncs loading -> resample to 1 kHz
-> mains notch -> wavelet denoising (only if APPLY_WAVELET_DENOISE; off by default,
since it leaves <20 Hz unchanged) -> linear detrend -> outlier fill, then the
100 Hz low-pass. The epoch-wise delta/theta (only if REJECT_DELTATHETA_EPOCHS)
and peak-to-peak MAD rejection still run on the cleaned epochs.

ACG input (v10): the reference-sinusoid matching runs on a separate copy of the
cleaned trace, zero-phase band-passed to ACG_BANDPASS_HZ (1-20 Hz, the span of
the reference bank), and each epoch's mean is subtracted before its
autocorrelogram (ACG_DEMEAN_EPOCHS). Slow drift/offset inside a 1 s epoch
otherwise adds a broad hump to the autocorrelogram that pulls the ED_min match
toward low frequencies. Epoch rejection is unchanged (cleaned, 100 Hz
low-passed trace), so the same epochs reach the matching step as in v9.

ADC saturation (v11): the amplifier clips the signal at +/-InputRange, read from
each file's own .ncs header (-InputRange, in uV; 1500 or 1000 depending on the
recording). Clipped samples are stored flat at the rail (+/-ADMaxValue counts).
They are detected on the raw, repaired native-rate trace, before any filtering,
and every epoch that contains at least one clipped sample is rejected
(REJECT_SATURATED_EPOCHS), right after the record-integrity check and before the
delta/theta and MAD rejection. Each clipped run is first widened by
SATURATION_MARGIN_S (0.2 s) on both sides, because filtering spreads the clip
edges, so an epoch is also rejected if it lies within 0.2 s of clipping.

Mobility epochs (v11, 29 Nov 2026): a 1 s epoch is 'moving' only if EVERY
tracking frame in it is above SPEED_THRESH_CMS (4 cm/s). Previously the epoch
median was used, so a moving epoch could hold up to half its frames at or below
4 cm/s. Immobile epochs are unchanged (median <= 4 cm/s); mixed epochs (median
above 4 cm/s, some frames at or below it) are dropped from both groups. The
moving speed colorbar now starts at 4 cm/s.

This script is fully self-contained: it reads Neuralynx .ncs files directly
(no dependency on FOOOF.py) and recursively processes every .ncs file found
under a single ROOT_DIR (see Configuration below).

Arena / session-type segregation: every .ncs file is tagged with the arena
type (Circle / Linear / Open) and session type (e.g. Linear 0/90/180/270) of
the session folder it sits in -- the same folder as that session's .ntt files,
parsed exactly as ArenaSessionType_StatsComparison_v8.py parses the .ntt
session paths. After the whole-dataset run, the full pipeline is re-run on
each arena's epochs (FIGURE_DIR\\ArenaType\\<arena>\\) and each session type's
epochs (FIGURE_DIR\\SessionType\\<arena>\\<session type>\\), and the non-theta
rejection prevalence (overall / immobility / mobility epochs, and the
immobility-vs-mobility split of the rejected epochs) is compared statistically
across arena types and across each arena's session types (see
compare_rejection_prevalence).

Animal-controlled arena types: not every animal was recorded in every arena,
so the arena-type comparison mixes arena and animal differences. Each entry of
ANIMAL_CONTROLLED_COMPARISONS repeats the arena-type analysis (pipeline per
arena + non-theta prevalence comparison) using only the animals recorded in
all of its arenas, under FIGURE_DIR\\AnimalControlledArenaType\\<A>_vs_<B>\\:
    Circle vs Open : Fa8477, Fa5834
    Linear vs Open : Fa1059, Fa23BD
"""

import os
import re
import textwrap
from itertools import combinations
import numpy as np
import pandas as pd
import pywt
from numpy.lib.stride_tricks import sliding_window_view
from scipy import signal
from scipy.signal import find_peaks, savgol_filter
from scipy.ndimage import gaussian_filter1d
from scipy.stats import (pearsonr, spearmanr, chi2_contingency, fisher_exact,
                         kruskal, mannwhitneyu)

import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator, NullFormatter

import warnings
warnings.filterwarnings("ignore", category=FutureWarning)

# ---- Timestamp-anchored .ncs loading ----
# ncs_repair.py corrects the partial-record and sample-loss timing error in the
# raw .ncs files (see its header). It sits in this script's folder; the absolute
# path also finds it when running cell-by-cell from another working directory.
import sys
NCS_REPAIR_DIR = r'C:\Runita\NMR\Mole-Rat_PlaceCell\Codes\Theta\Codes\ncsDropCorr'
if NCS_REPAIR_DIR not in sys.path:
    sys.path.insert(0, NCS_REPAIR_DIR)
from ncs_repair import load_repaired_uv, record_lengths, find_runs
from NcsFileList_Utils import listed_ncs_files
import PlotLayout_Utils as plu    # shared y-range of the animal-controlled plots, % labels on bars

#!Remove Noise!
#!Use noise profile on reference tetrode to detect noise epochs.
# %% ==================== Per-animal colours ======================================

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


def matches_animal(label, animal_ids):
    """True if animal `label` is one of `animal_ids`, matched on the ID as in
    animal_color (so e.g. 'FA1059' matches 'Fa1059')."""
    label = str(label).upper()
    return any(animal_id[2:].upper() in label for animal_id in animal_ids)


def ordered_animals(labels):
    """Unique animal labels in ANIMAL_COLORS order (unknown labels last, sorted)."""
    labels = list(pd.unique(pd.Series(labels).dropna()))
    known = [a for a in ANIMAL_COLORS if a in labels]
    return known + sorted(a for a in labels if a not in known)


# Thin dark outline for markers, so the light Pastel1 colours stay visible on white.
MARKER_EDGE = dict(markeredgecolor='0.25', markeredgewidth=0.5)


# %% ==================== Configuration ===========================================

# Root directory to search recursively for .ncs files. Every .ncs found
# anywhere under this tree (in any subfolder) is processed.
ROOT_DIR = r'X:\NMR_group_data\Runita\Analysis\Thesis\Corr_Data_SpkQltyFilt\SpikeQualityFilt\SpikeQualityFilt_v1_PlaceCellData\PC_True_SiSkaggsAdptBin_Final'

# .ncs files to analyse: the list made once by Make_NcsFileList.py for
# ROOT_DIR (copied LFP files left out -- only the first of each set of copies,
# e.g. CSC1 of CSC1 = CSC4). None: every .ncs under ROOT_DIR, copies included.
NCS_FILE_LIST_CSV = r'X:\NMR_group_data\Runita\Analysis\Thesis\Corr_Data_SpkQltyFilt\SpikeQualityFilt\SpikeQualityFilt_v1_PlaceCellData\PC_True_SiSkaggsAdptBin_Final\NcsFileList\Ncs_files_to_analyse.csv'

# Where results/figures are written (default: alongside ROOT_DIR).
OUTPUT_DIR = os.path.join(ROOT_DIR,'Results' , 'ACG' , 'ACG_theta_continuity_Fin_MobCorr')
FIGURE_DIR = os.path.join(OUTPUT_DIR,'figures')
# Run metadata (all settings, data/script paths) + a copy of this script
# are written here -- see save_run_metadata.
META_DIR = os.path.join(OUTPUT_DIR, 'meta')

# ---- Acquisition ----
NATIVE_FS = 32000  # native Neuralynx .ncs sampling rate (Hz)
# V per ADC count is read from each file's own header (-ADBitVolts, see
# read_ncs_adbitvolts): it follows the recording's InputRange, which differs
# between animals (1500 uV -> 4.58e-8 V, 1000 uV -> 3.05e-8 V), so a single
# hard-coded constant would scale animals' power differently.
# Simulated .ncs files (Simulate_LFP_FaSimul.py) have an empty header and were
# written with this scale, so it is used only when a header has no -ADBitVolts.
ADBITVOLTS_NO_HEADER = 0.000003051757812500000169

# Neuralynx .ncs record format (512 int16 samples per record, 16 kB header skipped)
ncs_dtype = np.dtype([
    ('timestamp'  , '<u8'),
    ('sc_number'  , '<u4'),
    ('cell_number', '<u4'),
    ('params'     , '<u4'),
    ('samples'    , '<i2', (512,)),
])

# ---- Record integrity ----
# Each .ncs record has 512 sample slots, but only its first NumValidSamples
# ('params' field) hold data. During acquisition hiccups Neuralynx writes
# runs of short records (1-10 valid samples, timestamps ~0.1-3 ms apart).
# load_ncs (ncs_repair.py) keeps only the valid samples: treating all 512 slots
# as data pads every short record with ~500 junk samples, which shows up as a
# 62.5 Hz (= 32000 Hz / 512) pulse train in the LFP and stretches the trace out
# of register with the tracking clock. Each sample is placed by its own record's
# timestamp on a uniform grid and missing samples are interpolated, so epochs
# with short records are usable.
REJECT_PARTIAL_RECORD_EPOCHS = True  # True: also drop every epoch containing a short record

# ---- ADC saturation (v11) ----
# The clipping level is each file's own -InputRange header value (uV), never a
# fixed number: it is 1500 uV for some recordings (high slow drift) and 1000 uV
# for others. InputRange corresponds to 32768 counts, and clipped samples are
# stored at ADMaxValue = 32767 counts (999.97 uV for InputRange 1000). A sample
# counts as clipped if |value| >= InputRange - SATURATION_TOL_STEPS ADC steps
# (one step = ADBitVolts); 1.5 steps flags exactly the +/-32767 rail and is
# safe against floating-point rounding.
REJECT_SATURATED_EPOCHS = True   # True: drop every epoch containing a clipped sample
SATURATION_TOL_STEPS    = 1.5    # ADC steps below +/-InputRange that still count as clipped
# Each clipped run is widened by this much on both sides before epochs are
# rejected, since filtering spreads the sharp clip edges into neighbouring samples.
SATURATION_MARGIN_S     = 0.2    # s, either side of each clipped run

# ---- 50 Hz line-noise cleaning (European mains) ----
LINE_HARMONICS = [50.0, 100.0, 150.0, 200.0]  # harmonics below Nyquist (FS_ACG/2 = 500 Hz)
NOTCH_Q        = 30.0

# ---- Low-pass filtering ----
# The raw .ncs trace is broadband (acquired 1-500 Hz). Restrict the signal
# used for ACG/reference-sinusoid matching to <100 Hz so high-frequency
# content (well above the 3-7 Hz theta band of interest) can't distort the
# autocorrelogram shape.
LOWPASS_CUTOFF_HZ = 100.0  # Hz
LOWPASS_ORDER = 4          # Butterworth order (zero-phase via filtfilt)

# ---- ACG input: band-pass + per-epoch mean removal (v10) ----
# Applied only to the copy of the trace used for reference-sinusoid matching
# (see process_ncs_for_acg); epoch rejection still uses the cleaned trace above.
# The band matches ACG_REF_BANK, so nothing the bank can match is removed.
ACG_BANDPASS_HZ    = (1.0, 20.0)  # Hz; zero-phase Butterworth band-pass on the whole trace
ACG_BANDPASS_ORDER = 4            # Butterworth order (second-order sections, sosfiltfilt)
ACG_DEMEAN_EPOCHS  = True         # subtract each epoch's mean before its autocorrelogram

# ---- Noise reduction (from LFP_Speed_Spectrogram_ScalingCorrected.py) ----
# Applied to the whole trace after the notch, before the low-pass (see clean_lfp).
# Sample-based windows have the same duration as SpeedSpectrogram_v2.m's at 250 Hz,
# so the outlier and smoothing windows assume FS_ACG = 1000 Hz.
# Wavelet denoising only shrinks the detail levels (31-500 Hz at 1 kHz, level 4); the
# 0-31 Hz approximation passes unchanged. Measured on 4 sessions (one per animal,
# first 10 min): it keeps 100.00% of 1-12 Hz power and >=99.95% of 12-20 Hz power, so
# it does not clean the <20 Hz range the ACG matching uses. Off: True restores v11.
APPLY_WAVELET_DENOISE = False
WAVELET_NAME     = 'sym4'         # wdenoise default
WAVELET_LEVEL    = 4              # wdenoise(x, 4)
OUTLIER_WINDOW   = 400            # 0.4 s: filloutliers(x, 'linear', 'movmedian', 100) at 250 Hz
OUTLIER_THRESH   = 3.0            # local scaled MADs (filloutliers default)
# medfilt1(x, 5) + smoothdata(x, 'sgolay', 15). Off, as in the spectrogram code: measured
# on 3 sessions, they leave ~1% of 30-60 Hz power and ~0% of 60-90 Hz power (theta: ~98%).
APPLY_SMOOTHING  = False
MEDFILT_KERNEL   = 21             # 5 samples at 250 Hz
SGOLAY_WINDOW    = 61             # 15 samples at 250 Hz
SGOLAY_POLY      = 2              # smoothdata 'sgolay' default

# ---- Artifact rejection (epoch-wise peak-to-peak, robust MAD outlier) ----
MAD_THRESH = 5.0

# ---- Delta/theta epoch filter (epoch-wise Welch PSD band-power comparison) ----
# An epoch is rejected if its delta-band power exceeds its theta-band power --
# noisy epochs are often dominated by low-frequency artifact that would
# otherwise pass through amplitude-based (MAD) rejection as slow theta.
# False: the filter is skipped, and the MAD artifact threshold is then computed
# from every epoch that passed the record-integrity and saturation checks.
REJECT_DELTATHETA_EPOCHS = True  # True: drop epochs with delta power > theta power
DELTA_BAND = (1.0, 3.0)  # Hz
THETA_BAND = (3.0, 7.0)  # Hz -- matches ACG_FREQ_RANGE

# ---- Velocity / running-speed epoch gating ----
# Every .ncs file's session folder is expected to hold one tracking .csv with
# a UNIX timestamp (us, column A) on the same clock as the .ncs timestamps,
# plus x/y position in cm (columns D, E).
#
# Position is cleaned before speed is computed from it (see
# _smooth_tracking_position): frame-to-frame jumps implying a speed above
# POS_JUMP_THRESH_CMS are treated as tracking artifacts and linearly
# interpolated over, then the x/y traces are Gaussian-smoothed with sigma
# POS_SMOOTH_SIGMA_SMP (in samples). Matches the protocol in
# PlaceCellCharacterization_SpeedModv3.py.
POS_JUMP_THRESH_CMS  = 90.0   # frame-to-frame jumps implying a speed above this (cm/s) are tracking artifacts
POS_SMOOTH_SIGMA_SMP = 1.0    # Gaussian smoothing sigma (in samples) applied to x/y tracking position

# The original MATLAB (create_sine_ref_xcorrs.m) hardcodes its reference-sine
# time base at 1 kHz ( reft = 0:1/1000:(datsize-1)/1000 ), so data epochs must
# be resampled to this rate before autocorrelation for the frequency axis of
# the reference bank to correspond correctly to Hz.
FS_ACG = 1000.0                 # Hz -- resample rate for ACG analysis
EPOCH_SEC = 1.0                 # s  -- autocorrelogram epoch length (Supp. Fig. 5a)

# Reference sinusoid bank (Supp. Fig. 5b-h uses 4-14 Hz for rat/ferret theta).
# Theta-epoch acceptance: every epoch is matched against the whole broadband
# bank ACG_REF_BANK, and accepted as a theta epoch only if the frequency of
# its closest-matching (ED_min) reference sinusoid lies within ACG_FREQ_RANGE.
# Epochs matched to any other bank frequency are marked 'skipped' (and
# 'skipped_outofband') -- see quantify_xcorr_epochs.
ACG_FREQ_RANGE = (3.0, 7.0)     # Hz -- theta band: epochs accepted only if freq_est falls here
ACG_REF_BANK = (1.0, 20.0)      # Hz -- full span of the reference bank matched against. With
                                 # 1 s epochs, references below ~1.75 Hz have no side peak/trough
                                 # inside the epoch, so they have no peak-range windows: they still
                                 # take part in the ED_min match, but epochs matched to them get a
                                 # NaN peak range (they are rejected as non-theta anyway).
ACG_FREQ_RES = 0.1             # Hz -- step of the reference bank. Not given a specific
                                 # numeric value in the supplement; 0.1 Hz gives a fine
                                 # frequency estimate at a modest compute cost -- tighten
                                 # (e.g. 0.05) or loosen (e.g. 0.25) as needed.
ACG_PEAK_PROMINENCE = 0.05      # matches findMinMax(refxc, 0.05, 'fixed') in the original
# Frequency vs. peak-range plots show every matched epoch over the whole ACG_REF_BANK
# (theta band marked); centroids and example epochs use accepted theta epochs only.
FREQ_PLOT_BIN_HZ = 0.5          # Hz -- width of the frequency marginal-histogram bins
# Non-theta epochs on the speed-coloured scatters get one fixed dark colour per movement
# group instead of their speed colour. Moving: viridis' darkest shade (#440154) at 60%
# brightness. Immobile: magma's darkest shade is already black (#000004), so its darkest
# clearly coloured shade, magma(0.15) (#251255), at 60% brightness.
NONTHETA_COLORS = {'moving': '#290132', 'immobile': '#160B33'}
# On the pooled per-animal plot, non-theta epochs get the animal's Pastel1 colour with
# its RGB scaled by this factor (2x darker), dark but still distinguishable between animals.
NONTHETA_ANIMAL_DARKEN = 0.5

# Movement classification at SPEED_THRESH_CMS:
#   'moving'   : EVERY tracking frame in the epoch is above SPEED_THRESH_CMS
#                (epoch minimum speed > threshold), so no mobility epoch contains
#                any time spent at or below 4 cm/s;
#   'immobile' : epoch median speed at/below SPEED_THRESH_CMS (unchanged);
#   'other'    : median above the threshold but at least one frame at/below it --
#                mixed epochs, dropped from the analysis (neither mobility nor
#                immobility).
SPEED_THRESH_CMS = 4.0

# ---- Arena / session-type segregation ----
# Arena and session type of each .ncs file come from its folder path (the
# session folder it shares with that session's .ntt files), as in
# ArenaSessionType_StatsComparison_v8.py: the arena is whichever ARENA_TYPES
# name appears as a folder in the path, the session type is read from the
# name of the .ncs file's own folder, e.g.
#   Fa1059\Linear\Day10\3_180\CSC1.ncs  ->  arena 'Linear', session type '180'
ARENA_TYPES = ['Circle', 'Linear', 'Open']
# Session types within each arena, in plotting order.
ARENA_SESSION_TYPES = {
    'Open':   ['Cntrl', 'Rotate', 'Zero'],
    'Linear': ['0', '90', '180', '270'],
    'Circle': ['Stnd', 'NoRot', 'Rot'],
}
# The full pipeline re-run on each arena / session-type subset, plus the
# non-theta-prevalence comparison plots, are written under these folders.
ARENA_FIGURE_DIR   = os.path.join(FIGURE_DIR, 'ArenaType')
SESSION_FIGURE_DIR = os.path.join(FIGURE_DIR, 'SessionType')
STATS_ALPHA = 0.05   # significance level for the non-theta-prevalence tests

# Animal-controlled arena comparisons: {name: (animals, arenas)}. Each
# repeats the arena-type analysis on the given arenas using only the given
# animals, which were recorded in all of them; written under
# ANIMAL_CONTROLLED_FIGURE_DIR\<name>. Animals are matched on their ID
# (matches_animal).
ANIMAL_CONTROLLED_COMPARISONS = {
    'Circle_vs_Open': (['Fa8477', 'Fa5834'], ['Circle', 'Open']),
    'Linear_vs_Open': (['Fa1059', 'Fa23BD'], ['Linear', 'Open']),
}
ANIMAL_CONTROLLED_FIGURE_DIR = os.path.join(FIGURE_DIR, 'AnimalControlledArenaType')


# %% ==================== .ncs / tracking data import ==============================

def _read_ncs_header(fpath):
    """The 16 kB ASCII header of an .ncs file, as text."""
    with open(fpath, 'rb') as f:
        return f.read(16 * 1024).decode('latin-1')


def read_ncs_adbitvolts(fpath):
    """V per ADC count, from the '-ADBitVolts' line of the 16 kB .ncs header;
    ADBITVOLTS_NO_HEADER if the header has none (simulated files)."""
    m = re.search(r'-ADBitVolts\s+(\S+)', _read_ncs_header(fpath))
    if m is None:
        print(f'    No -ADBitVolts in {os.path.basename(fpath)} header -- '
              f'using {ADBITVOLTS_NO_HEADER:g} V/count')
        return ADBITVOLTS_NO_HEADER
    return float(m.group(1))


def read_ncs_input_range(fpath):
    """Amplifier input range (uV) from the '-InputRange' line of the .ncs header,
    i.e. the level at which the recorded signal clips. None if the header has no
    InputRange (simulated files), in which case no saturation check is possible."""
    m = re.search(r'^-InputRange[ \t]+(\S+)', _read_ncs_header(fpath), flags=re.MULTILINE)
    return float(m.group(1)) if m else None


def load_ncs(fpath):
    """Read a Neuralynx .ncs file onto a uniform, timestamp-anchored NATIVE_FS grid
    (ncs_repair.py): valid samples only, missing samples interpolated.

    Returns
    -------
    lfp     : ndarray  repaired trace in microvolts (uV)
    records : dict -- 'start_us' (UNIX timestamp of the first sample, same clock
              as the tracking .csv), per-record arrays 'start' (index of the
              record's first sample in `lfp`) and 'nvalid', and this file's
              header values 'ad_bit_volts' (V/count) and 'input_range_uv' (uV,
              None if absent).
    """
    ad_bit_volts = read_ncs_adbitvolts(fpath)
    lfp, start_us = load_repaired_uv(fpath, ad_bit_volts)
    data = np.memmap(fpath, dtype=ncs_dtype, mode='r', offset=16 * 1024)
    start = np.round((np.asarray(data['timestamp']).astype(np.int64) - start_us)
                     * NATIVE_FS / 1e6).astype(np.int64)
    records = {'start_us':       start_us,
               'start':          start,
               'nvalid':         record_lengths(data['params']),
               'ad_bit_volts':   ad_bit_volts,
               'input_range_uv': read_ncs_input_range(fpath)}
    return lfp, records


def saturated_samples(lfp_uv, input_range_uv, ad_bit_volts, tol_steps=SATURATION_TOL_STEPS):
    """Boolean mask of clipped samples of the raw, native-rate trace (uV): those
    within `tol_steps` ADC steps of +/-`input_range_uv`. All False if the file
    has no InputRange."""
    if input_range_uv is None:
        return np.zeros(len(lfp_uv), dtype=bool)
    rail_uv = input_range_uv - tol_steps * ad_bit_volts * 1e6
    return np.abs(lfp_uv) >= rail_uv


def native_sample_times_us(idx, records):
    """Absolute UNIX time (us) of native-rate sample index/indices `idx` of
    load_ncs's valid-sample trace."""
    return records['start_us'] + np.asarray(idx, dtype=np.int64) * 1e6 / NATIVE_FS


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
    """Remove a polynomial trend (default: linear) from the full LFP trace,
    to clear slow drift that a notch filter alone doesn't address."""
    return signal.detrend(np.asarray(x, dtype=np.float64), type=dtype) # type: ignore


def lowpass_filter(x, fs_hz, cutoff_hz, order=4):
    """Zero-phase Butterworth low-pass filter (filtfilt, so no phase distortion
    of the theta-band content the ACG matching cares about)."""
    nyq = fs_hz / 2.0
    b, a = signal.butter(order, cutoff_hz / nyq, btype='low')
    return signal.filtfilt(b, a, np.asarray(x, dtype=np.float64))


def bandpass_filter(x, fs_hz, band_hz=ACG_BANDPASS_HZ, order=ACG_BANDPASS_ORDER):
    """Zero-phase Butterworth band-pass (second-order sections + sosfiltfilt,
    which stays numerically stable at a 1 Hz edge with fs = 1 kHz)."""
    sos = signal.butter(order, band_hz, btype='bandpass', fs=fs_hz, output='sos')
    return signal.sosfiltfilt(sos, np.asarray(x, dtype=np.float64))


def denoise_wavelet(x):
    """Soft-threshold the sym4 detail coefficients, with the noise level estimated
    from the finest level. BayesShrink (Chang et al. 2000), standing in for wdenoise's
    default empirical Bayes threshold; a level with no signal above noise is zeroed."""
    coeffs = pywt.wavedec(x, WAVELET_NAME, level=WAVELET_LEVEL)
    noise_sigma = np.median(np.abs(coeffs[-1])) / 0.6745
    denoised = [coeffs[0]]
    for detail in coeffs[1:]:
        signal_var = max(np.mean(detail ** 2) - noise_sigma ** 2, 0)
        thresh = noise_sigma ** 2 / np.sqrt(signal_var) if signal_var > 0 else np.abs(detail).max()
        denoised.append(pywt.threshold(detail, thresh, 'soft'))
    return pywt.waverec(denoised, WAVELET_NAME)[:len(x)]


def fill_outliers(x, window=OUTLIER_WINDOW, thresh=OUTLIER_THRESH, chunk=20000):
    """MATLAB's filloutliers(x, 'linear', 'movmedian', window): a sample more than
    `thresh` scaled MADs from its moving median is replaced by linear interpolation.
    Windows are k/2 back and k/2 - 1 forward, shrinking at the ends.

    Returns the filled trace and the outlier mask."""
    n = len(x)
    n_before = window // 2
    n_after = window - n_before - 1
    med, mad = np.empty(n), np.empty(n)
    windows = sliding_window_view(x, window)
    for j in range(0, len(windows), chunk):
        block = windows[j:j + chunk]
        m = np.median(block, axis=1)
        med[j + n_before:j + n_before + len(block)] = m
        mad[j + n_before:j + n_before + len(block)] = np.median(np.abs(block - m[:, None]), axis=1)
    for k in [*range(n_before), *range(n - n_after, n)]:
        block = x[max(0, k - n_before):min(n, k + n_after + 1)]
        med[k] = np.median(block)
        mad[k] = np.median(np.abs(block - med[k]))
    is_outlier = np.abs(x - med) > thresh * 1.482602218505602 * mad

    filled = x.copy()
    filled[is_outlier] = np.interp(np.flatnonzero(is_outlier), np.flatnonzero(~is_outlier), x[~is_outlier])
    return filled, is_outlier


def clean_lfp(lfp, fs_acg):
    """Native-rate repaired trace (uV) -> fs_acg -> notch -> wavelet denoise (if
    APPLY_WAVELET_DENOISE) -> detrend -> outlier fill (-> median filter ->
    Savitzky-Golay, if APPLY_SMOOTHING) -> low-pass. Returns the cleaned trace and
    the fraction of samples outlier-filled."""
    lfp = signal.resample_poly(lfp, int(fs_acg), int(NATIVE_FS))
    lfp = notch_filter(lfp, fs_acg, LINE_HARMONICS, NOTCH_Q)
    if APPLY_WAVELET_DENOISE:
        lfp = denoise_wavelet(lfp)
    lfp = detrend_signal(lfp, dtype='linear')
    lfp, is_outlier = fill_outliers(lfp)
    if APPLY_SMOOTHING:
        lfp = signal.medfilt(lfp, MEDFILT_KERNEL)
        lfp = savgol_filter(lfp, SGOLAY_WINDOW, SGOLAY_POLY)
    lfp = lowpass_filter(lfp, fs_acg, LOWPASS_CUTOFF_HZ, LOWPASS_ORDER)
    return lfp, is_outlier.mean()


def _robust_high_outliers(x, thresh, ref_mask=None):
    """Boolean mask of samples that are high outliers by robust (MAD) z-score.

    If `ref_mask` is given, the median/MAD reference statistics are estimated
    from `x[ref_mask]` only, so epochs excluded upstream can't skew the
    robust threshold -- z-scores are still returned for every element of `x`.
    """
    x = np.asarray(x, dtype=np.float64)
    ref = x if ref_mask is None else x[np.asarray(ref_mask, dtype=bool)]
    if ref.size == 0:
        ref = x
    med = np.median(ref)
    mad = np.median(np.abs(ref - med))
    if mad == 0:
        mad = 1e-20
    robust_z = 0.6745 * (x - med) / mad
    return robust_z > thresh


def find_position_file(ncs_path):
    """Return the tracking .csv that lives alongside `ncs_path` (same folder).

    Every session folder holds exactly one tracking .csv shared by all its
    .ncs files. Returns None if none is found; more than one is present,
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


def _smooth_tracking_position(
    x_cm:            np.ndarray,
    y_cm:            np.ndarray,
    t_us:            np.ndarray,
    jump_thresh_cms: float = POS_JUMP_THRESH_CMS,
    sigma_samples:   float = POS_SMOOTH_SIGMA_SMP,
) -> tuple:
    """Clean and smooth the x/y tracking position before any downstream use.

    Iterative jump removal + Gaussian smoothing:
      1. Frame-to-frame steps between surviving ("good") samples that imply
         a speed above `jump_thresh_cms` are treated as tracking artifacts.
         This is re-tested against the shrinking good-sample set until no
         new artifacts are found, so runs of two or more consecutive bad
         frames (e.g. a tracker glitch that lingers for a few frames) are
         caught -- not just single-frame jumps relative to the immediately
         preceding raw sample.
      2. Artifact frames are filled by linear interpolation (in time) between
         the nearest surviving good samples, rather than held at the last
         good position -- holding would freeze position then "snap" back at
         the far edge of a dropout, itself implying an extra artificial
         speed spike right at the resumption point.
      3. The cleaned x/y traces are Gaussian-smoothed (`imgaussfilt` equivalent
         via `gaussian_filter1d`), sigma expressed in samples.
    """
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
        # Mark the later sample of each offending pair as bad and re-test
        # against the remaining good set next round.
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


def _instantaneous_speed(x_cm: np.ndarray, y_cm: np.ndarray, t_us: np.ndarray) -> np.ndarray:
    """Per-frame running speed (cm/s), padded to len(t_us) (repeats last value)."""
    dt_s = np.diff(t_us) * 1e-6
    with np.errstate(invalid='ignore', divide='ignore'):
        speed = np.hypot(np.diff(x_cm), np.diff(y_cm)) / dt_s
    speed[dt_s <= 0] = np.nan
    return np.append(speed, speed[-1])


def compute_velocity_from_position(csv_path):
    """Compute running speed (cm/s) from a tracking .csv.

    Column layout (positional): UNIX timestamp in us (col A) on the same
    clock as the .ncs LFP timestamps, x in cm (col D), y in cm (col E).

    Position is first cleaned with `_smooth_tracking_position` (iterative
    jump removal + Gaussian smoothing -- see that function's docstring),
    then speed is the frame-to-frame displacement of the cleaned trace
    divided by the actual elapsed time between samples (`_instantaneous_speed`).

    Returns
    -------
    time_us : ndarray   absolute UNIX timestamp of each tracking sample (us)
                        -- same clock as the .ncs LFP start timestamp, so
                        epochs can be aligned to speed without assuming a
                        shared t=0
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


def parse_metadata_from_path(rel_path):
    """Map a .ncs path (relative to ROOT_DIR) to (animal, date, session,
    tetrode, channel) metadata.

    EDIT THIS to match your folder/filename layout if it doesn't fit. Default
    heuristic:
      * tetrode/channel parsed from a Neuralynx-style 'CSC<t>ch<c>' token if present;
      * animal/date/session taken from the first three parent folders of the
        path (relative to ROOT_DIR);
      * anything unknown falls back to the filename stem or 'NA'.
    """
    import re
    fname = os.path.basename(rel_path)
    parts = os.path.normpath(rel_path).split(os.sep)

    m = re.search(r'CSC(\d+)(?:ch(\d+))?', fname, re.IGNORECASE)
    tetrode = m.group(1) if m else 'NA'
    channel = m.group(2) if (m and m.group(2)) else os.path.splitext(fname)[0]

    animal  = parts[0] if len(parts) >= 2 else 'NA'
    date    = parts[1] if len(parts) >= 3 else 'NA'
    session = parts[2] if len(parts) >= 4 else (parts[1] if len(parts) >= 3 else 'NA')
    return {'animal': animal, 'date': date, 'session': session,
            'tetrode': tetrode, 'channel': channel}


def extract_arena_type(session_path):
    """Return 'Open', 'Linear', or 'Circle' if one of those appears as a
    path component of `session_path`, else None.
    (Same as ArenaSessionType_StatsComparison_v8.extract_arena_type.)"""
    parts = re.split(r'[\\/]+', str(session_path))
    for part in parts:
        for arena in ARENA_TYPES:
            if part.strip().lower() == arena.lower():
                return arena
    return None


def extract_session_type(session_path, arena):
    """Return the session type named in the last folder of `session_path`
    (e.g. '1_Cntrl' -> 'Cntrl' for Open, '3_180' -> '180' for Linear,
    '2NoRot' -> 'NoRot' for Circle), or None if it can't be recognized.
    (Same as ArenaSessionType_StatsComparison_v8.extract_session_type.)"""
    if arena is None:
        return None
    label = re.split(r'[\\/]+', str(session_path).strip())[-1].strip().lower()

    if arena == 'Open':
        for t in ARENA_SESSION_TYPES['Open']:
            if t.lower() in label:
                return t
    elif arena == 'Linear':
        m = re.search(r'_(270|180|90|0)$', label)
        if m:
            return m.group(1)
    elif arena == 'Circle':
        # 'norot' must be tested before 'rot', which it contains.
        if 'norot' in label:
            return 'NoRot'
        if 'stnd' in label:
            return 'Stnd'
        if 'rot' in label:
            return 'Rot'
    return None


def _label(group):
    """Display label for plots: Linear session types are angles."""
    return f'{group}°' if str(group).isdigit() else str(group)


# %% ==================== Core ACG algorithm (translated from quantify_xcorr_epochs.m) =

def zero_crossings(x):
    """Fractional (linearly-interpolated) sample indices where `x` crosses zero.

    Equivalent to the MATLAB helper `zero_crossings` used by
    create_sine_ref_xcorrs.m to bound the peak/trough search windows.
    """
    x = np.asarray(x, dtype=np.float64)
    s = np.sign(x)
    s[s == 0] = 1.0
    idx = np.where(np.diff(s) != 0)[0]
    x1, x2 = x[idx], x[idx + 1]
    frac = -x1 / (x2 - x1)
    return idx + frac


def _find_extrema(x, prominence, kind='max'):
    """Local maxima/minima of `x` above a fixed prominence threshold.

    Equivalent to MATLAB's `findMinMax(x, thresh, 'fixed')`.
    """
    if kind == 'max':
        idx, _ = find_peaks(x, prominence=prominence)
    else:
        idx, _ = find_peaks(-np.asarray(x), prominence=prominence)
    return idx, np.asarray(x)[idx]


def create_sine_ref_xcorrs(ref_freqs, datsize, fs=FS_ACG, peak_prominence=ACG_PEAK_PROMINENCE):
    """Build the reference bank of sinusoid autocorrelograms and their
    peak/trough search windows.

    Python translation of create_sine_ref_xcorrs.m.

    Parameters
    ----------
    ref_freqs : 1D array of candidate frequencies (Hz)
    datsize   : int, number of samples in one data epoch
    fs        : sampling rate (Hz) used to synthesise the reference sinusoids
                -- must match the rate the real data epochs are sampled at.

    Returns
    -------
    refXC      : (2*datsize-1, n_freqs) normalised autocorrelogram of each reference sine
    refED      : (n_freqs,) L2 norm of each reference autocorrelogram (for normalising ED)
    refRange   : (n_freqs,) peak range of each reference sine's own autocorrelogram
    refP1range : (2, n_freqs) int, [lo, hi] sample-index window bracketing the first
                 side peak (used to search the *data* autocorrelogram's peak)
    refT1range : (2, n_freqs) int, window bracketing the trough before that peak
    refT2range : (2, n_freqs) int, window bracketing the trough after that peak

    References too slow to show a side peak and its flanking troughs within
    one epoch (below ~1.75 Hz for 1 s epochs) keep their refXC/refED, so they
    still take part in ED_min matching, but get refRange = NaN and windows of
    -1 -- quantify_xcorr_epochs leaves the peak range of epochs matched to
    them as NaN.
    """
    ref_freqs = np.asarray(ref_freqs, dtype=np.float64)
    n_freqs = ref_freqs.size
    reft = np.arange(datsize) / fs
    n_lags = 2 * datsize - 1
    center = datsize - 1   # zero-lag index (0-based) in the full autocorrelogram

    refXC = np.empty((n_lags, n_freqs))
    refRange = np.full(n_freqs, np.nan)
    refP1range = np.full((2, n_freqs), -1, dtype=int)
    refT1range = np.full((2, n_freqs), -1, dtype=int)
    refT2range = np.full((2, n_freqs), -1, dtype=int)

    for n, freq in enumerate(ref_freqs):
        refsig = np.sin(2 * np.pi * freq * reft)
        refxc_raw = signal.correlate(refsig, refsig, mode='full', method='auto')
        refxc = refxc_raw / np.max(refxc_raw)
        refXC[:, n] = refxc

        max_idx, max_val = _find_extrema(refxc, peak_prominence, kind='max')
        min_idx, min_val = _find_extrema(refxc, peak_prominence, kind='min')

        center_matches = np.where(max_idx == center)[0]
        center_row = int(center_matches[0]) if center_matches.size else \
            int(np.argmin(np.abs(max_idx - center)))
        if center_row + 1 >= len(max_idx):
            continue   # no side peak after the zero-lag peak within the epoch
        peak1_idx = max_idx[center_row + 1]
        peak1_val = max_val[center_row + 1]

        before = min_idx < peak1_idx
        after = min_idx > peak1_idx
        if not before.any() or not after.any():
            continue   # can't bracket troughs around the first side peak
        trough1_idx, trough1_val = min_idx[before][-1], min_val[before][-1]
        trough2_idx, trough2_val = min_idx[after][0], min_val[after][0]

        crossings = zero_crossings(refxc)
        belowt1 = crossings[crossings < trough1_idx]
        abovet2 = crossings[crossings > trough2_idx]
        abovep1 = crossings[crossings > peak1_idx]
        belowp1 = crossings[crossings < peak1_idx]
        if not (belowp1.size and abovep1.size and belowt1.size and abovet2.size):
            continue   # no bounding zero-crossings for the search windows

        refRange[n] = peak1_val - np.mean([trough1_val, trough2_val])
        refP1range[:, n] = [int(round(belowp1[-1])), int(round(abovep1[0]))]
        refT1range[:, n] = [int(round(belowt1[-1])), int(round(belowp1[-1]))]
        refT2range[:, n] = [int(round(abovep1[0])), int(round(abovet2[0]))]

    refED = np.linalg.norm(refXC, axis=0)
    return refXC, refED, refRange, refP1range, refT1range, refT2range


def quantify_xcorr_epochs(data_epochs, freq_range=ACG_FREQ_RANGE, freq_resolution=ACG_FREQ_RES,
                          fs=FS_ACG, peak_prominence=ACG_PEAK_PROMINENCE,
                          ref_bank=ACG_REF_BANK, demean=ACG_DEMEAN_EPOCHS):
    """Autocorrelogram peak-range quantification of oscillatory activity.

    Python translation of quantify_xcorr_epochs.m (Dunn et al. 2022).

    Parameters
    ----------
    data_epochs : (winlength, nepochs) array -- each column one LFP epoch,
                  sampled at `fs` Hz. NaNs are allowed (an epoch is skipped
                  if fewer than 2 finite samples remain).
    freq_range      : (fmin, fmax) Hz, theta band -- an epoch is accepted as a
                      theta epoch only if its freq_est (frequency of the
                      ED_min reference sinusoid) falls inside it; all other
                      epochs are marked 'skipped'
    freq_resolution : Hz step of the reference bank
    ref_bank        : (fmin, fmax) Hz span of the reference bank every epoch
                      is matched against -- broader than `freq_range`, so
                      epochs whose rhythm lies outside the theta band match
                      their own frequency instead of being clamped onto the
                      theta band edges
    fs              : sampling rate (Hz) of `data_epochs`
    demean          : subtract each epoch's mean before its autocorrelogram
                      (an epoch offset adds a triangular hump to the ACG)

    Returns
    -------
    XC     : (2*winlength-1, nepochs) normalised data autocorrelograms
    result : DataFrame, one row per epoch, columns:
             ED_min, freq, peak1, peak1_idx, trough1, trough1_idx,
             trough2, trough2_idx, peakrange, peakrangenorm, skipped,
             skipped_outofband
             ('skipped' covers too-short epochs and epochs whose freq_est
             falls outside `freq_range`; 'skipped_outofband' flags only the
             latter, so the non-theta rejection rate can be reported
             separately from too-short-epoch skips)
    """
    data_epochs = np.asarray(data_epochs, dtype=np.float64)
    winlength, nepochs = data_epochs.shape
    n_lags = 2 * winlength - 1

    ref_freqs = np.round(np.arange(ref_bank[0], ref_bank[1] + freq_resolution / 2,
                                   freq_resolution), 6)   # round so 0.1 Hz steps compare exactly
    refXC, refED, refRange, refP1range, refT1range, refT2range = create_sine_ref_xcorrs(
        ref_freqs, winlength, fs=fs, peak_prominence=peak_prominence)

    XC = np.full((n_lags, nepochs), np.nan)
    ED_min = np.full(nepochs, np.nan)
    freq_est = np.full(nepochs, np.nan)
    peak1 = np.full(nepochs, np.nan)
    peak1_idx = np.full(nepochs, np.nan)
    trough1 = np.full(nepochs, np.nan)
    trough1_idx = np.full(nepochs, np.nan)
    trough2 = np.full(nepochs, np.nan)
    trough2_idx = np.full(nepochs, np.nan)
    peakrange = np.full(nepochs, np.nan)
    peakrangenorm = np.full(nepochs, np.nan)
    skipped = np.zeros(nepochs, dtype=bool)
    skipped_outofband = np.zeros(nepochs, dtype=bool)

    for n in range(nepochs):
        col = data_epochs[:, n]
        dataepoch = col[~np.isnan(col)]

        if dataepoch.size <= 1:
            skipped[n] = True
            continue
        if demean:
            dataepoch = dataepoch - dataepoch.mean()

        xc_raw = signal.correlate(dataepoch, dataepoch, mode='full', method='auto')
        xc = xc_raw / np.max(xc_raw)
        XC[:xc.size, n] = xc
        xc_full = XC[:, n]   # NaN-padded to n_lags if the epoch was short

        # Euclidean distance (ignoring any NaN padding) between the data
        # epoch's autocorrelogram and every reference sinusoid autocorrelogram,
        # normalised by each reference's own norm.
        sq_diff = (refXC - xc_full[:, None]) ** 2
        ED = np.sqrt(np.nansum(sq_diff, axis=0))
        normED = ED / refED
        mi = int(np.nanargmin(normED))
        ED_min[n] = normED[mi]
        freq_est[n] = ref_freqs[mi]

        # theta-epoch acceptance: the ED_min sinusoid must lie in the theta band
        if not (freq_range[0] <= freq_est[n] <= freq_range[1]):
            skipped[n] = True
            skipped_outofband[n] = True

        # matched reference has no peak/trough windows (too slow to show a
        # side peak within one epoch) -> peak range stays NaN
        if not np.isfinite(refRange[mi]):
            continue

        p1_lo, p1_hi = refP1range[:, mi]
        seg = xc_full[p1_lo:p1_hi + 1]
        pk_local = np.nanargmax(seg)
        pk_idx = p1_lo + pk_local
        pk_val = xc_full[pk_idx]

        t1_lo, t1_hi = refT1range[:, mi]
        seg = xc_full[t1_lo:t1_hi + 1]
        t1_local = np.nanargmin(seg)
        t1_idx = t1_lo + t1_local
        t1_val = xc_full[t1_idx]

        t2_lo, t2_hi = refT2range[:, mi]
        seg = xc_full[t2_lo:t2_hi + 1]
        t2_local = np.nanargmin(seg)
        t2_idx = t2_lo + t2_local
        t2_val = xc_full[t2_idx]

        peak1[n], peak1_idx[n] = pk_val, pk_idx
        trough1[n], trough1_idx[n] = t1_val, t1_idx
        trough2[n], trough2_idx[n] = t2_val, t2_idx

        pr = pk_val - np.mean([t1_val, t2_val])
        peakrange[n] = pr
        peakrangenorm[n] = pr / refRange[mi]

    result = pd.DataFrame({
        'ED_min': ED_min,
        'freq': freq_est,
        'peak1': peak1, 'peak1_idx': peak1_idx,
        'trough1': trough1, 'trough1_idx': trough1_idx,
        'trough2': trough2, 'trough2_idx': trough2_idx,
        'peakrange': peakrange,
        'peakrangenorm': peakrangenorm,
        'skipped': skipped,
        'skipped_outofband': skipped_outofband,
    })
    return XC, result


# %% ==================== Epoching + movement labelling ============================

def build_epochs(lfp, nperseg):
    """Reshape a continuous trace into non-overlapping (n_total, nperseg) epochs."""
    n_total = len(lfp) // nperseg
    if n_total == 0:
        raise ValueError('Trace is shorter than one epoch.')
    epochs = lfp[:n_total * nperseg].reshape(n_total, nperseg)
    return epochs, n_total


def epoch_record_integrity(records, n_total, nperseg, fs_hz,
                           reject_partial=REJECT_PARTIAL_RECORD_EPOCHS):
    """True timing and record-integrity keep-mask of each (fs_hz) epoch.

    Epoch i's first/last samples are mapped back to the native-rate repaired
    trace and timed from its uniform grid (native_sample_times_us). If
    `reject_partial`, an epoch is rejected when any of its records is short
    (NumValidSamples < 512).

    Returns (t0_us, t1_us, keep, is_partial): epoch start time, end time (one
    sample after its last sample), and boolean per-epoch masks.
    """
    step = NATIVE_FS / fs_hz   # native samples per fs_hz sample
    i = np.arange(n_total)
    first = np.round(i * nperseg * step).astype(np.int64)
    last = np.round(((i + 1) * nperseg - 1) * step).astype(np.int64)
    t0_us = native_sample_times_us(first, records)
    t_last_us = native_sample_times_us(last, records)
    t1_us = t_last_us + 1e6 / fs_hz

    short_cum = np.concatenate(([0], np.cumsum(records['nvalid'] < 512)))
    r0 = np.searchsorted(records['start'], first, side='right') - 1
    r1 = np.searchsorted(records['start'], last, side='right') - 1
    is_partial = (short_cum[r1 + 1] - short_cum[r0]) > 0

    keep = ~is_partial if reject_partial else np.ones(n_total, dtype=bool)
    return t0_us, t1_us, keep, is_partial


def epoch_saturation(sat_native, n_total, nperseg, fs_hz, margin_s=SATURATION_MARGIN_S,
                     reject_saturated=REJECT_SATURATED_EPOCHS):
    """Keep-mask and clipped-sample count of each (fs_hz) epoch.

    `sat_native` is saturated_samples() of the native-rate trace. Each clipped
    run is widened by `margin_s` on both sides. Epoch i covers native samples
    first..last, mapped exactly as in epoch_record_integrity; it is rejected
    (if `reject_saturated`) when it overlaps any widened run.

    Returns (keep, n_clipped, near_clip): boolean keep-mask, native
    clipped-sample count per epoch, and whether the epoch overlaps a widened run
    (clipped itself or within `margin_s` of clipping).
    """
    step = NATIVE_FS / fs_hz
    i = np.arange(n_total)
    first = np.round(i * nperseg * step).astype(np.int64)
    last = np.minimum(np.round(((i + 1) * nperseg - 1) * step).astype(np.int64),
                      len(sat_native) - 1)
    sat_cum = np.concatenate(([0], np.cumsum(sat_native, dtype=np.int64)))
    n_clipped = sat_cum[last + 1] - sat_cum[first]

    # widened runs [run_lo, run_hi] (sorted by start); an epoch overlaps one if the
    # last run starting at or before its end reaches (running max of ends) its start
    run_starts, run_lengths = find_runs(sat_native)
    margin = int(round(margin_s * NATIVE_FS))
    near_clip = np.zeros(n_total, dtype=bool)
    if len(run_starts):
        run_lo = run_starts - margin
        run_hi_max = np.maximum.accumulate(run_starts + run_lengths - 1 + margin)
        j = np.searchsorted(run_lo, last, side='right') - 1
        near_clip = (j >= 0) & (run_hi_max[np.maximum(j, 0)] >= first)

    keep = ~near_clip if reject_saturated else np.ones(n_total, dtype=bool)
    return keep, n_clipped, near_clip


def reject_deltatheta_epochs(epochs, fs_hz, low_band=DELTA_BAND, theta_band=THETA_BAND):
    """Boolean keep-mask: per-epoch Welch PSD is used to reject epochs whose
    delta-band (`low_band`) power exceeds their theta-band (`theta_band`)
    power. Meant to run BEFORE reject_artifact_epochs -- see
    process_ncs_for_acg, which passes this mask on to reject_artifact_epochs
    as `ref_mask` so the MAD reference statistics aren't skewed by epochs
    already excluded here."""
    n_total, nperseg = epochs.shape
    win = signal.get_window('hann', nperseg)
    keep = np.ones(n_total, dtype=bool)
    for i in range(n_total):
        f, Pxx = signal.welch(epochs[i], fs=fs_hz, window=win, # type: ignore
                              nperseg=nperseg, noverlap=0, detrend='constant')
        df = f[1] - f[0]
        idx_low   = (f >= low_band[0])   & (f <= low_band[1])
        idx_theta = (f >= theta_band[0]) & (f <= theta_band[1])
        low_pow   = np.sum(Pxx[idx_low]) * df
        theta_pow = np.sum(Pxx[idx_theta]) * df
        keep[i] = low_pow <= theta_pow
    return keep


def reject_artifact_epochs(epochs, mad_thresh=MAD_THRESH, ref_mask=None):
    """Boolean keep-mask: epoch-wise peak-to-peak amplitude, robust (MAD)
    outlier rejection. If `ref_mask` is given (e.g. the mask returned by
    reject_deltatheta_epochs), the median/MAD reference statistics are
    computed only from epochs[ref_mask], so epochs already excluded upstream
    can't skew the robust threshold -- z-scores are still returned for every
    epoch."""
    p2p = epochs.max(axis=1) - epochs.min(axis=1)
    return ~_robust_high_outliers(p2p, mad_thresh, ref_mask=ref_mask)


def classify_epoch_movement(time_us, speed, epoch_t0_us, epoch_t1_us,
                            speed_thresh=SPEED_THRESH_CMS):
    """Per-epoch median and minimum running speed and movement label.

    Epoch i spans absolute UNIX time [epoch_t0_us[i], epoch_t1_us[i]) -- taken
    from the .ncs record timestamps (epoch_record_integrity), on the same
    UNIX clock as the tracking .csv, so epochs are aligned to actual
    recording time rather than an assumed shared t=0. Labels:
      'moving'   : every tracking frame in the epoch is above `speed_thresh`
                   (min speed > `speed_thresh`), so a mobility epoch never
                   contains any frame at/below the threshold;
      'immobile' : median speed <= `speed_thresh`;
      'other'    : median speed > `speed_thresh` but at least one frame
                   <= `speed_thresh` (mixed epoch), or speed undeterminable
                   (e.g. NaN from a zero/negative dt in the tracking data).
    'other' epochs are dropped downstream. An epoch with no tracking frame
    inside it takes the speed of the frame nearest its centre (median = min).
    """
    n_total = len(epoch_t0_us)
    med_speed = np.full(n_total, np.nan)
    min_speed = np.full(n_total, np.nan)
    for i in range(n_total):
        t0, t1 = epoch_t0_us[i], epoch_t1_us[i]
        in_epoch = (time_us >= t0) & (time_us < t1)
        if in_epoch.any() and np.isfinite(speed[in_epoch]).any():
            med_speed[i] = np.nanmedian(speed[in_epoch])
            min_speed[i] = np.nanmin(speed[in_epoch])
        elif not in_epoch.any():
            nearest = np.argmin(np.abs(time_us - (t0 + t1) / 2))
            med_speed[i] = min_speed[i] = speed[nearest]

    label = np.full(n_total, 'other', dtype=object)
    valid = ~np.isnan(med_speed)
    label[valid & (min_speed > speed_thresh)] = 'moving'
    label[valid & (med_speed <= speed_thresh)] = 'immobile'
    return med_speed, min_speed, label


# %% ==================== Per-file / root-directory processing =====================

def process_ncs_for_acg(fpath, freq_range=ACG_FREQ_RANGE, freq_resolution=ACG_FREQ_RES,
                        epoch_sec=EPOCH_SEC, fs_acg=FS_ACG, ref_bank=ACG_REF_BANK):
    """Load one .ncs file, resample/clean it, split it into epochs labelled by
    movement state, and compute the ACG peak-range quantification for every
    clean moving/immobile epoch.

    Non-theta epochs (ED_min sinusoid outside `freq_range`) are marked
    'skipped' by quantify_xcorr_epochs rather than dropped, so the resulting
    DataFrame's row count stays aligned with 'epoch_index'/'file'; filter on
    '~skipped' downstream as usual.

    Returns a DataFrame (one row per epoch) with the quantify_xcorr_epochs
    columns plus 'movement', 'median_speed_cms', 'min_speed_cms',
    'epoch_index' and 'epoch_start_us'. Mixed epochs (median speed above
    SPEED_THRESH_CMS but some frames at/below it) are dropped here.
    """
    lfp, records = load_ncs(fpath)
    # clipped samples are found on the raw native-rate trace, before any filtering
    sat_native = saturated_samples(lfp, records['input_range_uv'], records['ad_bit_volts'])
    lfp, outlier_frac = clean_lfp(lfp, fs_acg)
    print(f'    noise cleaning: {100 * outlier_frac:.2f}% samples outlier-filled')

    nperseg = int(round(fs_acg * epoch_sec))
    epochs, n_total = build_epochs(lfp, nperseg)
    # ACG input: band-passed copy, same epoch grid (rejection still uses `epochs`)
    acg_epochs, _ = build_epochs(bandpass_filter(lfp, fs_acg), nperseg)
    t0_us, t1_us, keep_records, is_partial = epoch_record_integrity(
        records, n_total, nperseg, fs_acg)
    if (~keep_records).any():
        print(f'    record integrity: {int((~keep_records).sum())}/{n_total} epochs rejected '
              f'({int(is_partial.sum())} with short records)')
    keep_sat, n_clipped, near_clip = epoch_saturation(sat_native, n_total, nperseg, fs_acg)
    if records['input_range_uv'] is None:
        print('    saturation: no -InputRange in header -- check skipped')
    else:
        is_sat = n_clipped > 0
        print(f'    saturation (InputRange {records["input_range_uv"]:g} uV): '
              f'{int(is_sat.sum())}/{n_total} epochs contain clipped samples, '
              f'{int((near_clip & ~is_sat).sum())} more within {SATURATION_MARGIN_S:g} s of '
              f'clipping; {int((near_clip & keep_records).sum())} of these not already '
              f'rejected for record integrity; {100 * sat_native.mean():.3f}% of samples clipped')
    keep_records = keep_records & keep_sat
    if REJECT_DELTATHETA_EPOCHS:
        keep_deltatheta = keep_records & reject_deltatheta_epochs(epochs, fs_acg)
        print(f'    delta/theta: {int((keep_records & ~keep_deltatheta).sum())}/'
              f'{int(keep_records.sum())} remaining epochs rejected (delta power > theta power)')
    else:
        keep_deltatheta = keep_records   # filter off (REJECT_DELTATHETA_EPOCHS = False)
    keep_artifact = keep_deltatheta & reject_artifact_epochs(
        epochs, ref_mask=keep_deltatheta)

    pos_path = find_position_file(fpath)
    if pos_path is None:
        raise ValueError('No tracking .csv found next to this file -- '
                          'movement labelling (moving/immobile) requires it.')
    time_us, speed = compute_velocity_from_position(pos_path)
    med_speed, min_speed, label = classify_epoch_movement(time_us, speed, t0_us, t1_us)
    n_mixed = int((keep_artifact & (label == 'other') & (med_speed > SPEED_THRESH_CMS)).sum())
    print(f'    movement: {n_mixed}/{int(keep_artifact.sum())} remaining epochs dropped '
          f'(median > {SPEED_THRESH_CMS:g} cm/s but some frames <= {SPEED_THRESH_CMS:g} cm/s)')

    keep = keep_artifact & np.isin(label, ['moving', 'immobile'])
    if not keep.any():
        raise ValueError('No clean moving/immobile epochs after artifact rejection.')

    data_epochs = acg_epochs[keep].T   # (nperseg, n_kept), matches quantify_xcorr_epochs layout
    _XC, result = quantify_xcorr_epochs(data_epochs, freq_range, freq_resolution,
                                        fs=fs_acg, peak_prominence=ACG_PEAK_PROMINENCE,
                                        ref_bank=ref_bank)
    result['movement'] = label[keep]
    result['median_speed_cms'] = med_speed[keep]
    result['min_speed_cms'] = min_speed[keep]
    result['epoch_index'] = np.where(keep)[0]
    result['epoch_start_us'] = t0_us[keep]
    result['input_range_uv'] = records['input_range_uv']
    # absolute path -- lets get_epoch_waveform() re-fetch this exact epoch's
    # raw waveform later (e.g. for plot_example_epoch), regardless of cwd
    result['file'] = os.path.abspath(fpath)
    return result


def get_epoch_waveform(fpath, epoch_index, epoch_sec=EPOCH_SEC, fs_acg=FS_ACG):
    """Re-derive the ACG input waveform (clean_lfp -> ACG_BANDPASS_HZ band-pass)
    of one specific epoch from its source .ncs file, for illustrative plotting
    (plot_example_epoch). `fpath` + `epoch_index` should come from the 'file' /
    'epoch_index' columns of a process_ncs_for_acg results row.
    """
    lfp, _ = load_ncs(fpath)
    lfp, _ = clean_lfp(lfp, fs_acg)
    lfp = bandpass_filter(lfp, fs_acg)
    nperseg = int(round(fs_acg * epoch_sec))
    epochs, _ = build_epochs(lfp, nperseg)
    return epochs[int(epoch_index)]


def process_root_directory(root_dir):
    """Run process_ncs_for_acg on every .ncs file to analyse under `root_dir`
    (NCS_FILE_LIST_CSV; None: every .ncs found recursively), and concatenate
    the per-epoch results, tagging each row with path-derived metadata
    (parse_metadata_from_path)."""
    if NCS_FILE_LIST_CSV:
        ncs_files = listed_ncs_files(NCS_FILE_LIST_CSV, under=root_dir)
    else:
        ncs_files = []
        for root, _dirs, files in os.walk(root_dir):
            for fname in files:
                if fname.endswith('.ncs'):
                    ncs_files.append(os.path.join(root, fname))
        print(f'Found {len(ncs_files)} .ncs files under {root_dir}')

    all_results = []
    for fpath in ncs_files:
        rel = os.path.relpath(fpath, root_dir)
        try:
            res = process_ncs_for_acg(fpath)
            meta = parse_metadata_from_path(rel)
            for k, v in meta.items():
                res[k] = v
            # arena / session type of the session folder this .ncs shares
            # with that session's .ntt files
            session_folder = os.path.dirname(rel)
            arena = extract_arena_type(session_folder)
            res['session_folder'] = session_folder
            res['arena_type'] = arena
            res['session_type'] = extract_session_type(session_folder, arena)
            n_moving = int((res['movement'] == 'moving').sum())
            n_immobile = int((res['movement'] == 'immobile').sum())
            n_outofband = int(res['skipped_outofband'].sum())
            pct_outofband = 100 * n_outofband / len(res) if len(res) else 0.0
            print(f'  OK: {rel}  [{arena or "?"} / {res["session_type"].iloc[0] or "?"}; '
                  f'{len(res)} epochs kept: '
                  f'{n_moving} moving, {n_immobile} immobile; '
                  f'freq_est outside {ACG_FREQ_RANGE} (non-theta) rejected {n_outofband} '
                  f'({pct_outofband:.1f}%)]')
            all_results.append(res)
        except Exception as e:
            print(f'  SKIP: {rel} -- {e}')

    print(f'-> {len(all_results)} files processed\n')
    if not all_results:
        raise ValueError(f'No files processed successfully under {root_dir}')
    return pd.concat(all_results, ignore_index=True)


# %% ==================== Aggregation / plotting ====================================

def summarize_peak_range(df, group_cols=('animal', 'channel', 'movement')):
    """Median, IQR and n per group -- for depth-profile / summary plots
    (style of Fig. 4 and Supp. Fig. 6a-b)."""
    group_cols = list(group_cols)
    return (df[~df['skipped']]
            .groupby(group_cols)['peakrangenorm']
            .agg(median='median',
                 q25=lambda x: x.quantile(0.25),
                 q75=lambda x: x.quantile(0.75),
                 n='count')
            .reset_index())


# Ranges the matched-sinusoid frequency estimate ('freq' column, i.e.
# freq_est in quantify_xcorr_epochs) is bucketed into for
# compute_freq_range_counts -- inclusive [lo, hi] on both ends, matching the
# 0.1 Hz step of the reference bank (ACG_FREQ_RES) so no freq_est value can
# fall between two ranges.
FREQ_HIST_BIN_EDGES = [(3.0, 3.9), (4.0, 4.9), (5.0, 5.9), (6.0, 7.0)]


def compute_freq_range_counts(df, bin_edges=FREQ_HIST_BIN_EDGES):
    """Count of (non-skipped) epochs whose matched-sinusoid freq_est falls in
    each [lo, hi] range of `bin_edges`, clubbing all epochs together
    (all animals/channels/movement states)."""
    freq = df.loc[~df['skipped'], 'freq']
    labels = [f'{lo:g}-{hi:g}' for lo, hi in bin_edges]
    counts = [int(((freq >= lo) & (freq <= hi)).sum()) for lo, hi in bin_edges]
    return pd.DataFrame({'freq_range': labels, 'count': counts})


def _mean_count_per_recording(sub, bin_edges):
    """Per-bin epoch count histogrammed separately for each recording
    ('file' column) in `sub`, then averaged across those recordings.

    Normalises for animals/groups having different numbers of recordings
    (files) contributing epochs -- a plain pooled histogram would otherwise
    just track how many recordings/epochs went into each group rather than
    the underlying freq_est distribution. Returns (mean_counts, n_recordings).
    """
    files = sub['file'].unique()
    if len(files) == 0:
        return np.zeros(len(bin_edges) - 1), 0
    per_file_counts = np.array([
        np.histogram(sub.loc[sub['file'] == f, 'freq'], bins=bin_edges)[0]
        for f in files
    ])
    return per_file_counts.mean(axis=0), len(files)


def _band_label():
    return f'{ACG_FREQ_RANGE[0]:g}-{ACG_FREQ_RANGE[1]:g} Hz'


def _add_rejection_footer(ax, scope):
    """Footer below `ax`'s x-axis label, over every epoch in `scope`: the
    percentage rejected as non-theta, i.e. whose ED_min sinusoid (matched over
    the full ACG_REF_BANK) fell outside ACG_FREQ_RANGE ('skipped_outofband').
    Anchored to the bottom of the x-axis label (not a fixed axes fraction), so
    it can never overlap it whatever the figure size; kept by
    savefig(bbox_inches='tight') whether or not `ax` was passed in."""
    n_total = len(scope)
    n_outofband = int(scope['skipped_outofband'].sum())
    pct_outofband = 100 * n_outofband / n_total if n_total else 0.0
    ax.annotate(f'Rejected as non-theta (ED_min sinusoid outside {_band_label()}): '
                f'{pct_outofband:.1f}% ({n_outofband}/{n_total} epochs)',
                xy=(0.5, 0.0), xycoords=ax.xaxis.label, xytext=(0, -4),
                textcoords='offset points', ha='center', va='top', fontsize=8,
                color='0.2', annotation_clip=False)


def plot_freq_est_histogram(df, animal=None, bins=30, ax=None, figsize=(5, 4)):
    """Line-histogram of matched-sinusoid freq_est ('freq' column) for
    accepted (non-skipped) epochs, plotted as the mean epoch count per
    recording (see _mean_count_per_recording) rather than the pooled
    absolute count, so groups with more recordings don't just read higher.

    If `animal` is given, restricted to that animal's epochs; otherwise
    clubbed across all animals/channels/movement states.

    Returns (fig, ax, freq series).
    """
    scope = df if animal is None else df[df['animal'] == animal]
    accepted = scope.loc[~scope['skipped'], ['file', 'freq']]
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    if accepted.empty:
        ax.set_title('No accepted epochs')
        return fig, ax, accepted['freq']

    bin_edges = np.linspace(accepted['freq'].min(), accepted['freq'].max(), bins + 1)
    centers = (bin_edges[:-1] + bin_edges[1:]) / 2
    mean_counts, n_files = _mean_count_per_recording(accepted, bin_edges)
    color = animal_color(animal, default='#4C72B0') if animal else '#4C72B0'
    ax.plot(centers, mean_counts, marker='o', markersize=3, linewidth=1.2, color=color,
            **MARKER_EDGE)
    ax.set_xlabel('Matched sinusoid frequency estimate, freq_est (Hz)')
    ax.set_ylabel('Mean epoch count per recording')
    # counts on a second line: on one line the title is wider than the axes and
    # can touch the top y tick label
    title = f'freq_est of accepted epochs\n(n={len(accepted)} epochs, {n_files} recordings)'
    ax.set_title(f'{animal}: {title}' if animal else title)
    _add_rejection_footer(ax, scope)
    fig.tight_layout()
    return fig, ax, accepted['freq']


def plot_freq_est_histogram_overlay(df, bins=30, ax=None, figsize=(6, 4)):
    """Line-overlay version of plot_freq_est_histogram: one line per animal
    (mean epoch count per recording, see _mean_count_per_recording), all
    drawn on shared bins/axes so animals' freq_est distributions can be
    compared directly regardless of how many recordings each contributed.
    Restricted to accepted (non-skipped) epochs.

    Returns (fig, ax).
    """
    accepted = df.loc[~df['skipped'], ['animal', 'file', 'freq']]
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    if accepted.empty:
        ax.set_title('No accepted epochs')
        return fig, ax

    bin_edges = np.linspace(accepted['freq'].min(), accepted['freq'].max(), bins + 1)
    centers = (bin_edges[:-1] + bin_edges[1:]) / 2

    for animal_label in ordered_animals(accepted['animal']):
        sub = accepted[accepted['animal'] == animal_label]
        mean_counts, n_files = _mean_count_per_recording(sub, bin_edges)
        ax.plot(centers, mean_counts, marker='o', markersize=3, linewidth=1.2,
               color=animal_color(animal_label), **MARKER_EDGE,
               label=f'{animal_label} (n={len(sub)} epochs, {n_files} rec)')

    ax.set_xlabel('Matched sinusoid frequency estimate, freq_est (Hz)')
    ax.set_ylabel('Mean epoch count per recording')
    ax.set_title('freq_est of accepted epochs, by animal')
    # outside the axes, so the legend can't cover any animal's line
    ax.legend(loc='upper left', bbox_to_anchor=(1.01, 1.0), fontsize=7, frameon=False)
    _add_rejection_footer(ax, df)
    fig.tight_layout()
    return fig, ax


def plot_rejected_freq_histogram(df, animal=None, bins=30, ax=None, figsize=(5, 4)):
    """Line-histogram of matched-sinusoid freq_est ('freq' column) for
    epochs rejected as non-theta (ED_min sinusoid outside ACG_FREQ_RANGE,
    'skipped_outofband'), plotted as the mean epoch count per recording (see
    _mean_count_per_recording) rather than the pooled absolute count, so
    groups with more recordings don't just read higher.

    If `animal` is given, restricted to that animal's epochs; otherwise
    clubbed across all animals/channels/movement states.

    Returns (fig, ax, rejected_freq series).
    """
    scope = df if animal is None else df[df['animal'] == animal]
    rejected = scope.loc[scope['skipped_outofband'], ['file', 'freq']]
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    if rejected.empty:
        ax.set_title(f'No epochs matched outside {_band_label()}')
        return fig, ax, rejected['freq']

    bin_edges = np.linspace(rejected['freq'].min(), rejected['freq'].max(), bins + 1)
    centers = (bin_edges[:-1] + bin_edges[1:]) / 2
    mean_counts, n_files = _mean_count_per_recording(rejected, bin_edges)
    color = animal_color(animal, default='#C44E52') if animal else '#C44E52'
    ax.plot(centers, mean_counts, marker='o', markersize=3, linewidth=1.2, color=color,
            **MARKER_EDGE)
    ax.set_xlabel('Matched sinusoid frequency estimate, freq_est (Hz)')
    ax.set_ylabel('Mean epoch count per recording')
    title = (f'freq_est of non-theta rejected epochs\n'
             f'(n={len(rejected)} epochs, {n_files} recordings)')
    ax.set_title(f'{animal}: {title}' if animal else title)
    fig.tight_layout()
    return fig, ax, rejected['freq']


def plot_rejected_freq_histogram_overlay(df, bins=30, ax=None, figsize=(6, 4)):
    """Line-overlay version of plot_rejected_freq_histogram: one line per
    animal (mean epoch count per recording, see _mean_count_per_recording),
    all drawn on shared bins/axes so animals' freq_est distributions can be
    compared directly regardless of how many recordings each contributed.
    Restricted to epochs rejected as non-theta ('skipped_outofband').

    Returns (fig, ax).
    """
    rejected = df.loc[df['skipped_outofband'], ['animal', 'file', 'freq']]
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    if rejected.empty:
        ax.set_title(f'No epochs matched outside {_band_label()}')
        return fig, ax

    bin_edges = np.linspace(rejected['freq'].min(), rejected['freq'].max(), bins + 1)
    centers = (bin_edges[:-1] + bin_edges[1:]) / 2

    for animal_label in ordered_animals(rejected['animal']):
        sub = rejected[rejected['animal'] == animal_label]
        mean_counts, n_files = _mean_count_per_recording(sub, bin_edges)
        ax.plot(centers, mean_counts, marker='o', markersize=3, linewidth=1.2,
               color=animal_color(animal_label), **MARKER_EDGE,
               label=f'{animal_label} (n={len(sub)} epochs, {n_files} rec)')

    ax.set_xlabel('Matched sinusoid frequency estimate, freq_est (Hz)')
    ax.set_ylabel('Mean epoch count per recording')
    ax.set_title('freq_est of non-theta rejected epochs, by animal')
    # outside the axes, so the legend can't cover any animal's line
    ax.legend(loc='upper left', bbox_to_anchor=(1.01, 1.0), fontsize=7, frameon=False)
    fig.tight_layout()
    return fig, ax


def plot_edmin_vs_peakrangenorm(df, animal=None, ax=None, figsize=(6, 5),
                                color=None, point_size=10, alpha=0.3):
    """Scatter of ED_min (fit-quality distance to the closest-matching
    reference sinusoid) vs. peakrangenorm (normalised autocorrelogram peak
    range), to test whether a poor sinusoid fit (high ED_min) predicts a low
    peak range.

    Deliberately NOT filtered on 'skipped', so every matched epoch (theta and
    non-theta) is shown. Only epochs with no ED_min or peak range (too-short
    epochs, or epochs matched to a reference too slow to have peak-range
    windows) are excluded.

    Reports Pearson r and Spearman rho (each with a p-value) and overlays a
    linear least-squares fit line.

    `color` defaults to the animal's ANIMAL_COLORS entry (or '#4C72B0' when
    pooled across animals / the animal ID is unknown).

    Returns (fig, ax, stats_dict) where stats_dict has keys 'pearson_r',
    'pearson_p', 'spearman_r', 'spearman_p', 'n'.
    """
    if color is None:
        color = animal_color(animal, default='#4C72B0') if animal else '#4C72B0'
    scope = df if animal is None else df[df['animal'] == animal]
    sub = scope.dropna(subset=['ED_min', 'peakrangenorm'])

    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    if len(sub) < 2:
        ax.set_title('Not enough epochs for correlation')
        return fig, ax, {'pearson_r': np.nan, 'pearson_p': np.nan,
                         'spearman_r': np.nan, 'spearman_p': np.nan, 'n': len(sub)}

    x = sub['ED_min'].to_numpy()
    y = sub['peakrangenorm'].to_numpy()

    r_p, p_p = pearsonr(x, y)
    r_s, p_s = spearmanr(x, y)

    # alpha on the fill only, so the thin dark outline stays visible
    ax.scatter(x, y, s=point_size, facecolor=to_rgba(color, alpha),
               edgecolor=MARKER_EDGE['markeredgecolor'], linewidth=0.3, zorder=2)

    slope, intercept = np.polyfit(x, y, 1)
    x_line = np.array([x.min(), x.max()])
    ax.plot(x_line, slope * x_line + intercept, color='black', linewidth=1.5, zorder=4,
            label='linear fit')

    ax.set_xlabel('ED_min (distance to closest-matching reference sinusoid)')
    ax.set_ylabel('Autocorr. peak range (norm.)')
    title = 'ED_min vs. normalised peak range'
    ax.set_title(f'{animal}: {title}' if animal else title)
    # legend and stats box to the right of the axes, so neither covers any epoch
    ax.legend(loc='upper left', bbox_to_anchor=(1.01, 1.0), fontsize=7, frameon=False)

    stats_text = (f'Pearson r = {r_p:.3f}\n(p = {p_p:.2e})\n'
                 f'Spearman rho = {r_s:.3f}\n(p = {p_s:.2e})\n'
                 f'n = {len(sub)}')
    ax.text(1.03, 0.0, stats_text, transform=ax.transAxes, ha='left', va='bottom',
           fontsize=8, color='0.1', clip_on=False,
           bbox=dict(boxstyle='round', facecolor='white', alpha=0.8, edgecolor='0.7'))

    fig.tight_layout()
    return fig, ax, {'pearson_r': r_p, 'pearson_p': p_p,
                     'spearman_r': r_s, 'spearman_p': p_s, 'n': len(sub)}


def plot_moving_vs_immobile(df, animal, ax=None, channel_order=None):
    """Split violin of normalised peak range, moving vs immobile, per channel
    (style of Dunn et al. Fig. 4 / Supp. Fig. 6a-b)."""
    sub = df[(df['animal'] == animal) & (~df['skipped'])]
    ax = ax or plt.gca()
    sns.violinplot(data=sub, x='channel', y='peakrangenorm', hue='movement',
                   order=channel_order, split=True, ax=ax, cut=0,
                   palette={'moving': '#E67E22', 'immobile': '#7F8C8D'})
    ax.set_ylabel('Autocorr. peak range (norm.)')
    ax.set_xlabel('Channel')
    ax.set_title(animal)
    # outside the axes, so the legend can't cover a violin
    if ax.get_legend() is not None:
        sns.move_legend(ax, 'upper left', bbox_to_anchor=(1.01, 1.0), frameon=False)
    return ax


# %% ==================== Figure 4 -style plots (Dunn et al. 2022) =================
#
# Reproduces the panel layout of Fig. 4c-h: for each movement condition, an
# example epoch (raw trace + autocorrelogram with the matched reference
# sinusoid overlaid and the peak-range measurement marked in green), plus a
# frequency-vs-peak-range scatter (coloured by running speed, with marginal
# count histograms) marking the moving/immobile group centroids as green
# diamonds.

def compute_group_centroids(df, group_col='movement', freq_col='freq',
                            peakrange_col='peakrangenorm'):
    """Mean frequency and mean normalised peak range per movement group --
    the centroid diamond markers in Dunn et al. Fig. 4e/h."""
    clean = df[~df['skipped']]
    out = (clean.groupby(group_col)[[freq_col, peakrange_col]]
                .mean()
                .rename(columns={freq_col: 'freq_centroid',
                                 peakrange_col: 'peakrangenorm_centroid'}))
    out['n'] = clean.groupby(group_col).size()
    return out.reset_index()


def pick_example_epoch(df, movement, animal=None):
    """Pick the epoch (row) within one movement group whose (freq,
    peakrangenorm) sits closest to that group's own centroid -- a
    representative example epoch for plot_example_epoch / plot_figure4_style.
    """
    sub = df[~df['skipped']]
    if animal is not None:
        sub = sub[sub['animal'] == animal]
    sub = sub[sub['movement'] == movement]
    if sub.empty:
        raise ValueError(f"No '{movement}' epochs available"
                         f"{f' for animal {animal}' if animal else ''}.")
    c_freq, c_pr = sub['freq'].mean(), sub['peakrangenorm'].mean()
    d2 = (sub['freq'] - c_freq) ** 2 + (sub['peakrangenorm'] - c_pr) ** 2
    return sub.loc[d2.idxmin()]


def plot_example_epoch(row, epoch_waveform, ax_trace=None, ax_acg=None,
                       fs=FS_ACG, color='tab:blue'):
    """One example-epoch panel pair: raw trace (top) + autocorrelogram with
    the matched reference sinusoid overlaid and the peak-range measurement
    marked in green (bottom) -- style of Dunn et al. Fig. 4c/d/f/g.

    `row` : Series from a quantify_xcorr_epochs / process_ncs_for_acg results
            DataFrame (needs 'freq', 'peak1', 'peak1_idx', 'trough1',
            'trough2', and optionally 'median_speed_cms').
    `epoch_waveform` : the raw (fs-Hz) LFP epoch `row` was computed from,
            e.g. from get_epoch_waveform(row['file'], row['epoch_index']).
    """
    if ax_trace is None:
        _fig, (ax_trace, ax_acg) = plt.subplots(2, 1, figsize=(3, 3))

    winlength = len(epoch_waveform)
    t = np.arange(winlength) / fs
    ax_trace.plot(t, epoch_waveform, color=color, linewidth=1)
    ax_trace.set_xlim(0, winlength / fs)
    ax_trace.axis('off')
    if 'median_speed_cms' in row and np.isfinite(row['median_speed_cms']):
        # above the axes, not inside them, so the label never sits on the trace
        ax_trace.text(0.02, 1.02, f"{row['median_speed_cms']:.1f} cm s$^{{-1}}$",
                      transform=ax_trace.transAxes, color=color, fontsize=9,
                      va='bottom', clip_on=False)

    if ax_acg is None:
        return ax_trace, None

    acg_input = epoch_waveform - epoch_waveform.mean() if ACG_DEMEAN_EPOCHS else epoch_waveform
    xc_raw = signal.correlate(acg_input, acg_input, mode='full', method='auto')
    xc = xc_raw / np.max(xc_raw)
    lags_s = (np.arange(len(xc)) - (winlength - 1)) / fs

    refXC, *_ = create_sine_ref_xcorrs(np.array([row['freq']]), winlength, fs=fs)
    ax_acg.plot(lags_s, refXC[:, 0], color='0.7', linewidth=1.5, label='matched sinusoid')
    ax_acg.plot(lags_s, xc, color='black', linewidth=1, label='data')

    peak_lag = lags_s[int(row['peak1_idx'])]
    trough_mean = np.mean([row['trough1'], row['trough2']])
    ax_acg.plot([peak_lag, peak_lag], [trough_mean, row['peak1']],
               color='limegreen', linewidth=2, zorder=5)
    ax_acg.scatter([peak_lag], [row['peak1']], color='limegreen', s=15, zorder=6)

    ax_acg.axhline(0, color='0.85', linewidth=0.5, zorder=0)
    ax_acg.set_xlim(0, winlength / fs)
    ax_acg.set_ylim(-1, 1)
    ax_acg.set_xlabel('Time (s)')
    ax_acg.set_ylabel('r')
    return ax_trace, ax_acg


def _matched_epochs(df, theta_only=True):
    """Epochs shown on the frequency vs. peak-range plots: every epoch matched to
    a reference sinusoid anywhere in ACG_REF_BANK (theta and non-theta), i.e. all
    but too-short epochs. Epochs matched below ~1.75 Hz have no peak range (see
    create_sine_ref_xcorrs) and can't be drawn.

    `theta_only=True` keeps only the accepted theta epochs (ED_min sinusoid in
    ACG_FREQ_RANGE) -- display-only theta-range figures; nothing else changes."""
    matched = ~df['skipped'] if theta_only else (~df['skipped'] | df['skipped_outofband'])
    return df[matched & np.isfinite(df['peakrangenorm'])]


def _freq_plot_bins(theta_only=False):
    """Frequency marginal-histogram bin edges spanning the whole ACG_REF_BANK
    (or only ACG_FREQ_RANGE with `theta_only`)."""
    lo, hi = ACG_FREQ_RANGE if theta_only else ACG_REF_BANK
    return np.arange(lo, hi + FREQ_PLOT_BIN_HZ / 2, FREQ_PLOT_BIN_HZ)


THETA_ONLY_SUFFIX = f'_theta{ACG_FREQ_RANGE[0]:g}-{ACG_FREQ_RANGE[1]:g}Hz'


def _theta_display_note():
    """Footer line marking a display-only theta-range figure."""
    return (f'Display only: accepted theta epochs ({_band_label()}) shown; '
            f'non-theta epochs omitted from the plot')


def _darken(color, factor):
    """`color` with its RGB channels scaled by `factor` (0-1)."""
    return tuple(factor * np.array(to_rgba(color)[:3]))


def _mark_theta_band(ax_main, ax_top, theta_only=False):
    """Dashed lines at the ACG_FREQ_RANGE edges, x-axis over the whole ACG_REF_BANK.
    With `theta_only`, the x-axis spans ACG_FREQ_RANGE alone and no lines are drawn."""
    if theta_only:
        ax_main.set_xlim(ACG_FREQ_RANGE)
        return
    for ax in (ax_main, ax_top):
        for edge in ACG_FREQ_RANGE:
            ax.axvline(edge, color='0.3', linestyle='--', linewidth=0.8, zorder=4)
    ax_main.set_xlim(ACG_REF_BANK)


def _tidy_log_ticks(ax, which='y', max_labels=3, edge_pts=0.0, labelsize=None):
    """Label only as many ticks of a log-scaled count axis as fit along it, so
    its tick labels never crowd or overlap: whole decades when the axis spans
    two or more, otherwise 1/2/5 x 10^n steps (left to matplotlib, a sub-decade
    axis labels its minor ticks too, which pile up). Labelled ticks are at least
    1.6 label heights apart (measured on the axes' size in the figure, so this
    must be called once the axes have their final position), at most
    `max_labels`, and none closer than `edge_pts` points to either end, so a
    label can't stick out past the axis into a neighbouring panel's labels.
    Minor ticks stay, unlabelled. The current limits are frozen, so call this
    once every bar is drawn."""
    fig = ax.figure
    axis = ax.yaxis if which == 'y' else ax.xaxis
    get_lim, set_lim = (ax.get_ylim, ax.set_ylim) if which == 'y' else (ax.get_xlim, ax.set_xlim)
    lo, hi = sorted(get_lim())
    lo = max(lo, np.finfo(float).tiny)
    hi = max(hi, lo * 1.0001)
    set_lim(lo, hi)

    pos = ax.get_position()
    length = 72 * (pos.height * fig.get_figheight() if which == 'y'
                   else pos.width * fig.get_figwidth())
    if labelsize is None:
        labelsize = FontProperties(size=plt.rcParams[f'{which}tick.labelsize']).get_size_in_points()
    min_gap = 1.6 * labelsize

    def at(t):  # position of tick value t along the axis, in points
        return (np.log10(t) - np.log10(lo)) / (np.log10(hi) - np.log10(lo)) * length

    exps = range(int(np.floor(np.log10(lo))) - 1, int(np.ceil(np.log10(hi))) + 1)
    fits = lambda t: edge_pts <= at(t) <= length - edge_pts  # noqa: E731
    # coarsest step that gives two ticks: decades, then 1/2/5, then 1-9 x 10^n
    # (an axis spanning well under a decade may hold no 1/2/5 value at all)
    for mants in ((1,), (1, 2, 5), tuple(range(1, 10))):
        ticks = [m * 10.0 ** e for e in exps for m in mants if fits(m * 10.0 ** e)]
        if len(ticks) >= 2:
            break
    if len(ticks) > max_labels:
        idx = np.unique(np.linspace(0, len(ticks) - 1, max_labels).round().astype(int))
        ticks = [ticks[i] for i in idx]
    keep = []
    for t in sorted(ticks, reverse=True):  # largest first: the top count is kept
        if not keep or at(keep[-1]) - at(t) >= min_gap:
            keep.append(t)
    if keep:
        axis.set_major_locator(FixedLocator(sorted(keep)))
        # every chosen tick gets a label: LogFormatterSciNotation blanks 2x / 5x
        # ticks whenever the axis spans more than one decade
        axis.set_major_formatter(FuncFormatter(_log_tick_label))
    axis.set_minor_formatter(NullFormatter())


def _log_tick_label(value, _pos=None):
    """'10^n' or 'm x 10^n' mathtext label for a 1/2/5 x 10^n tick value."""
    if value <= 0:
        return ''
    exp = int(np.floor(np.log10(value) + 1e-9))
    mant = int(round(value / 10.0 ** exp))
    return f'$10^{{{exp}}}$' if mant == 1 else f'${mant}\\times10^{{{exp}}}$'


def _count_axis_on_top(ax_right):
    """Move the right marginal histogram's count axis (ticks, tick labels and
    'Count' label) to its top edge, into the empty corner beside the top
    histogram. Along the bottom, its first tick label ran into the scatter's last
    frequency tick label, and the axis is too narrow for horizontal labels, so
    they are drawn vertically."""
    ax_right.xaxis.set_ticks_position('top')
    ax_right.xaxis.set_label_position('top')
    ax_right.tick_params(axis='x', which='both', labelrotation=90, labelsize=8)


def _rejection_note(scope):
    """One-line non-theta rejection summary over every epoch in `scope`."""
    n_rejected = int(scope['skipped_outofband'].sum())
    pct_rejected = 100 * n_rejected / len(scope) if len(scope) else 0.0
    return (f'Non-theta (outside {_band_label()}): {pct_rejected:.1f}% '
            f'rejected ({n_rejected}/{len(scope)})')


def _legend_and_notes_below(fig, center_axes, below_axes, handles, labels, notes=None,
                            ncol=2, fontsize=7, notes_fontsize=7, gap=0.01):
    """Legend (`handles`/`labels`) and optional `notes` text placed under the
    plots instead of over the data: the legend's top sits `gap` (figure
    fraction) below the lowest tick label / axis label of `below_axes`,
    horizontally centred on the span of `center_axes`, and `notes` goes below
    the legend. Positions are measured from the drawn figure, so call this
    after all axes/colorbars exist. Figure-level artists, so they are kept by
    savefig(bbox_inches='tight') even when they fall below y=0.
    Returns the legend."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    to_fig = fig.transFigure.inverted()
    y_bottom = min(ax.get_tightbbox(renderer).y0 for ax in below_axes)
    y_top = to_fig.transform((0, y_bottom))[1] - gap
    x0 = min(ax.get_position().x0 for ax in center_axes)
    x1 = max(ax.get_position().x1 for ax in center_axes)
    xc = (x0 + x1) / 2

    leg = fig.legend(handles, labels, loc='upper center', bbox_to_anchor=(xc, y_top),
                     bbox_transform=fig.transFigure, ncol=ncol, frameon=False,
                     fontsize=fontsize)
    if notes:
        leg_bottom = to_fig.transform((0, leg.get_window_extent(renderer).y0))[1]
        fig.text(xc, leg_bottom - gap, notes, ha='center', va='top',
                 fontsize=notes_fontsize, color='0.2')
    return leg


def _draw_freq_peakrange_scatter(df, ax_main, ax_top, ax_right, animal=None,
                                 mode='both', speed_vmax=50.0, speed_vmin=SPEED_THRESH_CMS,
                                 moving_cmap='viridis',
                                 moving_alpha=0.5, immobile_speed_vmax=SPEED_THRESH_CMS,
                                 immobile_cmap='magma', immobile_alpha=1.0,
                                 immobile_edgecolor='#FFB3BA', immobile_edgewidth=0.8,
                                 moving_centroid_cmap_pos=0.8, immobile_centroid_color='#FF1493',
                                 n_bins=25, log_counts=True, theta_only=False):
    """Shared drawing routine for the Fig. 4e/h-style scatter: frequency vs.
    normalised autocorrelogram peak range. Immobile epochs are drawn in
    `immobile_cmap` (coloured by per-epoch running speed over
    0-`immobile_speed_vmax`, i.e. the immobile speed range) with a pastel-red
    outline; moving epochs are drawn in `moving_cmap` (coloured by per-epoch
    running speed over `speed_vmin`-`speed_vmax`, i.e. from the 4 cm/s mobility
    threshold up) at `moving_alpha` opacity, layered on
    top -- the two distinct colormaps keep the heavily-overlapping point
    clouds visually distinguishable. Marginal count histograms follow the
    same colouring (each bar coloured by its epochs' mean speed), and
    moving/immobile centroids are marked as diamonds in a bright colour
    (green from viridis for moving, at position `moving_centroid_cmap_pos`
    along the colormap; bright pink `immobile_centroid_color` for immobile).
    No legend or rejection annotation is drawn on `ax_main` -- callers put
    them below the figure with _legend_and_notes_below (handles from
    ax_main.get_legend_handles_labels(), text from _rejection_note). The scatter
    and histograms show every matched epoch over ACG_REF_BANK (_matched_epochs),
    with the theta band marked and non-theta points in NONTHETA_COLORS instead of
    their speed colour; the centroids use the accepted theta epochs only
    (compute_group_centroids).

    `mode` selects which group(s) are drawn: 'both' (default), 'moving', or
    'immobile'. Axes/bins are always scaled to the full (both-group)
    frequency/peak-range range regardless of `mode`, so single-group panels
    stay directly comparable to the merged one. Used by
    plot_freq_peakrange_summary(), plot_figure4_style(), and
    plot_freq_peakrange_by_movement().

    `theta_only=True` (display only): just the accepted theta epochs, with the
    frequency axis and histogram bins over ACG_FREQ_RANGE; non-theta points,
    bars and legend entries are left out. Centroids are unchanged (they already
    use accepted theta epochs only).

    Returns (sc_moving, sc_immobile, centroids) -- either scatter handle is
    None when that group isn't drawn (see `mode`); pass them to
    _add_speed_colorbars.
    """
    sub = _matched_epochs(df, theta_only=theta_only).copy()
    if animal is not None:
        sub = sub[sub['animal'] == animal]
    sub = sub[sub['movement'].isin(['moving', 'immobile'])]

    show_immobile = mode in ('both', 'immobile')
    show_moving = mode in ('both', 'moving')
    immobile = sub[sub['movement'] == 'immobile'] if show_immobile else sub.iloc[0:0]
    moving = sub[sub['movement'] == 'moving'] if show_moving else sub.iloc[0:0]
    # theta epochs are coloured by speed, non-theta epochs in NONTHETA_COLORS
    imm_theta = immobile[~immobile['skipped_outofband']]
    imm_non = immobile[immobile['skipped_outofband']]
    mov_theta = moving[~moving['skipped_outofband']]
    mov_non = moving[moving['skipped_outofband']]

    # immobile first (opaque by default) so the semi-transparent moving layer
    # sits visibly on top rather than being hidden underneath it
    sc_imm = None
    if show_immobile:
        imm_speed = np.clip(imm_theta['median_speed_cms'].to_numpy(), 0, immobile_speed_vmax)
        sc_imm = ax_main.scatter(imm_theta['freq'], imm_theta['peakrangenorm'], c=imm_speed,
                                 cmap=immobile_cmap, vmin=0, vmax=immobile_speed_vmax, s=16,
                                 edgecolor=immobile_edgecolor, linewidth=immobile_edgewidth,
                                 alpha=immobile_alpha, label='immobile', zorder=2)
        if not theta_only:
            ax_main.scatter(imm_non['freq'], imm_non['peakrangenorm'],
                            color=NONTHETA_COLORS['immobile'], s=16,
                            edgecolor=immobile_edgecolor, linewidth=immobile_edgewidth,
                            alpha=immobile_alpha, label='immobile, non-theta', zorder=2)
    sc = None
    if show_moving:
        speed = np.clip(mov_theta['median_speed_cms'].to_numpy(), speed_vmin, speed_vmax)
        sc = ax_main.scatter(mov_theta['freq'], mov_theta['peakrangenorm'], c=speed,
                             cmap=moving_cmap, vmin=speed_vmin, vmax=speed_vmax, s=14,
                             edgecolor='none', alpha=moving_alpha, label='moving', zorder=3)
        # opaque: at moving_alpha the dark colour reads as grey over white
        if not theta_only:
            ax_main.scatter(mov_non['freq'], mov_non['peakrangenorm'],
                            color=NONTHETA_COLORS['moving'], s=14, edgecolor='none',
                            label='moving, non-theta', zorder=3)

    centroids_all = compute_group_centroids(sub)
    shown = {g for g, show in (('moving', show_moving), ('immobile', show_immobile)) if show}
    centroids = centroids_all[centroids_all['movement'].isin(shown)]
    marker_labels = {'moving': f'moving centroid ({_band_label()})',
                     'immobile': f'immobile centroid ({_band_label()})'}
    # centroid diamonds: bright green from `moving_cmap` (viridis) for moving,
    # bright pink (`immobile_centroid_color`) for immobile
    marker_colors = {'moving': plt.get_cmap(moving_cmap)(moving_centroid_cmap_pos),
                     'immobile': immobile_centroid_color}
    for _, crow in centroids.iterrows():
        ax_main.scatter(crow['freq_centroid'], crow['peakrangenorm_centroid'],
                        marker='D', s=90, facecolor=marker_colors.get(crow['movement'], 'limegreen'),
                        edgecolor='black', linewidth=1, zorder=5,
                        label=marker_labels.get(crow['movement'], crow['movement']))
    ax_main.set_xlabel('Frequency (Hz)')
    ax_main.set_ylabel('Autocorr. peak range')
    ax_main.set_ylim(0, 1)

    moving_cmap_obj = plt.get_cmap(moving_cmap)
    immobile_cmap_obj = plt.get_cmap(immobile_cmap)

    def _speed_colored_counts(group, value_col, bin_edges, cmap_obj, vmax, vmin=0.0):
        """Per-bin epoch count of `group`, plus each bin's colour from the
        mean running speed of the epochs that fall in it (on the same
        vmin-vmax scale as the scatter)."""
        n = len(bin_edges) - 1
        idx = np.clip(np.digitize(group[value_col], bin_edges) - 1, 0, n - 1)
        counts = np.zeros(n)
        colors = np.zeros((n, 4))
        for b in range(n):
            m = idx == b
            counts[b] = m.sum()
            if m.any():
                mean_speed = np.clip(group.loc[m, 'median_speed_cms'].mean(), vmin, vmax)
                colors[b] = cmap_obj((mean_speed - vmin) / (vmax - vmin))
        return counts, colors

    def _movement_hist(bar, size_kw, value_col, bin_edges):
        """Overlaid marginal bars: theta epochs coloured by their mean speed per
        bin, then non-theta epochs in NONTHETA_COLORS on top. `bar` is ax.bar or
        ax.barh and `size_kw` its bar-size keyword ('width' / 'height')."""
        centers = (bin_edges[:-1] + bin_edges[1:]) / 2
        sizes = {size_kw: np.diff(bin_edges)}
        imm_counts, imm_colors = _speed_colored_counts(
            imm_theta, value_col, bin_edges, immobile_cmap_obj, immobile_speed_vmax)
        mov_counts, mov_colors = _speed_colored_counts(
            mov_theta, value_col, bin_edges, moving_cmap_obj, speed_vmax, speed_vmin)
        imm_non_counts, _ = _speed_colored_counts(
            imm_non, value_col, bin_edges, immobile_cmap_obj, immobile_speed_vmax)
        mov_non_counts, _ = _speed_colored_counts(
            mov_non, value_col, bin_edges, moving_cmap_obj, speed_vmax, speed_vmin)
        bar(centers, imm_counts, color=imm_colors, edgecolor=immobile_edgecolor,
            linewidth=immobile_edgewidth, alpha=immobile_alpha, zorder=2, **sizes)
        bar(centers, mov_counts, color=mov_colors, edgecolor='none',
            alpha=moving_alpha, zorder=3, **sizes)
        bar(centers, mov_non_counts, color=NONTHETA_COLORS['moving'], edgecolor='none',
            zorder=4, **sizes)
        bar(centers, imm_non_counts, color=NONTHETA_COLORS['immobile'],
            edgecolor=immobile_edgecolor, linewidth=immobile_edgewidth,
            alpha=immobile_alpha, zorder=5, **sizes)

    # bins always span the whole ACG_REF_BANK, so mode='moving' / 'immobile'
    # single-group panels stay axis-comparable with the merged one
    _movement_hist(ax_top.bar, 'width', 'freq', _freq_plot_bins(theta_only))
    ax_top.set_ylabel('Count')
    ax_top.tick_params(labelbottom=False)
    if log_counts:
        ax_top.set_yscale('log')

    _movement_hist(ax_right.barh, 'height', 'peakrangenorm', np.linspace(0, 1, n_bins))
    ax_right.set_xlabel('Count')
    ax_right.tick_params(labelleft=False)
    if log_counts:
        ax_right.set_xscale('log')

    _mark_theta_band(ax_main, ax_top, theta_only=theta_only)
    if log_counts:
        # edge_pts: the top histogram's lowest label stays clear of the
        # scatter's '1.0' label just below it; the right one's of the corner
        _tidy_log_ticks(ax_top, 'y', max_labels=3, edge_pts=10)
        _tidy_log_ticks(ax_right, 'x', max_labels=3, edge_pts=5, labelsize=8)
    _count_axis_on_top(ax_right)
    if animal:
        ax_top.set_title(animal)

    return sc, sc_imm, centroids


CBAR_WIDTH_RATIO = 0.22  # colorbar column width, relative to the scatter's 4 and the right histogram's 1


def _add_speed_colorbars(fig, cbar_slot, sc_moving, sc_immobile, label_fontsize=8):
    """Speed colorbar(s) in `cbar_slot` (the gridspec cell to the right of the
    right marginal histogram) for whichever of the moving (`sc_moving`) /
    immobile (`sc_immobile`) scatters were drawn, split vertically when both are
    present -- moving on top, immobile below. The colorbars have their own
    gridspec column instead of taking width from the right histogram, which left
    that histogram too narrow for its count tick labels. Labels are on two lines
    so each stays within its own (half-height) bar instead of running into the
    other bar's label.
    """
    mappables = [(sc, label) for sc, label in (
        (sc_moving, 'moving speed\n(cm s$^{-1}$)'),
        (sc_immobile, 'immobile speed\n(cm s$^{-1}$)')) if sc is not None]
    if not mappables:
        return []

    slots = cbar_slot.subgridspec(len(mappables), 1, hspace=0.12)
    cbars = []
    for i, (sc, label) in enumerate(mappables):
        cbar = fig.colorbar(sc, cax=fig.add_subplot(slots[i, 0]))
        vmin, vmax = sc.norm.vmin, sc.norm.vmax
        if vmin > 0:
            # label the bar's lower end (the 4 cm/s mobility threshold on the moving
            # bar), dropping auto ticks within 15% of the range so labels don't overlap
            near = 0.15 * (vmax - vmin)
            auto = MaxNLocator(nbins=5 if len(mappables) == 1 else 4).tick_values(vmin, vmax)
            cbar.set_ticks([vmin] + [t for t in auto if vmin + near <= t <= vmax])
        cbar.set_label(label, fontsize=label_fontsize)
        cbar.ax.tick_params(labelsize=label_fontsize + 1)
        cbars.append(cbar)
    return cbars


def plot_freq_peakrange_summary(df, animal=None, speed_vmax=50.0, moving_cmap='viridis',
                                moving_alpha=0.5, immobile_speed_vmax=SPEED_THRESH_CMS,
                                immobile_cmap='magma', immobile_alpha=1.0,
                                immobile_edgecolor='#FFB3BA', figsize=(5.5, 5),
                                theta_only=False):
    """Frequency vs. normalised autocorrelogram peak range. Immobile epochs
    are coloured by per-epoch running speed in `immobile_cmap` with a
    pastel-red outline; moving epochs are coloured by per-epoch running
    speed in `moving_cmap` at `moving_alpha` opacity, so the two
    heavily-overlapping point clouds stay distinguishable. Includes marginal
    count histograms, one speed colorbar per group, and moving/immobile
    centroid markers -- reproduces Dunn et al. Fig. 4e/h.

    Returns (fig, axes_dict, centroids_df).
    """
    fig = plt.figure(figsize=figsize)
    gs = fig.add_gridspec(2, 3, width_ratios=(4, 1, CBAR_WIDTH_RATIO), height_ratios=(1, 4),
                          wspace=0.05, hspace=0.05)
    ax_main = fig.add_subplot(gs[1, 0])
    ax_top = fig.add_subplot(gs[0, 0], sharex=ax_main)
    ax_right = fig.add_subplot(gs[1, 1], sharey=ax_main)

    sc, sc_imm, centroids = _draw_freq_peakrange_scatter(
        df, ax_main, ax_top, ax_right, animal=animal, speed_vmax=speed_vmax,
        moving_cmap=moving_cmap, moving_alpha=moving_alpha,
        immobile_speed_vmax=immobile_speed_vmax, immobile_cmap=immobile_cmap,
        immobile_alpha=immobile_alpha, immobile_edgecolor=immobile_edgecolor,
        theta_only=theta_only)

    _add_speed_colorbars(fig, gs[1, 2], sc, sc_imm)

    scope = df if animal is None else df[df['animal'] == animal]
    notes = _rejection_note(scope)
    if theta_only:
        notes = f'{_theta_display_note()}\n{notes}'
    _legend_and_notes_below(fig, [ax_main], [ax_main, ax_right],
                            *ax_main.get_legend_handles_labels(), notes=notes)

    return fig, {'main': ax_main, 'top': ax_top, 'right': ax_right}, centroids


def _draw_freq_peakrange_pooled(df, ax_main, ax_top, ax_right, animals, point_size=14,
                                alpha=1.0, n_bins=25, log_counts=True, theta_only=False):
    """Movement-pooled counterpart of _draw_freq_peakrange_scatter: frequency
    vs. normalised autocorrelogram peak range for every matched epoch over
    ACG_REF_BANK, with moving and immobile epochs combined and no speed
    colouring. Each animal in `animals` is drawn in its own ANIMAL_COLORS
    (Pastel1) colour, with a thin dark outline so the light colours stay visible
    on white, plus marginal count histograms and one centroid diamond per animal
    (accepted theta epochs only). Non-theta epochs (points and histograms) use the
    animal's colour darkened by NONTHETA_ANIMAL_DARKEN.

    Same epoch selection as _draw_freq_peakrange_scatter (_matched_epochs,
    movement in moving/immobile), so the pooled cloud is exactly the union of
    the two movement-segregated clouds. With several animals, the one with the
    most epochs is drawn first so smaller animals' points stay visible on top.
    Like _draw_freq_peakrange_scatter, no legend / rejection annotation is drawn
    on `ax_main` (see _legend_and_notes_below). `theta_only=True` (display only)
    draws just the accepted theta epochs over ACG_FREQ_RANGE.

    Returns centroids DataFrame (animal, freq_centroid, peakrangenorm_centroid, n).
    """
    scope = df[df['animal'].isin(animals)]
    sub = _matched_epochs(scope, theta_only=theta_only)
    sub = sub[sub['movement'].isin(['moving', 'immobile'])]
    if sub.empty:
        raise ValueError(f'No matched moving/immobile epochs for {", ".join(animals)}.')

    freq_bins = _freq_plot_bins(theta_only)
    pr_bins = np.linspace(0, 1, n_bins)
    edge = MARKER_EDGE['markeredgecolor']

    # theta epochs of every animal first, then non-theta epochs (the animal's colour
    # darkened by NONTHETA_ANIMAL_DARKEN) on top, so no animal's theta layer hides them
    draw_order = sorted(animals, key=lambda a: -int((sub['animal'] == a).sum()))
    for nontheta in ((False,) if theta_only else (False, True)):
        for animal_label in draw_order:
            a_sub = sub[(sub['animal'] == animal_label) & (sub['skipped_outofband'] == nontheta)]
            if a_sub.empty:
                continue
            color = animal_color(animal_label)
            if nontheta:
                color = _darken(color, NONTHETA_ANIMAL_DARKEN)
            color = to_rgba(color, alpha)
            label = f'{animal_label}{", non-theta" if nontheta else ""} (n={len(a_sub)})'
            ax_main.scatter(a_sub['freq'], a_sub['peakrangenorm'], s=point_size,
                            facecolor=color, edgecolor=edge, linewidth=0.3,
                            zorder=3 if nontheta else 2, label=label)
            ax_top.hist(a_sub['freq'], bins=freq_bins, histtype='stepfilled', log=log_counts,
                        facecolor=color, edgecolor=edge, linewidth=0.5)
            ax_right.hist(a_sub['peakrangenorm'], bins=pr_bins, histtype='stepfilled',
                          orientation='horizontal', log=log_counts,
                          facecolor=color, edgecolor=edge, linewidth=0.5)

    centroids = compute_group_centroids(sub, group_col='animal')
    for _, crow in centroids.iterrows():
        ax_main.scatter(crow['freq_centroid'], crow['peakrangenorm_centroid'],
                        marker='D', s=90, facecolor=animal_color(crow['animal']),
                        edgecolor='black', linewidth=1, zorder=5)
    # legend proxy for the per-animal centroid diamonds
    ax_main.scatter([], [], marker='D', s=90, facecolor='white', edgecolor='black',
                    linewidth=1, label=f'centroid ({_band_label()})')

    ax_main.set_xlabel('Frequency (Hz)')
    ax_main.set_ylabel('Autocorr. peak range')
    ax_main.set_ylim(0, 1)

    ax_top.set_ylabel('Count')
    ax_top.tick_params(labelbottom=False)
    ax_right.set_xlabel('Count')
    ax_right.tick_params(labelleft=False)
    _mark_theta_band(ax_main, ax_top, theta_only=theta_only)
    if log_counts:
        # edge_pts: the top histogram's lowest label stays clear of the
        # scatter's '1.0' label just below it; the right one's of the corner
        _tidy_log_ticks(ax_top, 'y', max_labels=3, edge_pts=10)
        _tidy_log_ticks(ax_right, 'x', max_labels=3, edge_pts=5, labelsize=8)
    _count_axis_on_top(ax_right)
    return centroids


def plot_freq_peakrange_pooled(df, animals=None, alpha=1.0, figsize=(5.5, 5),
                               theta_only=False):
    """Frequency vs. normalised autocorrelogram peak range with moving and
    immobile epochs combined (no movement segregation, no speed colormap) --
    each animal in its ANIMAL_COLORS colour, with marginal count histograms
    and per-animal centroid diamonds (see _draw_freq_peakrange_pooled).

    `animals` : one animal label (per-animal figure), a list of labels, or
                None for every animal in `df` on one cumulative figure.

    Returns (fig, axes_dict, centroids_df).
    """
    if animals is None:
        animals = ordered_animals(df['animal'])
    elif isinstance(animals, str):
        animals = [animals]

    fig = plt.figure(figsize=figsize)
    gs = fig.add_gridspec(2, 2, width_ratios=(4, 1), height_ratios=(1, 4),
                          wspace=0.05, hspace=0.05)
    ax_main = fig.add_subplot(gs[1, 0])
    ax_top = fig.add_subplot(gs[0, 0], sharex=ax_main)
    ax_right = fig.add_subplot(gs[1, 1], sharey=ax_main)

    centroids = _draw_freq_peakrange_pooled(df, ax_main, ax_top, ax_right, animals,
                                            alpha=alpha, theta_only=theta_only)
    shown = f'theta epochs ({_band_label()})' if theta_only else 'all epochs'
    ax_top.set_title(f'{animals[0]}: {shown}' if len(animals) == 1
                     else f'All animals: {shown}')

    notes = _rejection_note(df[df['animal'].isin(animals)])
    if theta_only:
        notes = f'{_theta_display_note()}\n{notes}'
    _legend_and_notes_below(fig, [ax_main], [ax_main, ax_right],
                            *ax_main.get_legend_handles_labels(), notes=notes)

    return fig, {'main': ax_main, 'top': ax_top, 'right': ax_right}, centroids


def plot_freq_peakrange_by_movement(df, animal=None, speed_vmax=50.0, moving_cmap='viridis',
                                    moving_alpha=0.5, immobile_speed_vmax=SPEED_THRESH_CMS,
                                    immobile_cmap='magma', immobile_alpha=1.0,
                                    immobile_edgecolor='#FFB3BA', figsize=(15, 5),
                                    theta_only=False):
    """Three side-by-side Fig. 4e/h-style panels -- mobility only, immobility
    only, and both merged -- sharing the same frequency/peak-range axes and
    bins so the two point clouds can first be inspected on their own, then
    compared for overlap in the merged panel. Moving epochs are coloured by
    speed in `moving_cmap`, immobile epochs by speed in `immobile_cmap` (with
    a pastel-red outline) in every panel.

    One shared legend sits below the panels (not over the data), and below it
    a footer reports the non-theta rejection rate (within
    `animal`'s scope, if given): the overall percentage of epochs whose
    ED_min sinusoid fell outside ACG_FREQ_RANGE, how that rejected set splits
    between immobility and mobility epochs, and -- correcting for imbalanced
    moving/immobile epoch counts -- the percentage of immobility epochs
    (resp. mobility epochs) that were themselves rejected as non-theta.

    Returns (fig, centroids_df) -- centroids_df is from the merged panel.
    """
    fig = plt.figure(figsize=figsize)
    outer = fig.add_gridspec(1, 3, wspace=0.6, bottom=0.22, top=0.88)

    centroids = None
    main_axes, right_axes = [], []
    legend_handles, legend_labels = [], []
    for col, (mode, title) in enumerate((('moving', 'Mobility'),
                                         ('immobile', 'Immobility'),
                                         ('both', 'Merged'))):
        sub_gs = outer[0, col].subgridspec(2, 3, width_ratios=(4, 1, CBAR_WIDTH_RATIO),
                                           height_ratios=(1, 4), wspace=0.05, hspace=0.05)
        ax_main = fig.add_subplot(sub_gs[1, 0])
        ax_top = fig.add_subplot(sub_gs[0, 0], sharex=ax_main)
        ax_right = fig.add_subplot(sub_gs[1, 1], sharey=ax_main)

        sc, sc_imm, c = _draw_freq_peakrange_scatter(
            df, ax_main, ax_top, ax_right, animal=animal, mode=mode,
            speed_vmax=speed_vmax, moving_cmap=moving_cmap, moving_alpha=moving_alpha,
            immobile_speed_vmax=immobile_speed_vmax, immobile_cmap=immobile_cmap,
            immobile_alpha=immobile_alpha, immobile_edgecolor=immobile_edgecolor,
            theta_only=theta_only)
        ax_top.set_title(title)
        _add_speed_colorbars(fig, sub_gs[1, 2], sc, sc_imm, label_fontsize=7)
        main_axes.append(ax_main)
        right_axes.append(ax_right)
        if mode == 'both':
            centroids = c
            # merged panel holds every legend entry; one shared legend below all panels
            legend_handles, legend_labels = ax_main.get_legend_handles_labels()

    if animal:
        fig.suptitle(animal)

    scope = df if animal is None else df[df['animal'] == animal]
    n_rejected = int(scope['skipped_outofband'].sum())
    pct_rejected = 100 * n_rejected / len(scope) if len(scope) else 0.0
    rej = scope[scope['skipped_outofband']]
    n_rej_immobile = int((rej['movement'] == 'immobile').sum())
    n_rej_moving = int((rej['movement'] == 'moving').sum())
    pct_rej_immobile = 100 * n_rej_immobile / n_rejected if n_rejected else 0.0
    pct_rej_moving = 100 * n_rej_moving / n_rejected if n_rejected else 0.0

    # Same rejected counts, but normalised within each movement state's own
    # total (not the pooled rejected-epoch total above) -- e.g. 1/100
    # immobility epochs rejected as non-theta -> 1%, independent of how many
    # moving epochs there are. This corrects for imbalanced moving/immobile
    # epoch counts (e.g. an animal that was active for most of the session).
    n_immobile_total = int((scope['movement'] == 'immobile').sum())
    n_moving_total = int((scope['movement'] == 'moving').sum())
    pct_immobile_rej_of_immobile = 100 * n_rej_immobile / n_immobile_total if n_immobile_total else 0.0
    pct_moving_rej_of_moving = 100 * n_rej_moving / n_moving_total if n_moving_total else 0.0

    band = _band_label()
    notes = (f'Non-theta (ED_min sinusoid outside {band}) rejected {n_rejected}/{len(scope)} '
             f'epochs overall ({pct_rejected:.1f}%)\n'
             f'Non-theta rejected epochs in immobility ({pct_rej_immobile:.1f}%) | '
             f'Non-theta rejected epochs in mobility ({pct_rej_moving:.1f}%)\n'
             f'% of total immobility epochs rejected as non-theta: '
             f'{pct_immobile_rej_of_immobile:.1f}% ({n_rej_immobile}/{n_immobile_total}) | '
             f'% of total mobility epochs rejected as non-theta: '
             f'{pct_moving_rej_of_moving:.1f}% ({n_rej_moving}/{n_moving_total})')
    if theta_only:
        notes = f'{_theta_display_note()}\n{notes}'
    _legend_and_notes_below(fig, main_axes + right_axes, main_axes + right_axes,
                            legend_handles, legend_labels, notes=notes,
                            ncol=len(legend_handles) or 1, notes_fontsize=8)

    return fig, centroids


def plot_figure4_style(df, animal=None, trace_color='tab:blue',
                       speed_vmax=50.0, moving_cmap='viridis',
                       moving_alpha=0.5, immobile_speed_vmax=SPEED_THRESH_CMS,
                       immobile_cmap='magma', immobile_alpha=1.0,
                       immobile_edgecolor='#FFB3BA',
                       moving_row=None, immobile_row=None, figsize=(9, 4),
                       theta_only=False):
    """Full Dunn et al. Fig. 4-style panel group: an example moving epoch
    (trace + autocorrelogram), an example immobile epoch (trace +
    autocorrelogram), and the frequency-vs-peak-range summary scatter with
    moving/immobile centroids -- i.e. the c/d/e (or f/g/h) panel set.

    If `moving_row` / `immobile_row` aren't given, the epoch within each
    movement group whose (freq, peakrangenorm) is closest to that group's
    own centroid is used (pick_example_epoch).

    Returns (fig, centroids_df).
    """
    clean = df[~df['skipped']]
    if moving_row is None:
        moving_row = pick_example_epoch(clean, 'moving', animal=animal)
    if immobile_row is None:
        immobile_row = pick_example_epoch(clean, 'immobile', animal=animal)

    moving_wave = get_epoch_waveform(moving_row['file'], moving_row['epoch_index'])
    immobile_wave = get_epoch_waveform(immobile_row['file'], immobile_row['epoch_index'])

    fig = plt.figure(figsize=figsize)
    gs = fig.add_gridspec(2, 3, width_ratios=(1, 1, 2.4), height_ratios=(1, 2.2),
                          wspace=0.45, hspace=0.15)

    ax_trace_m = fig.add_subplot(gs[0, 0])
    ax_acg_m = fig.add_subplot(gs[1, 0])
    plot_example_epoch(moving_row, moving_wave, ax_trace=ax_trace_m,
                       ax_acg=ax_acg_m, color=trace_color)

    ax_trace_i = fig.add_subplot(gs[0, 1])
    ax_acg_i = fig.add_subplot(gs[1, 1])
    plot_example_epoch(immobile_row, immobile_wave, ax_trace=ax_trace_i,
                       ax_acg=ax_acg_i, color=trace_color)

    sub_gs = gs[:, 2].subgridspec(2, 3, width_ratios=(4, 1, CBAR_WIDTH_RATIO),
                                  height_ratios=(1, 4), wspace=0.05, hspace=0.05)
    ax_main = fig.add_subplot(sub_gs[1, 0])
    ax_top = fig.add_subplot(sub_gs[0, 0], sharex=ax_main)
    ax_right = fig.add_subplot(sub_gs[1, 1], sharey=ax_main)
    sc, sc_imm, centroids = _draw_freq_peakrange_scatter(
        df, ax_main, ax_top, ax_right, animal=animal, speed_vmax=speed_vmax,
        moving_cmap=moving_cmap, moving_alpha=moving_alpha,
        immobile_speed_vmax=immobile_speed_vmax, immobile_cmap=immobile_cmap,
        immobile_alpha=immobile_alpha, immobile_edgecolor=immobile_edgecolor,
        theta_only=theta_only)

    _add_speed_colorbars(fig, sub_gs[1, 2], sc, sc_imm)

    scope = df if animal is None else df[df['animal'] == animal]
    notes = _rejection_note(scope)
    if theta_only:
        notes = f'{_theta_display_note()}\n{notes}'
    _legend_and_notes_below(fig, [ax_main], [ax_main, ax_right, ax_acg_m, ax_acg_i],
                            *ax_main.get_legend_handles_labels(), notes=notes)

    if animal:
        fig.suptitle(animal)

    return fig, centroids


# %% ==================== Run metadata ===============================================

def _script_path():
    """Absolute path of this script (falls back to the working directory when
    run cell-by-cell/interactively, where __file__ isn't defined)."""
    try:
        return os.path.abspath(__file__)
    except NameError:
        return os.path.join(os.getcwd(), 'Figc_ACG_ScalingCorrected_v4_SessionSegregation.py')


def save_run_metadata(meta_dir=META_DIR):
    """Write every setting that determines this script's output (config block
    + hard-coded values used later in the file), the data directory it was
    run on, and the script's name/directory and run time to a 2-column
    (parameter, value) CSV in `meta_dir`, and save a copy of the script
    itself there, so the results folder records exactly how it was made."""
    import datetime
    import shutil
    script_path = _script_path()
    meta = {
        # ---- provenance ----
        'script_name':              os.path.basename(script_path),
        'script_dir':               os.path.dirname(script_path),
        'run_datetime':             datetime.datetime.now().isoformat(timespec='seconds'),
        'data_dir (ROOT_DIR)':      ROOT_DIR,
        'NCS_FILE_LIST_CSV':        NCS_FILE_LIST_CSV,
        'OUTPUT_DIR':               OUTPUT_DIR,
        'FIGURE_DIR':               FIGURE_DIR,
        # ---- acquisition ----
        'NATIVE_FS':                NATIVE_FS,
        'ADBitVolts':               'per-file, from .ncs header (-ADBitVolts)',
        'ADBITVOLTS_NO_HEADER':     ADBITVOLTS_NO_HEADER,
        'ncs_dtype':                str(ncs_dtype),
        'ncs_samples_used':         'valid samples on a timestamp-anchored grid, gaps up to '
                                    '1 s interpolated (ncs_repair.py)',
        'REJECT_PARTIAL_RECORD_EPOCHS': REJECT_PARTIAL_RECORD_EPOCHS,
        # ---- ADC saturation (v11) ----
        'InputRange':               'per-file, from .ncs header (-InputRange, uV)',
        'REJECT_SATURATED_EPOCHS':  REJECT_SATURATED_EPOCHS,
        'SATURATION_TOL_STEPS':     SATURATION_TOL_STEPS,
        'SATURATION_MARGIN_S':      SATURATION_MARGIN_S,
        'saturation_detection':     'raw repaired native-rate trace, before filtering; '
                                    '|uV| >= InputRange - SATURATION_TOL_STEPS * ADBitVolts; '
                                    'each clipped run widened by SATURATION_MARGIN_S both sides; '
                                    'epoch rejected if it overlaps a widened run',
        # ---- LFP cleaning (resample -> notch -> wavelet denoise -> detrend ->
        #      outlier fill [-> median -> Savitzky-Golay] -> low-pass) ----
        'FS_ACG':                   FS_ACG,
        'LINE_HARMONICS':           LINE_HARMONICS,
        'NOTCH_Q':                  NOTCH_Q,
        'APPLY_WAVELET_DENOISE':    APPLY_WAVELET_DENOISE,
        'WAVELET_NAME':             WAVELET_NAME,
        'WAVELET_LEVEL':            WAVELET_LEVEL,
        'wavelet_threshold':        'BayesShrink, soft (noise sigma from finest level)',
        'detrend_type':             'linear',
        'OUTLIER_WINDOW':           OUTLIER_WINDOW,
        'OUTLIER_THRESH':           OUTLIER_THRESH,
        'APPLY_SMOOTHING':          APPLY_SMOOTHING,
        'MEDFILT_KERNEL':           MEDFILT_KERNEL,
        'SGOLAY_WINDOW':            SGOLAY_WINDOW,
        'SGOLAY_POLY':              SGOLAY_POLY,
        'LOWPASS_CUTOFF_HZ':        LOWPASS_CUTOFF_HZ,
        'LOWPASS_ORDER':            LOWPASS_ORDER,
        # ---- ACG input (v10) ----
        'ACG_BANDPASS_HZ':          ACG_BANDPASS_HZ,
        'ACG_BANDPASS_ORDER':       ACG_BANDPASS_ORDER,
        'acg_bandpass_filter':      'Butterworth, second-order sections, zero-phase (sosfiltfilt), '
                                    'whole trace after clean_lfp; ACG matching input only',
        'ACG_DEMEAN_EPOCHS':        ACG_DEMEAN_EPOCHS,
        'epoch_rejection_input':    'clean_lfp trace (not band-passed)',
        # ---- epoching / epoch rejection ----
        'EPOCH_SEC':                EPOCH_SEC,
        'REJECT_DELTATHETA_EPOCHS': REJECT_DELTATHETA_EPOCHS,
        'DELTA_BAND':               DELTA_BAND,
        'THETA_BAND':               THETA_BAND,
        'welch_window':             'hann',
        'welch_noverlap':           0,
        'MAD_THRESH':               MAD_THRESH,
        'MAD_robust_z_constant':    0.6745,
        # ---- tracking / movement labelling ----
        'tracking_csv_columns':     'A=time_us, D=x_cm, E=y_cm',
        'POS_JUMP_THRESH_CMS':      POS_JUMP_THRESH_CMS,
        'POS_SMOOTH_SIGMA_SMP':     POS_SMOOTH_SIGMA_SMP,
        'SPEED_THRESH_CMS':         SPEED_THRESH_CMS,
        'movement_rule':            'moving: every tracking frame in the epoch > SPEED_THRESH_CMS; '
                                    'immobile: epoch median speed <= SPEED_THRESH_CMS; '
                                    'mixed epochs (median > threshold, some frames <= it) dropped',
        # ---- arena / session-type segregation ----
        'arena_session_source':     '.ncs folder path (session folder shared with the .ntt files)',
        'ARENA_TYPES':              ARENA_TYPES,
        'ARENA_SESSION_TYPES':      ARENA_SESSION_TYPES,
        'ARENA_FIGURE_DIR':         ARENA_FIGURE_DIR,
        'SESSION_FIGURE_DIR':       SESSION_FIGURE_DIR,
        'ANIMAL_CONTROLLED_COMPARISONS': ANIMAL_CONTROLLED_COMPARISONS,
        'ANIMAL_CONTROLLED_FIGURE_DIR':  ANIMAL_CONTROLLED_FIGURE_DIR,
        'STATS_ALPHA':              STATS_ALPHA,
        'prevalence_tests':         'epoch: chi-square / pairwise Yates or Fisher (Holm); '
                                    'session: Kruskal-Wallis / pairwise Mann-Whitney U (Holm)',
        # ---- ACG reference-sinusoid matching ----
        'ACG_FREQ_RANGE':           ACG_FREQ_RANGE,
        'ACG_REF_BANK':             ACG_REF_BANK,
        'ACG_FREQ_RES':             ACG_FREQ_RES,
        'ACG_PEAK_PROMINENCE':      ACG_PEAK_PROMINENCE,
        'freq_peakrange_plot_epochs': 'every matched epoch over ACG_REF_BANK (theta band '
                                      'marked); centroids/examples: accepted theta epochs only',
        'FREQ_PLOT_BIN_HZ':         FREQ_PLOT_BIN_HZ,
        'NONTHETA_COLORS':          NONTHETA_COLORS,
        'NONTHETA_ANIMAL_DARKEN':   NONTHETA_ANIMAL_DARKEN,
        'theta_epoch_criterion':    'ED_min reference sinusoid frequency within ACG_FREQ_RANGE '
                                    '(no ED_min value threshold)',
        # ---- summaries / plots ----
        'FREQ_HIST_BIN_EDGES':      FREQ_HIST_BIN_EDGES,
        'freq_est_histogram_bins':  30,
        'moving_speed_vmin_cms':    SPEED_THRESH_CMS,
        'moving_speed_vmax_cms':    50.0,
        'immobile_speed_vmax_cms':  SPEED_THRESH_CMS,
        'moving_cmap':              'viridis',
        'immobile_cmap':            'magma',
        'marginal_hist_n_bins':     25,
        'pooled_plot_colors':       ANIMAL_COLORS,
        'pooled_scatter_alpha':     1.0,
        'figure_dpi':               200,
    }
    os.makedirs(meta_dir, exist_ok=True)
    out_path = os.path.join(meta_dir, 'run_metadata.csv')
    pd.DataFrame({'parameter': list(meta.keys()),
                  'value':     [str(v) for v in meta.values()]}).to_csv(out_path, index=False)
    print(f'Saved run metadata -> {out_path}')

    if os.path.isfile(script_path):
        shutil.copy2(script_path, meta_dir)
        print(f'Saved script copy -> {os.path.join(meta_dir, os.path.basename(script_path))}')
    else:
        print(f'  Script not found at {script_path} -- no copy saved to {meta_dir}')


# %% ==================== Arena / session-type non-theta prevalence stats ===========
#
# Compares how often epochs are rejected as non-theta -- ED_min sinusoid
# outside ACG_FREQ_RANGE ('skipped_outofband') -- across arena types, and
# across the session types within each arena -- the same values as the
# plot_freq_peakrange_by_movement footer:
#   * % of all epochs rejected as non-theta
#   * % of immobility epochs / % of mobility epochs rejected (each
#     normalised within its own movement state)
#   * split of the rejected epochs between immobility and mobility
# Two levels of test:
#   * epoch level -- every epoch counted as independent: chi-square test of
#     independence on the groups x (rejected, kept) table, then pairwise tests
#     between groups (Yates chi-square, or Fisher's exact when an expected
#     count is < 5), Holm-Bonferroni corrected within each measure. Also,
#     within each group, immobility vs. mobility rejection rate (2 x 2),
#     Holm-corrected across groups.
#   * session level -- one % per recording session (all its .ncs channels
#     pooled), Kruskal-Wallis across groups + pairwise Mann-Whitney U (Holm).
#     Epochs of one session/channel aren't independent, so this is the more
#     conservative of the two.

# (key, description, rejected-count column, denominator column)
PREVALENCE_MEASURES = [
    ('overall',  '% of all epochs rejected as non-theta',
     'n_rejected', 'n_epochs'),
    ('immobile', '% of immobility epochs rejected as non-theta',
     'n_immobile_rejected', 'n_immobile'),
    ('moving',   '% of mobility epochs rejected as non-theta',
     'n_moving_rejected', 'n_moving'),
    ('rejected_in_immobility', '% of non-theta rejected epochs that are immobility epochs',
     'n_immobile_rejected', 'n_rejected'),
]

# Arena / session-type bar colours, as in ArenaSessionType_StatsComparison_v8.py
# (magenta = circular track, cyan = linear track, blue = open arena; session
# types are shades of their arena's hue).
GROUP_FACE = {
    'Open': '#7FB3E5', 'Linear': '#7FFAFA', 'Circle': '#FA7FFA',
    'Cntrl': '#7FB3E5', 'Rotate': '#0066CC', 'Zero': '#BFBFBF',
    '0': '#008080', '90': '#00B3B3', '180': '#33D6D6', '270': '#7FFAFA',
    'Stnd': '#FDC4FD', 'NoRot': '#FA7FFA', 'Rot': '#C000C0',
}
IMMOBILE_COLOR, MOVING_COLOR = '#7F8C8D', '#E67E22'   # as in plot_moving_vs_immobile


def rejection_counts(df, by):
    """Epoch and non-theta-rejected-epoch counts (all / immobility / mobility)
    per group of the `by` columns, plus the PREVALENCE_MEASURES percentages
    ('pct_<key>' columns, NaN where the denominator is 0) and
    'pct_rejected_in_mobility'."""
    rej = df['skipped_outofband'].astype(bool)
    imm = df['movement'].eq('immobile')
    mov = df['movement'].eq('moving')
    flags = pd.DataFrame({
        'n_epochs': 1, 'n_rejected': rej,
        'n_immobile': imm, 'n_immobile_rejected': rej & imm,
        'n_moving': mov, 'n_moving_rejected': rej & mov,
    }, index=df.index).astype(int)
    counts = flags.groupby([df[c] for c in by]).sum().reset_index()

    def _pct(k_col, n_col):
        return 100 * counts[k_col] / counts[n_col].where(counts[n_col] > 0)

    for key, _desc, k_col, n_col in PREVALENCE_MEASURES:
        counts[f'pct_{key}'] = _pct(k_col, n_col)
    counts['pct_rejected_in_mobility'] = _pct('n_moving_rejected', 'n_rejected')
    return counts


def _holm(pvals):
    """Holm-Bonferroni adjusted p-values (NaNs stay NaN, not counted)."""
    p = np.asarray(pvals, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = np.where(np.isfinite(p))[0]
    running = 0.0
    for rank, i in enumerate(ok[np.argsort(p[ok])]):
        running = max(running, (len(ok) - rank) * p[i])
        out[i] = min(1.0, running)
    return out


def _holm_rows(rows):
    """Fill 'p_holm' of a family of pairwise test rows."""
    for row, p_adj in zip(rows, _holm([r['p_raw'] for r in rows])):
        row['p_holm'] = p_adj
    return rows


def _test_row(level, measure, comparison, res):
    row = {'level': level, 'measure': measure, 'comparison': comparison,
           'test': 'insufficient data', 'stat_name': '', 'statistic': np.nan,
           'dof': np.nan, 'p_raw': np.nan, 'p_holm': np.nan, 'note': ''}
    if res:
        row.update(res)
    return row


def _contingency_test(table):
    """Test of independence on a groups x categories count table: Fisher's
    exact for a 2 x 2 table with an expected count < 5, otherwise chi-square
    (Yates-corrected for 2 x 2). All-zero rows/columns are dropped first.
    Returns a result dict for _test_row, or None if fewer than 2 rows or
    columns remain (e.g. no rejected epochs in any group)."""
    arr = np.asarray(table, dtype=float)
    if arr.ndim != 2:
        return None
    arr = arr[arr.sum(axis=1) > 0]
    arr = arr[:, arr.sum(axis=0) > 0]
    if arr.shape[0] < 2 or arr.shape[1] < 2:
        return None
    chi2, p, dof, expected = chi2_contingency(arr)
    n_low = int((expected < 5).sum())
    if arr.shape == (2, 2) and n_low:
        odds, p = fisher_exact(arr)
        return {'test': "Fisher's exact", 'stat_name': 'OR', 'statistic': odds,
                'p_raw': p, 'note': f'{n_low}/4 expected counts < 5'}
    note = (f'{n_low}/{expected.size} expected counts < 5 -- chi-square '
            f'approximation may be unreliable') if n_low else ''
    return {'test': 'Chi-square' + (' (Yates)' if arr.shape == (2, 2) else ''),
            'stat_name': 'chi2', 'statistic': chi2, 'dof': dof, 'p_raw': p, 'note': note}


def _kruskal_test(vals):
    """Kruskal-Wallis on {group: values}; None if < 2 groups or all values identical."""
    if len(vals) < 2:
        return None
    try:
        h, p = kruskal(*vals.values())
    except ValueError:
        return None
    if not np.isfinite(p):
        return None
    return {'test': 'Kruskal-Wallis', 'stat_name': 'H', 'statistic': h,
            'dof': len(vals) - 1, 'p_raw': p}


def _mannwhitney_test(a, b):
    try:
        u, p = mannwhitneyu(a, b, alternative='two-sided')
    except ValueError:
        return None
    return {'test': 'Mann-Whitney U', 'stat_name': 'U', 'statistic': u, 'p_raw': p}


def compare_rejection_prevalence(df, group_col, order, grouping):
    """Non-theta rejection prevalence (PREVALENCE_MEASURES) compared across the
    groups `order` of `group_col` ('arena_type' or 'session_type') -- tests
    described in the section header. `grouping` names the comparison in the
    output tables (e.g. 'Arena types', 'Linear session types').

    Returns (desc_df, sessions_df, tests_df): per-group counts/percentages,
    per-session counts/percentages, and one row per test ('comparison' is
    'omnibus', 'A vs B', or -- for the within-group immobility vs. mobility
    test -- the group name). 'significant' uses p_holm where it applies,
    p_raw for omnibus tests.
    """
    df = df[df[group_col].isin(order)]
    if df.empty:
        return pd.DataFrame(), pd.DataFrame(), pd.DataFrame()
    present = [g for g in order if (df[group_col] == g).any()]

    desc = (rejection_counts(df, [group_col]).rename(columns={group_col: 'group'})
            .set_index('group').loc[present].reset_index())
    sessions = (rejection_counts(df, [group_col, 'session_folder'])
                .rename(columns={group_col: 'group'}))
    desc.insert(1, 'n_sessions', desc['group'].map(sessions.groupby('group').size()).to_numpy())
    desc.insert(2, 'n_files', desc['group'].map(df.groupby(group_col)['file'].nunique()).to_numpy())

    rows = []
    for key, _desc, k_col, n_col in PREVALENCE_MEASURES:
        # epoch level
        d = desc[desc[n_col] > 0]
        table = {g: [k, n - k] for g, k, n in zip(d['group'], d[k_col], d[n_col])}
        rows.append(_test_row('epoch', key, 'omnibus', _contingency_test(list(table.values()))))
        rows += _holm_rows([_test_row('epoch', key, f'{a} vs {b}',
                                      _contingency_test([table[a], table[b]]))
                            for a, b in combinations(table, 2)])
        # session level
        vals = {g: sessions.loc[sessions['group'] == g, f'pct_{key}'].dropna().to_numpy(dtype=float)
                for g in present}
        vals = {g: v for g, v in vals.items() if len(v)}
        rows.append(_test_row('session', key, 'omnibus', _kruskal_test(vals)))
        rows += _holm_rows([_test_row('session', key, f'{a} vs {b}',
                                      _mannwhitney_test(vals[a], vals[b]))
                            for a, b in combinations(vals, 2)])

    # within each group: is the rejection rate different between immobility
    # and mobility epochs?
    rows += _holm_rows([
        _test_row('epoch (within group)', 'immobile vs moving', r['group'], _contingency_test([
            [r['n_immobile_rejected'], r['n_immobile'] - r['n_immobile_rejected']],
            [r['n_moving_rejected'], r['n_moving'] - r['n_moving_rejected']]]))
        for _, r in desc.iterrows()])

    tests = pd.DataFrame(rows)
    tests['significant'] = tests['p_holm'].fillna(tests['p_raw']) < STATS_ALPHA
    for tbl in (desc, sessions, tests):
        tbl.insert(0, 'grouping', grouping)
    return desc, sessions, tests


def _stars(p):
    if p is None or not np.isfinite(p):
        return ''
    return '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < STATS_ALPHA else 'n.s.'


def _fmt_p(p):
    """'p < 0.001', 'p = 0.123' or 'p = n/a'."""
    if p is None or not np.isfinite(p):
        return 'p = n/a'
    return 'p < 0.001' if p < 0.001 else f'p = {p:.3f}'


def _draw_sig_brackets(ax, groups, pair_tests, y_base, y_step):
    """Line + stars over each pair of `groups` whose row in `pair_tests`
    ('comparison' = 'A vs B') has p_holm < STATS_ALPHA, narrower spans
    lowest so lines don't cross. Returns the y of the highest line, or None."""
    pos = {g: i for i, g in enumerate(groups)}
    sig = []
    for _, r in pair_tests.iterrows():
        if not (np.isfinite(r['p_holm']) and r['p_holm'] < STATS_ALPHA):
            continue
        a, b = r['comparison'].split(' vs ')
        if a in pos and b in pos:
            x1, x2 = sorted((pos[a], pos[b]))
            sig.append((x2 - x1, x1, x2, _stars(r['p_holm'])))
    y = y_base
    for _span, x1, x2, stars in sorted(sig):
        ax.plot([x1, x2], [y, y], color='black', linewidth=1, zorder=5)
        ax.text((x1 + x2) / 2, y, stars, ha='center', va='bottom', fontsize=11,
                fontweight='bold', zorder=5)
        y += y_step
    return y - y_step if sig else None


def plot_rejection_prevalence(desc, sessions, tests, title=None):
    """Four panels comparing the groups of one compare_rejection_prevalence
    result: % of all / immobility / mobility epochs rejected as non-theta
    (bars = all epochs of the group pooled, labelled with
    rejected/total; dots = individual recording sessions; brackets =
    epoch-level pairwise tests with Holm p < STATS_ALPHA), and the split of
    the rejected epochs between immobility and mobility (stacked bars).
    Omnibus results at both test levels are listed under the panels.

    Returns fig.
    """
    groups = list(desc['group'])
    x = np.arange(len(groups))
    faces = [GROUP_FACE.get(g, '#BFBFBF') for g in groups]
    # 0.9 in per group: the 'k/n' tick labels of neighbouring bars touched at 0.7
    fig, axes = plt.subplots(1, 4, figsize=(4 * (1.6 + 0.9 * len(groups)), 4.6))
    rng = np.random.default_rng(0)

    def _pair_tests(key):
        return tests[(tests['level'] == 'epoch') & (tests['measure'] == key)
                     & (tests['comparison'] != 'omnibus')]

    for ax, (key, measure_desc, k_col, n_col) in zip(axes[:3], PREVALENCE_MEASURES[:3]):
        pct = desc[f'pct_{key}'].to_numpy(dtype=float)
        bars = ax.bar(x, np.nan_to_num(pct), width=0.6, color=faces, edgecolor='0.25',
                      linewidth=0.6, zorder=2)
        plu.label_bars(ax, bars, values=pct, fontsize=7.5)
        top = np.nanmax(pct) if np.isfinite(pct).any() else 0.0
        for xi, g in zip(x, groups):
            v = sessions.loc[sessions['group'] == g, f'pct_{key}'].dropna().to_numpy(dtype=float)
            ax.scatter(xi + rng.uniform(-0.15, 0.15, len(v)), v, s=12, facecolor='white',
                       edgecolor='0.25', linewidth=0.6, zorder=3)
            if len(v):
                top = max(top, v.max())
        top = top if top > 0 else 1.0
        # brackets start above the bars' % labels (~ 10 % of the axis height)
        y_hi = _draw_sig_brackets(ax, groups, _pair_tests(key), top * 1.15, top * 0.12)
        ax.set_ylim(0, (y_hi if y_hi is not None else top) * 1.15)
        ax.set_xticks(x)
        ax.set_xticklabels([f'{_label(g)}\n{p:.1f}%\n({int(k)}/{int(n)})' if np.isfinite(p)
                            else f'{_label(g)}\nn/a'
                            for g, p, k, n in zip(groups, pct, desc[k_col], desc[n_col])],
                           fontsize=8)
        ax.set_ylabel('% of epochs')
        ax.set_title(textwrap.fill(measure_desc, 30), fontsize=9)
    ax = axes[3]
    imm = np.nan_to_num(desc['pct_rejected_in_immobility'].to_numpy(dtype=float))
    mov = np.nan_to_num(desc['pct_rejected_in_mobility'].to_numpy(dtype=float))
    for bars in (ax.bar(x, imm, width=0.6, color=IMMOBILE_COLOR, edgecolor='white', linewidth=0.6,
                        label='immobility', zorder=2),
                 ax.bar(x, mov, bottom=imm, width=0.6, color=MOVING_COLOR, edgecolor='white',
                        linewidth=0.6, label='mobility', zorder=2)):
        plu.label_bars(ax, bars, inside=True, fontsize=7.5)   # stacked: % in each segment
    y_hi = _draw_sig_brackets(ax, groups, _pair_tests('rejected_in_immobility'), 104, 8)
    ax.set_ylim(0, max(100, y_hi or 100) + 8)
    ax.set_yticks(np.arange(0, 101, 20))
    ax.set_xticks(x)
    ax.set_xticklabels([f'{_label(g)}\n(n={int(n)}\nrejected)'
                        for g, n in zip(groups, desc['n_rejected'])], fontsize=8)
    ax.set_ylabel('% of non-theta rejected epochs')
    ax.set_title(textwrap.fill(PREVALENCE_MEASURES[3][1], 30), fontsize=9)
    # the session-dot key (panels 1-3) shares this legend outside the axes, rather
    # than sitting in panel 1 where it covered session dots
    ax.scatter([], [], s=12, facecolor='white', edgecolor='0.25', linewidth=0.6,
               label='one session\n(panels 1-3)')
    ax.legend(loc='upper left', bbox_to_anchor=(1.0, 1.0), fontsize=7, frameon=False)

    for a in axes:
        a.spines[['top', 'right']].set_visible(False)

    lines = []
    for key, measure_desc, *_ in PREVALENCE_MEASURES:
        parts = []
        for level, name in (('epoch', 'epochs'), ('session', 'sessions')):
            r = tests[(tests['level'] == level) & (tests['measure'] == key)
                      & (tests['comparison'] == 'omnibus')]
            if r.empty or not np.isfinite(r['p_raw'].iloc[0]):
                parts.append(f'{name}: insufficient data')
                continue
            r = r.iloc[0]
            dof = f', dof={int(r["dof"])}' if np.isfinite(r['dof']) else ''
            parts.append(f'{name}: {r["test"]} {r["stat_name"]}={r["statistic"]:.2f}{dof}, '
                         f'{_fmt_p(r["p_raw"])} {_stars(r["p_raw"])}')
        lines.append(f'{measure_desc} -- ' + ' | '.join(parts))
    within = tests[tests['level'] == 'epoch (within group)']
    if len(within):
        lines.append('Immobility vs mobility rejection rate within each group (Holm): ' +
                     ', '.join(f'{_label(g)} {_fmt_p(p)} {_stars(p)}'
                               for g, p in zip(within['comparison'], within['p_holm'])))
    lines.append('Bars: all epochs of the group pooled; dots: one recording session each; '
                 f'brackets: pairwise epoch-level tests, Holm p < {STATS_ALPHA:g}')
    fig.text(0.5, -0.02, '\n'.join(lines), ha='center', va='top', fontsize=7.5, color='0.2')

    if title:
        fig.suptitle(title)
    fig.tight_layout()
    return fig


# %% ==================== Pipeline (whole dataset or one arena/session subset) ======

def _plot_and_save(path, plot_fn, *args, suptitle=None, **kwargs):
    """Call plot_fn(*args, **kwargs) -- whose (first) return value is the
    figure -- optionally replace its suptitle, save it to `path`, and return
    plot_fn's remaining return values as a tuple. If plotting fails (e.g. an
    arena/session subset with no epochs of one movement state), prints a SKIP
    line and returns None so the rest of the pipeline still runs."""
    try:
        out = plot_fn(*args, **kwargs)
    except Exception as e:
        print(f'  SKIP {os.path.basename(path)}: {type(e).__name__}: {e}')
        plt.close('all')
        return None
    fig, rest = (out[0], out[1:]) if isinstance(out, tuple) else (out, ())
    if suptitle:
        fig.suptitle(suptitle)
    fig.savefig(path, dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f'Saved figure -> {path}')
    return rest


def _moving_vs_immobile_fig(df, animal):
    fig, ax = plt.subplots(figsize=(7, 4))
    plot_moving_vs_immobile(df, animal, ax=ax)
    fig.tight_layout()
    return fig


def run_pipeline(results_df, output_dir, figure_dir, title=None):
    """Every summary table and figure of this script for the epochs in
    `results_df` -- the whole dataset, or one arena / session-type subset of
    it (run_arena_session_pipelines). Tables are written to `output_dir`,
    figures to `figure_dir`. `title` (e.g. 'Linear arena') prefixes the
    figure suptitles.

    Subsetting the epoch table is the same as re-running the pipeline on that
    subset's .ncs files: every cleaning / rejection step (incl. the MAD
    artifact threshold) is computed within one .ncs file.
    """
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(figure_dir, exist_ok=True)

    def _fig(name):
        return os.path.join(figure_dir, name)

    def _title(text):
        return f'{title}: {text}' if title else text

    summary_df = summarize_peak_range(results_df)
    summary_path = os.path.join(output_dir, 'acg_theta_continuity_summary.csv')
    summary_df.to_csv(summary_path, index=False)
    print(f'Saved summary -> {summary_path}')

    # Matched-sinusoid freq_est histogram, clubbed across ALL epochs (every
    # animal/channel/movement state pooled together)
    _plot_and_save(_fig('freq_est_histogram.png'), plot_freq_est_histogram, results_df)

    freq_range_counts_df = compute_freq_range_counts(results_df)
    freq_range_counts_path = os.path.join(output_dir, 'freq_est_range_counts.csv')
    freq_range_counts_df.to_csv(freq_range_counts_path, index=False)
    print(f'Saved freq_est range counts -> {freq_range_counts_path}')

    # freq_est histogram restricted to epochs rejected as non-theta (ED_min
    # sinusoid outside ACG_FREQ_RANGE), clubbed across ALL epochs
    _plot_and_save(_fig('nontheta_rejected_freq_est_histogram.png'),
                   plot_rejected_freq_histogram, results_df)

    # ED_min vs. normalised peak range -- test whether a poor sinusoid fit
    # (high ED_min) predicts a low peak range, clubbed across ALL epochs
    edmin_pr_stats_rows = []
    out = _plot_and_save(_fig('edmin_vs_peakrangenorm.png'),
                         plot_edmin_vs_peakrangenorm, results_df)
    if out is not None:
        edmin_pr_stats = out[1]
        print(f"  (Pearson r={edmin_pr_stats['pearson_r']:.3f}, "
              f"Spearman rho={edmin_pr_stats['spearman_r']:.3f}, n={edmin_pr_stats['n']})")
        edmin_pr_stats_rows.append({'animal': 'ALL', **edmin_pr_stats})

    all_centroids = []
    for animal_label in results_df['animal'].unique():  # type: ignore
        _plot_and_save(_fig(f'{animal_label}_acg_moving_vs_immobile.png'),
                       _moving_vs_immobile_fig, results_df, animal_label)

        # freq_est histograms of this animal's accepted / non-theta rejected epochs
        _plot_and_save(_fig(f'{animal_label}_freq_est_histogram.png'),
                       plot_freq_est_histogram, results_df, animal=animal_label)
        _plot_and_save(_fig(f'{animal_label}_nontheta_rejected_freq_est_histogram.png'),
                       plot_rejected_freq_histogram, results_df, animal=animal_label)

        # ED_min vs. normalised peak range, this animal only
        out = _plot_and_save(_fig(f'{animal_label}_edmin_vs_peakrangenorm.png'),
                             plot_edmin_vs_peakrangenorm, results_df, animal=animal_label)
        if out is not None:
            edmin_pr_stats_rows.append({'animal': animal_label, **out[1]})

        # Fig. 4-style: example moving/immobile epochs + freq-vs-peak-range
        # scatter with movement centroids
        out = _plot_and_save(_fig(f'{animal_label}_figure4_style.png'),
                             plot_figure4_style, results_df, animal=animal_label,
                             suptitle=_title(animal_label))
        if out is not None:
            centroids = out[0]
            centroids['animal'] = animal_label
            all_centroids.append(centroids)
        # display-only copy: accepted theta epochs, 3-7 Hz axis
        _plot_and_save(_fig(f'{animal_label}_figure4_style{THETA_ONLY_SUFFIX}.png'),
                       plot_figure4_style, results_df, animal=animal_label,
                       theta_only=True, suptitle=_title(animal_label))

        # mobility-only / immobility-only / merged, side by side (+ theta-only copy)
        for theta_only, suffix in ((False, ''), (True, THETA_ONLY_SUFFIX)):
            _plot_and_save(_fig(f'{animal_label}_freq_peakrange_by_movement{suffix}.png'),
                           plot_freq_peakrange_by_movement, results_df, animal=animal_label,
                           theta_only=theta_only, suptitle=_title(animal_label))

        # moving + immobile epochs pooled (no movement segregation / speed
        # colouring), in this animal's colour (+ theta-only copy)
        for theta_only, suffix in ((False, ''), (True, THETA_ONLY_SUFFIX)):
            _plot_and_save(_fig(f'{animal_label}_freq_peakrange_pooled{suffix}.png'),
                           plot_freq_peakrange_pooled, results_df, animals=animal_label,
                           theta_only=theta_only)

    # moving + immobile epochs pooled, every animal on one figure in its own
    # colour, with per-animal centroids
    out = _plot_and_save(_fig('ALL_freq_peakrange_pooled.png'),
                         plot_freq_peakrange_pooled, results_df, suptitle=title)
    if out is not None:
        pooled_centroids_path = os.path.join(output_dir, 'acg_theta_continuity_centroids_pooled.csv')
        out[1].to_csv(pooled_centroids_path, index=False)
        print(f'Saved pooled (moving + immobile) centroids -> {pooled_centroids_path}')
    _plot_and_save(_fig(f'ALL_freq_peakrange_pooled{THETA_ONLY_SUFFIX}.png'),
                   plot_freq_peakrange_pooled, results_df, theta_only=True, suptitle=title)

    # Fig. 4-style (moving/immobile, speed-coloured) with every animal's
    # epochs on one figure -- example epochs picked from the all-animal
    # moving/immobile centroids
    out = _plot_and_save(_fig('ALL_figure4_style.png'), plot_figure4_style, results_df,
                         animal=None, suptitle=_title('All animals'))
    if out is not None:
        centroids_all = out[0]
        centroids_all['animal'] = 'ALL'
        all_centroids.append(centroids_all)
    _plot_and_save(_fig(f'ALL_figure4_style{THETA_ONLY_SUFFIX}.png'), plot_figure4_style,
                   results_df, animal=None, theta_only=True, suptitle=_title('All animals'))

    # mobility-only / immobility-only / merged, every animal's epochs together
    # (+ display-only theta-range copy)
    for theta_only, suffix in ((False, ''), (True, THETA_ONLY_SUFFIX)):
        _plot_and_save(_fig(f'ALL_freq_peakrange_by_movement{suffix}.png'),
                       plot_freq_peakrange_by_movement, results_df, animal=None,
                       theta_only=theta_only, suptitle=_title('All animals'))

    # freq_est line-overlays (accepted / non-theta rejected epochs), one line
    # per animal on shared axes for direct comparison
    _plot_and_save(_fig('freq_est_histogram_by_animal_overlay.png'),
                   plot_freq_est_histogram_overlay, results_df)
    _plot_and_save(_fig('nontheta_rejected_freq_est_histogram_by_animal_overlay.png'),
                   plot_rejected_freq_histogram_overlay, results_df)

    if all_centroids:
        centroids_df = pd.concat(all_centroids, ignore_index=True)
        centroids_path = os.path.join(output_dir, 'acg_theta_continuity_centroids.csv')
        centroids_df.to_csv(centroids_path, index=False)
        print(f'Saved movement centroids -> {centroids_path}')

    edmin_pr_stats_path = os.path.join(output_dir, 'edmin_vs_peakrangenorm_stats.csv')
    pd.DataFrame(edmin_pr_stats_rows).to_csv(edmin_pr_stats_path, index=False)
    print(f'Saved ED_min vs. peakrangenorm correlation stats -> {edmin_pr_stats_path}')


def run_arena_session_pipelines(results_df):
    """Re-run the full pipeline (run_pipeline) on each arena type's epochs
    (ARENA_FIGURE_DIR\\<arena>) and on each session type's epochs within an
    arena (SESSION_FIGURE_DIR\\<arena>\\<session type>), then compare
    non-theta rejection prevalence across arena types (ARENA_FIGURE_DIR) and
    across the session types of each arena (SESSION_FIGURE_DIR\\<arena>).
    Then, for each ANIMAL_CONTROLLED_COMPARISONS entry, the same arena-type
    analysis using only its animals (ANIMAL_CONTROLLED_FIGURE_DIR\\<name>\\<arena>
    for the pipeline, ANIMAL_CONTROLLED_FIGURE_DIR\\<name> for the comparison).
    The prevalence tables from every comparison are written to OUTPUT_DIR:
        nontheta_prevalence_by_group.csv     counts / % per arena or session type
        nontheta_prevalence_by_session.csv   counts / % per recording session
        nontheta_prevalence_tests.csv        every omnibus / pairwise test
    """
    files = results_df.drop_duplicates('file')
    no_arena = files.loc[files['arena_type'].isna(), 'session_folder'].unique()
    if len(no_arena):
        print(f'WARNING: {len(no_arena)} session folder(s) with no recognizable arena '
              f'type ({ARENA_TYPES}); excluded from the arena/session-type analysis:')
        for s in sorted(no_arena):
            print(f'    {s}')
    no_type = files.loc[files['arena_type'].notna() & files['session_type'].isna(),
                        'session_folder'].unique()
    if len(no_type):
        print(f'WARNING: {len(no_type)} session folder(s) with no recognizable session '
              f'type; kept in the arena comparison, excluded from the session-type comparison:')
        for s in sorted(no_type):
            print(f'    {s}')
    if not files['arena_type'].notna().any():
        print('No .ncs file has a recognizable arena type -- skipping the '
              'arena/session-type analysis.')
        return
    print('\n.ncs files by arena and session type:')
    print(pd.crosstab(files['arena_type'], files['session_type'].fillna('unrecognized'),
                      margins=True))

    desc_all, sessions_all, tests_all = [], [], []

    def _compare(df, group_col, order, grouping, fig_dir):
        desc, sessions, tests = compare_rejection_prevalence(df, group_col, order, grouping)
        if desc.empty:
            return
        desc_all.append(desc)
        sessions_all.append(sessions)
        tests_all.append(tests)
        if len(desc) < 2:
            print(f'  Only one group for {grouping} -- no comparison plot.')
            return
        os.makedirs(fig_dir, exist_ok=True)
        _plot_and_save(os.path.join(fig_dir, 'nontheta_prevalence_comparison.png'),
                       plot_rejection_prevalence, desc, sessions, tests,
                       title=f'{grouping}: non-theta (outside {_band_label()}) prevalence')

    for arena in ARENA_TYPES:
        arena_df = results_df[results_df['arena_type'] == arena]
        if arena_df.empty:
            print(f'\nNo epochs for arena {arena}; skipping.')
            continue
        print(f'\n{"=" * 70}\nArena: {arena} ({len(arena_df)} epochs, '
              f'{arena_df["file"].nunique()} .ncs files)\n{"=" * 70}')
        arena_dir = os.path.join(ARENA_FIGURE_DIR, arena)
        run_pipeline(arena_df, arena_dir, arena_dir, title=f'{arena} arena')

        for stype in ARENA_SESSION_TYPES[arena]:
            ses_df = arena_df[arena_df['session_type'] == stype]
            if ses_df.empty:
                continue
            print(f'\n--- {arena} arena, session type {stype} ({len(ses_df)} epochs, '
                  f'{ses_df["file"].nunique()} .ncs files) ---')
            ses_dir = os.path.join(SESSION_FIGURE_DIR, arena, stype)
            run_pipeline(ses_df, ses_dir, ses_dir, title=f'{arena} arena, {_label(stype)} session')

        _compare(arena_df, 'session_type', ARENA_SESSION_TYPES[arena],
                 f'{arena} session types', os.path.join(SESSION_FIGURE_DIR, arena))

    _compare(results_df, 'arena_type', ARENA_TYPES, 'Arena types', ARENA_FIGURE_DIR)

    # animal-controlled arena types: only the animals recorded in all of the
    # compared arenas. The comparison figures of the ANIMAL_CONTROLLED_COMPARISONS
    # (ANIMAL_CONTROLLED_FIGURE_DIR\<name>\*.png, not the per-arena pipeline
    # folders) share one y-range: the lowest lower and highest upper limit of the two.
    with plu.shared_y_axes([os.path.join(ANIMAL_CONTROLLED_FIGURE_DIR, n)
                            for n in ANIMAL_CONTROLLED_COMPARISONS],
                           match=lambda rel: os.sep not in rel):
        for name, (animals, arenas) in ANIMAL_CONTROLLED_COMPARISONS.items():
            order = [a for a in ARENA_TYPES if a in arenas]
            animals_label = ' + '.join(animals)
            ac_df = results_df[results_df['animal'].map(lambda a: matches_animal(a, animals))
                               & results_df['arena_type'].isin(order)]
            print(f'\n{"=" * 70}\nAnimal-controlled {name}: {animals_label} only '
                  f'({len(ac_df)} epochs, {ac_df["file"].nunique()} .ncs files)\n{"=" * 70}')
            if ac_df.empty:
                print('No epochs; skipping.')
                continue
            ac_files = ac_df.drop_duplicates('file')
            print('.ncs files by animal and arena:')
            print(pd.crosstab(ac_files['animal'], ac_files['arena_type'], margins=True))
            for arena in order:
                in_arena = ac_df.loc[ac_df['arena_type'] == arena, 'animal']
                missing = [a for a in animals if not in_arena.map(lambda x: matches_animal(x, [a])).any()]
                if missing:
                    print(f'WARNING: no epochs of {missing} in the {arena} arena.')

            ac_dir = os.path.join(ANIMAL_CONTROLLED_FIGURE_DIR, name)
            for arena in order:
                sub = ac_df[ac_df['arena_type'] == arena]
                if sub.empty:
                    continue
                print(f'\n--- {name}: {arena} arena, {animals_label} only ({len(sub)} epochs, '
                      f'{sub["file"].nunique()} .ncs files) ---')
                arena_dir = os.path.join(ac_dir, arena)
                run_pipeline(sub, arena_dir, arena_dir, title=f'{arena} arena ({animals_label} only)')

            _compare(ac_df, 'arena_type', order, f'Arena types ({animals_label} only)', ac_dir)

    if not tests_all:
        print('No arena/session-type groups to compare.')
        return
    for name, parts in (('nontheta_prevalence_by_group.csv', desc_all),
                        ('nontheta_prevalence_by_session.csv', sessions_all),
                        ('nontheta_prevalence_tests.csv', tests_all)):
        path = os.path.join(OUTPUT_DIR, name)
        pd.concat(parts, ignore_index=True).to_csv(path, index=False, encoding='utf-8-sig')
        print(f'Saved non-theta prevalence table -> {path}')

    tests = pd.concat(tests_all, ignore_index=True)
    sig = tests[tests['significant']]
    if sig.empty:
        print('\nNo significant non-theta prevalence differences.')
    else:
        print(f'\nSignificant non-theta prevalence differences (p < {STATS_ALPHA:g}):')
        for _, r in sig.iterrows():
            p = r['p_holm'] if np.isfinite(r['p_holm']) else r['p_raw']
            print(f"  {r['grouping']:36s} {r['level']:20s} {r['measure']:24s} "
                  f"{r['comparison']:24s} {r['test']:16s} p={p:.4g}")


# %% ==================== Driver =====================================================

if __name__ == '__main__':
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    os.makedirs(FIGURE_DIR, exist_ok=True)
    save_run_metadata(META_DIR)

    results_df = process_root_directory(ROOT_DIR)

    n_outofband = int(results_df['skipped_outofband'].sum())
    pct_outofband = 100 * n_outofband / len(results_df) if len(results_df) else 0.0
    print(f'freq_est outside {ACG_FREQ_RANGE} (non-theta, bank {ACG_REF_BANK} Hz) rejected '
          f'{n_outofband}/{len(results_df)} epochs overall ({pct_outofband:.1f}%)')

    results_path = os.path.join(OUTPUT_DIR, 'acg_theta_continuity_epochs.csv')
    results_df.to_csv(results_path, index=False)
    print(f'Saved {len(results_df)} epoch-level rows -> {results_path}')

    # whole dataset
    run_pipeline(results_df, OUTPUT_DIR, FIGURE_DIR)

    # segregated by arena type and by session type (+ non-theta prevalence stats)
    run_arena_session_pipelines(results_df)
