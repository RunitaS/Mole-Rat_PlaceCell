# -*- coding: utf-8 -*-
"""
Speed modulation of single-unit firing -- v1 (23 Dec 2026).

Redoes the speed analysis of PlaceCell_Main_v22.py (_compute_speed_modulation)
as its own script. Output -> ROOT_DIR/Results/PC_Char/SpeedAnalysis.

Changes from PlaceCell_Main_v22 (user's choices, 23 Dec 2026):
  * Binned method: a REGRESSION of the speed bins' firing rate on speed, with
    the speed-bin rules and regression of ThetaVsSpeed_v15_Unsmoothed.py
    (dunn_split_file / dunn_bin_table / dunn_mark_sparse_bins / dunn_fit /
    wls_linregress). The cell's binned result is the slope beta1 and the t-test
    of beta1 = 0 (and R^2), not a correlation coefficient r used as a score.
  * Binned method on UNSMOOTHED data: no 0.3 s Gaussian smoothing of speed or
    firing rate. Every tracking frame (1/FPS s) gives its speed and its spike
    count.
  * Instantaneous (time-domain) method: speed and firing rate Gaussian-smoothed
    (sigma SMOOTH_S = 0.3 s, pc._smooth_1d), Pearson r of the frames in the fit
    and its parametric p -- as in v22.
  * No circular-shift shuffle for either method (and so no parametric gate
    before it). A cell is speed-correlated (speed_cell True) if its binned
    regression is significant (p < ALPHA) AND its instantaneous Pearson test is
    significant (p < ALPHA). With REQUIRE_SAME_SIGN the two must also agree in
    sign (v22 required that); default off, per the user's rule.
  * Speed rules of ThetaVsSpeed_v15 for both methods: in the fit if speed >=
    MIN_SPEED_CMS (4 cm/s; v22: > 1 cm/s), no upper speed cut (v22: < 90 cm/s).
    Binned method: SPEED_BIN_WIDTH_CMS (4 cm/s) bins from MIN_SPEED_CMS,
    [4, 8), [8, 12), ..., open-ended; a bin holding < MIN_BIN_FRAC (0.2 %) of
    the cell's moving frames is dropped; >= MIN_FIT_BINS (3) bins to fit; WLS
    of the bin values on the bins' median speed (BIN_X), weights = frames per
    bin. Instantaneous method: frames with smoothed speed >= MIN_SPEED_CMS.
  * Zero firing left out (23 Dec 2026, user's choice): a moving speed bin with
    no spike is not in the regression (DROP_ZERO_SPIKE_BINS), and a frame whose
    smoothed rate is 0 (> ~1.2 s from any spike) is not in the Pearson test
    (DROP_ZERO_RATE_FRAMES).

Bin value of the binned method (one departure from ThetaVsSpeed, forced by the
data): the theta analysis takes the MEDIAN of each bin. An unsmoothed per-frame
firing rate is a spike count / 33 ms, i.e. 0, 30, 60 ... Hz, and is 0 in most
frames, so a bin median is 0 almost everywhere. The bin value here is the
bin's firing rate = spikes in the bin / time in the bin (the time-weighted mean
of the per-frame rate), the unsmoothed speed-tuning curve. Its 95 % Poisson
(Garwood) interval is drawn in the per-cell figures.

Data per unit, as PlaceCell_Main_v22 (full session; the track before the
immobility filter, as v22's speed analysis):
  * tracking: pc._load_tracking (jump frames removed) + pc._smooth_tracking_position
    (jump removal + Gaussian sigma POS_SMOOTH_SIGMA_SMP = 5 frames on x/y);
  * spikes: cell_number != 0, kept if within MAX_GAP_US (50 ms) of a tracking frame;
  * frame interval i = [t_i, t_i+1): speed = step length / dt, spike count in it
    (v22 _compute_speed_modulation's frame base; SPEED_MOD_DOWNSAMPLE_FACTOR 1).
Units: the Full sheet of PC_WORKBOOK (PlaceCell_Main_v22 output_excel), so each
row carries the v22 place_cell verdict and v22 speed_cell for comparison.

Output (OUTPUT_DIR):
  SpeedAnalysis_per_cell.xlsx   cells (one row per unit), speed_bins (every bin
                                of every unit), summary (counts per group)
  SpeedAnalysis_Summary.png     % of cells per class (all, place cells, per animal,
                                per arena) + binned beta1 vs instantaneous r
  PerCell/<session>_<unit>.png  binned regression, instantaneous scatter, time series
  meta/run_metadata.csv + a copy of this script

Statistics across conditions (23 Dec 2026; run_stats, RUN_STATS / STATS_ONLY): the
speed results compared with the tests, plots and groupings of
ArenaSessionType_StatsComparison_v21 (imported, unchanged), on the v22 place cells
(STATS_POPULATION):
  1. session types within each arena    SessionType/<arena>/
  2. arena types                         ArenaType/
  3. animal-controlled arena types       AnimalControlledArenaType/ (comparisons side by
                                         side, + AnimalControlled_Stats.xlsx)
  4. animal IDs                          AnimalID/
  5. all cells pooled, no tests          AllCells/
  Each folder: Speed_<metric>.png (box plots, all fitted cells) and
  SpeedCells_<metric>.png (speed cells only) of bin_beta1, bin_r2, inst_r
  (Kruskal-Wallis + Holm-corrected Mann-Whitney U, or v21's nested LMM);
  Categorical_<outcome>.png: % speed cells, % significant binned regression, %
  significant Pearson test (chi-square + Holm-corrected pairwise chi-square);
  Categorical_speed_direction.png and Categorical_class.png (stacked, same tests);
  Histograms/. % outcomes are of the fitted cells (both methods fitted).
  Tables: SpeedAnalysis_Stats.xlsx + SpeedAnalysis_AllStats.csv;
  meta/stats_metadata.csv + a copy of the v21 script.
  Done once per speed-cell criterion (STATS_CRITERIA, SPEED_CRITERIA):
    'Both' speed cell = binned p < ALPHA and Pearson p < ALPHA   -> OUTPUT_DIR (above)
    'Bin'  speed cell = binned regression p < ALPHA by itself     -> OUTPUT_DIR/Bin
    'Inst' speed cell = instantaneous Pearson p < ALPHA by itself -> OUTPUT_DIR/Inst
  Bin / Inst have the same five level folders, with SpeedCells_<metric> on their own
  speed cells, Categorical_<bin|inst>_speed_cell (% of the cells that method was
  fitted for) and Categorical_<bin|inst>_direction (positive / negative by the sign of
  bin_beta1 / inst_r, vs non-speed); tables SpeedAnalysis_Stats_<Bin|Inst>.xlsx + CSV.
"""

import os
import sys
import shutil
import datetime
import importlib
import tempfile
import textwrap
import traceback
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
from scipy.stats import pearsonr, chi2
from scipy.stats import t as t_dist
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

# PlaceCell_Main_v22.py (its pipeline is behind __main__): tracking / spike
# loading and the NaN-safe smoothing
PC_CODE_DIR = r'C:\Runita\NMR\Mole-Rat_PlaceCell\Codes\PlaceCell\Codes\FinalCodes'
if PC_CODE_DIR not in sys.path:
    sys.path.insert(0, PC_CODE_DIR)
PC_MODULE_NAME = 'PlaceCell_Main_v22'
pc = importlib.import_module(PC_MODULE_NAME)


# %% ==================== Configuration ===========================================

ROOT_DIR = pc.root_folder
PC_WORKBOOK = pc.output_excel                 # units + v22 place_cell / speed_cell
OUTPUT_DIR = Path(ROOT_DIR) / 'Results' / 'PC_Char' / 'SpeedAnalysis'

FPS = pc.fps                                  # 30 Hz tracking; frame base of both methods

# ---- speed rules (ThetaVsSpeed_v15_Unsmoothed.py) ----
MIN_SPEED_CMS = 4.0          # frames at or above this speed are in the fits ("moving")
SPEED_BIN_WIDTH_CMS = 4.0    # binned method: bins [4, 8), [8, 12), ... cm/s, open-ended
SPEED_UPPER_PCTILE = None    # upper cut as a percentile of the cell's moving speeds; None = no cut
MIN_BIN_FRAC = 0.002         # drop a moving bin with < this fraction of the moving frames
MIN_FIT_BINS = 3             # fewer kept bins: binned method not fitted
# (23 Dec 2026, user's choice) a moving speed bin with no spike (rate 0 Hz) is left
# out of the regression; the 0.2 % sparse-bin share is still of ALL moving frames
DROP_ZERO_SPIKE_BINS = True
BIN_X = 'median_speed'       # x of the regression: 'median_speed' (ThetaVsSpeed Dunn fit) or 'centre' (PC_bin)
assert np.isclose(MIN_BIN_FRAC, pc.SPEED_MIN_BIN_FRAC)

# ---- instantaneous method ----
SMOOTH_S = pc.SPEED_SMOOTH_S  # 0.3 s Gaussian sigma on speed and firing rate
MIN_INST_POINTS = 3           # fewer frames in the fit: not fitted
# (23 Dec 2026, user's choice) frames whose SMOOTHED firing rate is 0 are left out of
# the Pearson test. With sigma 0.3 s (scipy truncates at 4 sigma) that is every frame
# more than ~1.2 s from a spike; frames near a spike have a rate > 0
DROP_ZERO_RATE_FRAMES = True

# ---- significance ----
ALPHA = 0.05                  # binned slope p < ALPHA and Pearson p < ALPHA
REQUIRE_SAME_SIGN = False     # True: binned beta1 and Pearson r must also have the same sign

MAKE_PER_CELL_FIGURES = True
FIG_DPI = 130

# ---- statistics across conditions (23 Dec 2026; ArenaSessionType_StatsComparison_v21) ----
# The speed results compared across the conditions of ArenaSessionType_StatsComparison_v21,
# with its tests, plots and groupings (that script is imported, not changed):
#   1. session types within each arena   -> OUTPUT_DIR/SessionType/<arena>
#   2. arena types                        -> OUTPUT_DIR/ArenaType
#   3. animal-controlled arena types      -> OUTPUT_DIR/AnimalControlledArenaType (side by side)
#   4. animal IDs                         -> OUTPUT_DIR/AnimalID
#   5. all cells pooled, no tests         -> OUTPUT_DIR/AllCells
# Tables: OUTPUT_DIR/SpeedAnalysis_Stats.xlsx (+ the long-format CSV).
RUN_STATS = True
STATS_ONLY = False            # True: no per-unit analysis; compare the cells sheet of the saved
                              # SpeedAnalysis_per_cell.xlsx in OUTPUT_DIR
STATS_MODULE_NAME = 'ArenaSessionType_StatsComparison_v21'
STATS_POPULATION = 'place_cells'   # 'place_cells' (v22 place_cell True, as v21) or 'all_units'
STATS_CONTINUOUS_TEST = 'KW'  # 'KW': Kruskal-Wallis + Mann-Whitney U (Holm); 'LMM': nested mixed model
STATS_XLSX_NAME = 'SpeedAnalysis_Stats.xlsx'
STATS_CSV_NAME = 'SpeedAnalysis_AllStats.csv'
# Speed-cell criteria, each analysed in full (all five levels) in its own place:
#   'Both': speed cell = binned p < ALPHA AND Pearson p < ALPHA   -> OUTPUT_DIR (root)
#   'Bin' : speed cell = binned regression p < ALPHA by itself      -> OUTPUT_DIR/Bin
#   'Inst': speed cell = instantaneous Pearson p < ALPHA by itself  -> OUTPUT_DIR/Inst
# Bin / Inst: % of the cells that method was fitted for; direction = sign of bin_beta1 / inst_r.
STATS_CRITERIA = ['Both', 'Bin', 'Inst']
# continuous metrics (box plots + histograms), all fitted cells and the criterion's speed
# cells only ('β1': Arial has no subscript 1)
STATS_CONTINUOUS = {
    'bin_beta1': 'Binned regression slope β1 (Hz per cm/s)',
    'bin_r2':    'Binned regression R²',
    'inst_r':    'Instantaneous Pearson r (smoothed rate vs speed)',
}
# yes / no outcomes of 'Both', % of the fitted cells (both methods fitted)
STATS_CATEGORICAL = {
    'is_speed_cell': f'Speed cells, both tests p < {ALPHA:g} (% of fitted cells)',
    'bin_sig':       f'Significant binned regression, p < {ALPHA:g} (% of fitted cells)',
    'inst_sig':      f'Significant instantaneous Pearson test, p < {ALPHA:g} (% of fitted cells)',
}

# ---- colours (as ThetaVsSpeed_v15) ----
BOX_COLOR = '#E69F00'         # kept speed bins
SPARSE_COLOR = '#56B4E9'      # moving bins dropped by MIN_BIN_FRAC
ZERO_COLOR = 'white'          # moving bins dropped for having no spike (DROP_ZERO_SPIKE_BINS)
IMMOBILE_COLOR = '#9E9E9E'    # < MIN_SPEED_CMS, not in the fits
FIT_SIG_COLOR = '#1B9E3E'     # significant fit
FIT_NS_COLOR = '#E6195A'      # not significant

CLASSES = [   # (class, colour)
    ("Speed cell, positive",       "#c43c3b"),
    ("Speed cell, negative",       "#1c5cab"),
    ("Speed cell, opposite signs", "#8f4c73"),
    ("Both sig., opposite signs",  "#c9a3bd"),   # only with REQUIRE_SAME_SIGN
    ("Binned only",                "#F5C26B"),
    ("Instantaneous only",         "#A6D8A8"),
    ("Neither",                    "#e8e7e3"),
    ("Not fitted",                 "#bdbdbd"),
]
CLASS_COLOR = dict(CLASSES)
SPEED_CELL_CLASSES = {"Speed cell, positive", "Speed cell, negative", "Speed cell, opposite signs"}


# %% ==================== Regression (ThetaVsSpeed_v15 wls_linregress) ==============

def wls_linregress(x, y, w=None):
    """Least-squares line y = beta0 + beta1 * x, weighted by `w` (copied from
    ThetaVsSpeed_v15_Unsmoothed.py).

    With weights (weighted least squares, WLS):
        x_w   = sum(w x) / sum(w)              y_w = sum(w y) / sum(w)
        beta1 = sum(w (y - y_w)(x - x_w)) / sum(w (x - x_w)^2)
        beta0 = y_w - beta1 * x_w
    With w = None every point has weight 1 (ordinary least squares).

    R^2 = 1 - SS_res / SS_tot (both weighted). SE(beta1) = sqrt(s^2 / sum(w (x -
    x_w)^2)), s^2 = sum(w e^2) / (n - 2); p = two-sided t-test of beta1 = 0 on
    n - 2 df (n = number of points). Returns a dict slope, intercept, slope_se,
    rvalue, r2, pvalue, n; all NaN (n kept) if n < 3 or x has no spread."""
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


# %% ==================== Data per unit ==============================================

def list_units():
    """(session, unit) of every unit in the Full sheet of PC_WORKBOOK, with its
    v22 place_cell and speed_cell."""
    df = pd.read_excel(PC_WORKBOOK, sheet_name='Full')
    keep = [c for c in ('session', 'unit', 'place_cell', 'speed_cell') if c in df.columns]
    return df[keep].rename(columns={'speed_cell': 'speed_cell_v22'})


def find_tracking_csv(dirpath):
    """The session's one '_cm.csv' tracking file (PlaceCell_Main_v22's rule), else None."""
    files = [f for f in os.listdir(dirpath) if f.lower().endswith('_cm.csv')]
    return os.path.join(dirpath, files[0]) if len(files) == 1 else None


def load_tracking(csv_path):
    """Full-session cleaned track as PlaceCell_Main_v22.compute_metrics (before
    its immobility filter): x_cm, y_cm, t_us."""
    x, y, t = pc._load_tracking(csv_path, pc.arena_width_cm)
    if len(t) < 3:
        return x, y, t
    x, y = pc._smooth_tracking_position(x, y, t)
    return x, y, t


def load_spikes(ntt_path, t_us):
    """Sorted spike times (us), cluster 0 dropped, kept if within MAX_GAP_US of
    a tracking frame (PlaceCell_Main_v22 spike_ts_all)."""
    data = np.memmap(ntt_path, dtype=pc.ntt_dtype, mode='r', offset=16 * 1024)
    ts = np.sort(np.asarray(data['timestamp'][data['cell_number'] != 0], dtype=np.float64))
    del data
    if not len(ts):
        return ts
    idx = np.searchsorted(t_us, ts, side='left')
    d_l = np.abs(ts - t_us[np.clip(idx - 1, 0, len(t_us) - 1)])
    d_r = np.abs(ts - t_us[np.clip(idx, 0, len(t_us) - 1)])
    return ts[np.minimum(d_l, d_r) <= pc.MAX_GAP_US]


def frame_intervals(x_cm, y_cm, t_us, spike_ts):
    """Per frame interval [t_i, t_i+1) (n - 1 of them): speed (cm/s, NaN if
    dt <= 0), spike count and duration dt (s) -- v22's frame base."""
    dt = np.diff(t_us) * 1e-6
    with np.errstate(invalid='ignore', divide='ignore'):
        speed = np.hypot(np.diff(x_cm), np.diff(y_cm)) / dt
    speed[dt <= 0] = np.nan
    idx = np.clip(np.searchsorted(t_us, spike_ts, side='right') - 1, 0, len(t_us) - 2)
    counts = np.bincount(idx, minlength=len(t_us) - 1).astype(np.float64)
    return speed, counts, dt


def in_fit_mask(speed):
    """Frames in the fits: speed >= MIN_SPEED_CMS and, with SPEED_UPPER_PCTILE,
    <= that percentile of the moving speeds (ThetaVsSpeed dunn_split_file)."""
    moving = np.isfinite(speed) & (speed >= MIN_SPEED_CMS)
    if SPEED_UPPER_PCTILE is not None and moving.any():
        moving &= speed <= np.percentile(speed[moving], SPEED_UPPER_PCTILE)
    return moving


# %% ==================== Binned method (unsmoothed, regression) ====================

def speed_bin_index(speed):
    """0 = [4, 8), 1 = [8, 12), ... cm/s; every speed below MIN_SPEED_CMS -> -1."""
    k = np.floor((np.asarray(speed, dtype=float) - MIN_SPEED_CMS) / SPEED_BIN_WIDTH_CMS)
    return np.where(k < 0, -1, k).astype(int)


def poisson_rate_ci(n_spikes, time_s, level=0.95):
    """Exact (Garwood) Poisson interval of n spikes in time_s, as a rate (Hz)."""
    a = (1 - level) / 2
    n = np.asarray(n_spikes, dtype=float)
    lo = np.where(n > 0, chi2.ppf(a, 2 * n) / 2, 0.0)
    hi = chi2.ppf(1 - a, 2 * (n + 1)) / 2
    return lo / time_s, hi / time_s


def binned_table(speed, counts, dt):
    """One row per speed bin holding frames (immobile bin -1 included, not in
    the fit): frames, time, spikes, rate = spikes / time and its Poisson CI,
    median and centre speed, share of the moving frames, in_fit / sparse."""
    ok = np.isfinite(speed) & (dt > 0)
    s, c, d = speed[ok], counts[ok], dt[ok]
    fit = in_fit_mask(s)
    k = speed_bin_index(s)
    rows = []
    n_moving = int(fit.sum())
    for b in np.unique(k):
        sel = (k == b) & (fit if b >= 0 else np.ones_like(fit))
        if not sel.any():
            continue
        lo = 0.0 if b < 0 else MIN_SPEED_CMS + b * SPEED_BIN_WIDTH_CMS
        hi = MIN_SPEED_CMS if b < 0 else lo + SPEED_BIN_WIDTH_CMS
        n_fr, t_s, n_sp = int(sel.sum()), float(d[sel].sum()), float(c[sel].sum())
        frac = n_fr / n_moving if (b >= 0 and n_moving) else np.nan
        sparse = bool(b >= 0 and frac < MIN_BIN_FRAC)
        # moving, not sparse, no spike: dropped with DROP_ZERO_SPIKE_BINS
        zero = bool(b >= 0 and not sparse and n_sp == 0 and DROP_ZERO_SPIKE_BINS)
        rows.append({"bin": int(b), "bin_lo_cms": lo, "bin_hi_cms": hi, "centre": 0.5 * (lo + hi),
                     "median_speed": float(np.median(s[sel])), "n_frames": n_fr, "time_s": t_s,
                     "n_spikes": int(n_sp), "rate_hz": n_sp / t_s, "frac_frames": frac,
                     "in_fit": bool(b >= 0 and not sparse and not zero),
                     "sparse": sparse, "zero_spikes": zero})
    t = pd.DataFrame(rows, columns=["bin", "bin_lo_cms", "bin_hi_cms", "centre", "median_speed", "n_frames",
                                    "time_s", "n_spikes", "rate_hz", "frac_frames", "in_fit", "sparse",
                                    "zero_spikes"])
    if len(t):
        t["rate_ci_lo"], t["rate_ci_hi"] = poisson_rate_ci(t["n_spikes"], t["time_s"])
    return t


def binned_fit(t):
    """WLS of the kept bins' rate on their BIN_X speed, weights = frames per bin
    (ThetaVsSpeed dunn_fit)."""
    k = t[t["in_fit"]] if len(t) else t
    res = {"bin_beta1": np.nan, "bin_beta1_se": np.nan, "bin_intercept": np.nan, "bin_r2": np.nan,
           "bin_p": np.nan, "bin_n_bins": len(k), "bin_n_bins_sparse": int(t["sparse"].sum()) if len(t) else 0,
           "bin_n_bins_zero_spikes": int(t["zero_spikes"].sum()) if len(t) else 0,
           "bin_n_frames_zero_spikes": int(t.loc[t["zero_spikes"], "n_frames"].sum()) if len(t) else 0,
           "bin_n_frames_fit": int(k["n_frames"].sum()) if len(k) else 0,
           "bin_time_fit_s": float(k["time_s"].sum()) if len(k) else 0.0,
           "bin_n_spikes_fit": int(k["n_spikes"].sum()) if len(k) else 0,
           "bin_fit_speed_min": np.nan, "bin_fit_speed_max": np.nan, "bin_note": ""}
    if len(k) < MIN_FIT_BINS:
        res["bin_note"] = f"{len(k)} speed bin(s) kept < {MIN_FIT_BINS}"
        return res
    if k[BIN_X].nunique() < 2:
        res["bin_note"] = "no spread in bin speed"
        return res
    lr = wls_linregress(k[BIN_X], k["rate_hz"], k["n_frames"])
    res.update(bin_beta1=lr["slope"], bin_beta1_se=lr["slope_se"], bin_intercept=lr["intercept"],
               bin_r2=lr["r2"], bin_p=lr["pvalue"],
               bin_fit_speed_min=float(k[BIN_X].min()), bin_fit_speed_max=float(k[BIN_X].max()))
    return res


# %% ==================== Instantaneous method (smoothed, Pearson) ==================

def inst_series(speed, counts, dt):
    """v22's smoothed per-frame series (length n): speed and rate = counts / dt,
    padded with the last interval, Gaussian-smoothed with sigma SMOOTH_S
    (pc._smooth_1d, NaN-safe)."""
    with np.errstate(invalid='ignore', divide='ignore'):
        fr = counts / dt
    fr[dt <= 0] = np.nan
    speed_p, fr_p = np.append(speed, speed[-1]), np.append(fr, fr[-1])
    sigma = max(SMOOTH_S * FPS, 1e-6)
    return (pc._smooth_1d(speed_p, np.isfinite(speed_p), sigma),
            pc._smooth_1d(fr_p, np.isfinite(fr_p), sigma))


def inst_fit(speed_s, fr_s):
    """Pearson r (and p) of the smoothed frames with smoothed speed in the fit;
    OLS line through the same frames for the figure."""
    sel = in_fit_mask(speed_s) & np.isfinite(fr_s)
    n_zero = int((sel & (fr_s <= 0)).sum())
    if DROP_ZERO_RATE_FRAMES:
        sel &= fr_s > 0          # frames with no firing (smoothed rate 0) left out
    res = {"inst_r": np.nan, "inst_r2": np.nan, "inst_p": np.nan, "inst_slope": np.nan,
           "inst_intercept": np.nan, "inst_n_frames": int(sel.sum()),
           "inst_n_frames_zero_rate": n_zero,
           "inst_fit_speed_min": np.nan, "inst_fit_speed_max": np.nan, "inst_note": ""}
    if sel.sum() < MIN_INST_POINTS:
        res["inst_note"] = f"{int(sel.sum())} frame(s) in the fit < {MIN_INST_POINTS}"
        return res, sel
    sv, yv = speed_s[sel], fr_s[sel]
    if np.std(sv) == 0 or np.std(yv) == 0:
        res["inst_note"] = "no variance in speed or rate"
        return res, sel
    r, p = pearsonr(sv, yv)
    lr = wls_linregress(sv, yv)
    res.update(inst_r=float(r), inst_r2=float(r) ** 2, inst_p=float(p), inst_slope=lr["slope"],
               inst_intercept=lr["intercept"], inst_fit_speed_min=float(sv.min()),
               inst_fit_speed_max=float(sv.max()))
    return res, sel


# %% ==================== Classification ============================================

def classify(row):
    """(speed_cell, class) from the two tests (see the module header)."""
    b_ok, i_ok = np.isfinite(row["bin_p"]), np.isfinite(row["inst_p"])
    if not (b_ok and i_ok):
        return "not fitted", "Not fitted"
    b_sig, i_sig = row["bin_p"] < ALPHA, row["inst_p"] < ALPHA
    if b_sig and i_sig:
        same = np.sign(row["bin_beta1"]) == np.sign(row["inst_r"])
        if same:
            return True, "Speed cell, positive" if row["bin_beta1"] > 0 else "Speed cell, negative"
        if REQUIRE_SAME_SIGN:
            return False, "Both sig., opposite signs"
        return True, "Speed cell, opposite signs"
    if b_sig:
        return False, "Binned only"
    if i_sig:
        return False, "Instantaneous only"
    return False, "Neither"


# %% ==================== Per-cell figure ===========================================

def _fmt_p(p):
    return "n/a" if not np.isfinite(p) else (f"{p:.1e}" if p < 1e-3 else f"{p:.3f}")


def plot_cell(out_path, head, tbl, bfit, ifit, t_us, speed_s, fr_s, sel_inst, cls):
    """1 x 3 figure: binned regression | instantaneous scatter | time series."""
    fig = Figure(figsize=(18, 5.0))
    FigureCanvasAgg(fig)
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.45], wspace=0.38)

    # ---- binned method ----
    ax = fig.add_subplot(gs[0, 0])
    axo = ax.twinx()
    if len(tbl):
        axo.bar(tbl["centre"].to_numpy(dtype=float), tbl["time_s"].to_numpy(dtype=float), width=0.85 * SPEED_BIN_WIDTH_CMS, color='0.92',
                edgecolor='0.8', linewidth=0.5)
    axo.set_ylabel("time in bin (s)", color='0.5', fontsize=9)
    axo.tick_params(axis='y', colors='0.5', labelsize=8)
    ax.set_zorder(axo.get_zorder() + 1)
    ax.patch.set_visible(False)
    for part, color in ((tbl[tbl["bin"] < 0], IMMOBILE_COLOR), (tbl[tbl["sparse"]], SPARSE_COLOR),
                        (tbl[tbl["zero_spikes"]], ZERO_COLOR), (tbl[tbl["in_fit"]], BOX_COLOR)):
        if len(part):
            # numpy arrays, not Series: a 1-row Series makes matplotlib call float() on it
            # (pandas FutureWarning, a TypeError in later pandas)
            y = part["rate_hz"].to_numpy(dtype=float)
            yerr = np.vstack([y - part["rate_ci_lo"].to_numpy(dtype=float),
                              part["rate_ci_hi"].to_numpy(dtype=float) - y])
            ax.errorbar(part[BIN_X].to_numpy(dtype=float), y, yerr=yerr,
                        fmt='o', ms=6, color=color, mec='black', mew=0.6, elinewidth=1.2, capsize=2.5, zorder=3)
    b_sig = np.isfinite(bfit["bin_p"]) and bfit["bin_p"] < ALPHA
    if np.isfinite(bfit["bin_beta1"]):
        xs = np.array([bfit["bin_fit_speed_min"], bfit["bin_fit_speed_max"]])
        ax.plot(xs, bfit["bin_intercept"] + bfit["bin_beta1"] * xs, color=FIT_SIG_COLOR if b_sig else FIT_NS_COLOR,
                lw=2.5, zorder=4, solid_capstyle='round')
        ax.set_title(f"Binned, unsmoothed: WLS regression\nβ₁ = {bfit['bin_beta1']:.3g} Hz per cm/s,  "
                     f"R² = {bfit['bin_r2']:.2f},  p = {_fmt_p(bfit['bin_p'])}{'  *' if b_sig else ''}",
                     fontsize=10)
    else:
        ax.set_title(f"Binned, unsmoothed: not fitted\n({bfit['bin_note']})", fontsize=10)
    ax.axvline(MIN_SPEED_CMS, color='0.45', ls=':', lw=1)
    ax.set_xlabel("Speed (cm s⁻¹)" + (" — bin median" if BIN_X == 'median_speed' else " — bin centre"))
    ax.set_ylabel("Firing rate (Hz) = spikes / time in bin")
    ax.set_ylim(bottom=0)
    ax.set_xlim(0, (tbl["bin_hi_cms"].max() if len(tbl) else MIN_SPEED_CMS) + 1)

    # ---- instantaneous method ----
    ax2 = fig.add_subplot(gs[0, 1])
    ok = np.isfinite(speed_s) & np.isfinite(fr_s)
    out = ok & ~sel_inst
    ax2.scatter(speed_s[out], fr_s[out], s=2, color=IMMOBILE_COLOR, alpha=0.3, linewidths=0, rasterized=True)
    ax2.scatter(speed_s[sel_inst], fr_s[sel_inst], s=2, color='black', alpha=0.3, linewidths=0, rasterized=True)
    i_sig = np.isfinite(ifit["inst_p"]) and ifit["inst_p"] < ALPHA
    if np.isfinite(ifit["inst_r"]):
        xs = np.array([ifit["inst_fit_speed_min"], ifit["inst_fit_speed_max"]])
        ax2.plot(xs, ifit["inst_intercept"] + ifit["inst_slope"] * xs, color=FIT_SIG_COLOR if i_sig else FIT_NS_COLOR,
                 lw=2.5, zorder=4, solid_capstyle='round')
        ax2.set_title(f"Instantaneous, smoothed (σ = {SMOOTH_S:g} s): Pearson\n"
                      f"r = {ifit['inst_r']:.3f},  p = {_fmt_p(ifit['inst_p'])},  n = {ifit['inst_n_frames']} "
                      f"frames{'  *' if i_sig else ''}", fontsize=10)
    else:
        ax2.set_title(f"Instantaneous: not fitted\n({ifit['inst_note']})", fontsize=10)
    ax2.axvline(MIN_SPEED_CMS, color='0.45', ls=':', lw=1)
    ax2.set_xlabel("Smoothed speed (cm s⁻¹)")
    ax2.set_ylabel("Smoothed firing rate (Hz)")
    ax2.set_xlim(left=0)
    ax2.set_ylim(bottom=0)

    # ---- time series ----
    ax3 = fig.add_subplot(gs[0, 2])
    ts = (t_us - t_us[0]) * 1e-6
    ax3.plot(ts, speed_s, color='tab:blue', lw=0.5)
    ax3.axhline(MIN_SPEED_CMS, color='tab:blue', ls=':', lw=0.8)
    ax3.set_xlabel("Time (s)")
    ax3.set_ylabel("Smoothed speed (cm s⁻¹)", color='tab:blue')
    ax3.tick_params(axis='y', labelcolor='tab:blue')
    ax3b = ax3.twinx()
    ax3b.plot(ts, fr_s, color='tab:orange', lw=0.5)
    ax3b.set_ylabel("Smoothed firing rate (Hz)", color='tab:orange')
    ax3b.tick_params(axis='y', labelcolor='tab:orange')
    ax3.set_xlim(ts[0], ts[-1])
    ax3.set_title("Smoothed speed and firing rate", fontsize=10)

    for a in (ax, ax2):
        a.spines[['top', 'right']].set_visible(False)

    fig.suptitle(f"{head}\n{cls}", fontsize=11, y=1.04, color=CLASS_COLOR.get(cls, 'black')
                 if cls in SPEED_CELL_CLASSES else 'black', weight='bold' if cls in SPEED_CELL_CLASSES else 'normal')
    handles = [Line2D([], [], ls='', marker='o', mfc=BOX_COLOR, mec='k', label='bin in the fit'),
               Line2D([], [], ls='', marker='o', mfc=SPARSE_COLOR, mec='k',
                      label=f'sparse bin (< {100 * MIN_BIN_FRAC:g}% of moving frames), dropped'),
               *([Line2D([], [], ls='', marker='o', mfc=ZERO_COLOR, mec='k', label='bin with 0 spikes, dropped')]
                 if DROP_ZERO_SPIKE_BINS else []),
               Line2D([], [], ls='', marker='o', mfc=IMMOBILE_COLOR, mec='k',
                      label=f'< {MIN_SPEED_CMS:g} cm/s' + (' or rate 0' if DROP_ZERO_RATE_FRAMES else '')
                            + ', not in the fits'),
               Patch(facecolor='0.92', edgecolor='0.8', label='time in bin'),
               Line2D([], [], color=FIT_SIG_COLOR, lw=2.5, label=f'significant (p < {ALPHA:g})'),
               Line2D([], [], color=FIT_NS_COLOR, lw=2.5, label='not significant')]
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, 0.0), ncol=4, frameon=False, fontsize=8.5)
    fig.text(0.5, -0.11, "\n".join(textwrap.fill(s, 230) for s in method_lines()), ha='center', va='top',
             fontsize=8, linespacing=1.4)
    fig.savefig(out_path, dpi=FIG_DPI, bbox_inches='tight', pad_inches=0.15)


def method_lines():
    up = "no upper speed cut" if SPEED_UPPER_PCTILE is None else \
        f"frames above the cell's {SPEED_UPPER_PCTILE:g}th percentile of moving speed dropped"
    same = " with the same sign" if REQUIRE_SAME_SIGN else ""
    return [
        f"Binned (no smoothing): per tracking frame (1/{FPS:g} s), speed of the cleaned position (jump removal + "
        f"Gaussian σ = {pc.POS_SMOOTH_SIGMA_SMP:g} frames on x/y) and its spike count. Frames ≥ {MIN_SPEED_CMS:g} "
        f"cm/s ({up}) in {SPEED_BIN_WIDTH_CMS:g} cm/s bins from {MIN_SPEED_CMS:g} cm/s; bin rate = spikes / time "
        f"(95% Poisson CI); bins with < {100 * MIN_BIN_FRAC:g}% of the moving frames dropped"
        + ("; bins with 0 spikes dropped" if DROP_ZERO_SPIKE_BINS else "") + f"; ≥ {MIN_FIT_BINS} bins. "
        f"Line: weighted least squares of bin rate on the bin's {BIN_X.replace('_', ' ')} (weights = frames per bin); "
        f"p = t-test of β₁ = 0.",
        f"Instantaneous: per-frame speed and firing rate (spikes / frame duration), each Gaussian-smoothed with σ = "
        f"{SMOOTH_S:g} s; frames with smoothed speed ≥ {MIN_SPEED_CMS:g} cm/s"
        + (" and smoothed rate > 0" if DROP_ZERO_RATE_FRAMES else "") + " (black) in the test; Pearson r and its "
        f"parametric p (no shuffle); line = OLS through the same frames.",
        f"Speed cell: binned p < {ALPHA:g} and instantaneous p < {ALPHA:g}{same}.",
    ]


# %% ==================== Driver per unit ===========================================

def analyse_unit(session, unit, track_cache, per_cell_dir):
    """Both methods for one unit -> (row dict, bin table)."""
    dirpath = os.path.join(ROOT_DIR, session)
    parts = os.path.normpath(session).split(os.sep)
    row = {"session": session, "unit": unit, "animal": parts[0], "arena": parts[1] if len(parts) > 1 else ""}
    csv_path = find_tracking_csv(dirpath)
    if csv_path is None:
        row["error"] = "no single _cm.csv tracking file"
        return row, None
    if csv_path not in track_cache:
        track_cache.clear()          # units are in session order: keep one session
        track_cache[csv_path] = load_tracking(csv_path)
    x, y, t = track_cache[csv_path]
    if len(t) < 3:
        row["error"] = "fewer than 3 tracking frames"
        return row, None
    spikes = load_spikes(os.path.join(dirpath, unit), t)
    row.update(n_spikes=len(spikes), session_duration_s=(t[-1] - t[0]) * 1e-6)
    if not len(spikes):
        row["error"] = "no spikes"
        return row, None

    speed, counts, dt = frame_intervals(x, y, t, spikes)
    tbl = binned_table(speed, counts, dt)
    bfit = binned_fit(tbl)
    speed_s, fr_s = inst_series(speed, counts, dt)
    ifit, sel = inst_fit(speed_s, fr_s)
    row.update(bfit)
    row.update(ifit)
    row["speed_cell"], row["class"] = classify(row)
    row["direction"] = ("positive" if row["class"] == "Speed cell, positive" else
                        "negative" if row["class"] == "Speed cell, negative" else
                        "opposite signs" if "opposite" in row["class"] else "")

    if MAKE_PER_CELL_FIGURES:
        name = f"{session.replace(os.sep, '_')}_{os.path.splitext(unit)[0]}.png"
        head = f"{row['animal']}  —  {session}  —  {unit}"
        plot_cell(per_cell_dir / name, head, tbl, bfit, ifit, t, speed_s, fr_s, sel, row["class"])
    return row, tbl.assign(session=session, unit=unit)


# %% ==================== Summary ===================================================

def summary_table(cells):
    """Counts per group: all cells, place cells (v22), per animal, per arena."""
    groups = [("All units", cells)]
    if "place_cell" in cells.columns:
        groups.append(("Place cells (v22)", cells[cells["place_cell"] == True]))    # noqa: E712
    groups += [(f"Animal {a}", g) for a, g in cells.groupby("animal")]
    groups += [(f"Arena {a}", g) for a, g in cells.groupby("arena")]
    rows = []
    for name, g in groups:
        fitted = g[g["class"] != "Not fitted"]
        r = {"group": name, "n_units": len(g), "n_fitted": len(fitted)}
        for cls, _c in CLASSES:
            n = int((g["class"] == cls).sum())
            r[f"n_{cls}"] = n
            r[f"pct_{cls}"] = 100 * n / len(fitted) if len(fitted) and cls != "Not fitted" else np.nan
        n_sc = int((g["speed_cell"] == True).sum())     # noqa: E712
        r["n_speed_cells"] = n_sc
        r["pct_speed_cells_of_fitted"] = 100 * n_sc / len(fitted) if len(fitted) else np.nan
        r["n_binned_sig"] = int((fitted["bin_p"] < ALPHA).sum())
        r["n_binned_sig_pos"] = int(((fitted["bin_p"] < ALPHA) & (fitted["bin_beta1"] > 0)).sum())
        r["n_inst_sig"] = int((fitted["inst_p"] < ALPHA).sum())
        r["n_inst_sig_pos"] = int(((fitted["inst_p"] < ALPHA) & (fitted["inst_r"] > 0)).sum())
        r["bin_beta1_median"] = fitted["bin_beta1"].median()
        r["inst_r_median"] = fitted["inst_r"].median()
        rows.append(r)
    return pd.DataFrame(rows)


def plot_summary(cells, out_path):
    """% of fitted units per class (stacked bars per group) + binned beta1 vs instantaneous r."""
    used = [(c, col) for c, col in CLASSES if c != "Not fitted" and (cells["class"] == c).any()]
    groups = [("All", cells)]
    if "place_cell" in cells.columns:
        groups.append(("Place\ncells", cells[cells["place_cell"] == True]))   # noqa: E712
    groups += [(a, g) for a, g in cells.groupby("animal")]
    groups += [(a, g) for a, g in cells.groupby("arena")]

    fig = Figure(figsize=(17, 6.2))
    FigureCanvasAgg(fig)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.7, 1], wspace=0.25)
    ax = fig.add_subplot(gs[0, 0])
    for i, (name, g) in enumerate(groups):
        f = g[g["class"] != "Not fitted"]
        n = len(f)
        bottom = 0.0
        for cls, color in used:
            pct = 100 * (f["class"] == cls).sum() / n if n else 0
            if pct > 0:
                ax.bar(i, pct, bottom=bottom, width=0.72, color=color, edgecolor='white', linewidth=1)
                if pct >= 5:
                    ax.text(i, bottom + pct / 2, f"{pct:.0f}%\n({int((f['class'] == cls).sum())})", ha='center',
                            va='center', fontsize=7.5, color='white' if cls in SPEED_CELL_CLASSES else '0.15')
            bottom += pct
        ax.text(i, 101.5, f"n = {n}", ha='center', va='bottom', fontsize=8, color='0.3')
    n_g = len(groups)
    n_head = 2 if "place_cell" in cells.columns else 1
    n_an = cells["animal"].nunique()
    for xv in (n_head - 0.5, n_head + n_an - 0.5):
        ax.axvline(xv, color='0.6', lw=0.8, ls='--')
    ax.set_xticks(range(n_g))
    ax.set_xticklabels([g[0] for g in groups], fontsize=9)
    ax.set_ylim(0, 108)
    ax.set_ylabel("% of fitted units")
    ax.set_title("Speed correlation per unit (columns: all | animals | arenas)", fontsize=11, weight='bold')
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(handles=[Patch(color=c, label=cl) for cl, c in used], loc='upper center',
              bbox_to_anchor=(0.5, -0.08), ncol=min(4, len(used)), frameon=False, fontsize=8.5)

    ax2 = fig.add_subplot(gs[0, 1])
    f = cells[cells["class"] != "Not fitted"]
    for cls, color in used:
        g = f[f["class"] == cls]
        ax2.scatter(g["inst_r"], g["bin_beta1"], s=22, color=color, edgecolor='0.3', linewidth=0.4,
                    label=cls, zorder=3 if cls in SPEED_CELL_CLASSES else 2)
    ax2.axhline(0, color='0.5', lw=0.8)
    ax2.axvline(0, color='0.5', lw=0.8)
    ax2.set_xlabel("Instantaneous Pearson r (smoothed)")
    ax2.set_ylabel("Binned regression β₁ (Hz per cm/s, unsmoothed)")
    ax2.set_title("Binned slope vs. instantaneous r", fontsize=11, weight='bold')
    ax2.spines[['top', 'right']].set_visible(False)

    n_sc = int((cells["speed_cell"] == True).sum())       # noqa: E712
    lines = [f"{n_sc} of {len(f)} fitted units are speed cells ({100 * n_sc / max(len(f), 1):.1f}%); "
             f"{int((cells['class'] == 'Not fitted').sum())} units not fitted."] + method_lines()
    fig.text(0.5, -0.12, "\n".join(textwrap.fill(s, 220) for s in lines), ha='center', va='top', fontsize=8,
             linespacing=1.45)
    fig.suptitle("Speed modulation of firing: binned regression (unsmoothed) and instantaneous Pearson test "
                 "(smoothed), no shuffle", fontsize=12, weight='bold')
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)


# %% ==================== Statistics across conditions ==============================
# Same comparisons, tests and plot style as ArenaSessionType_StatsComparison_v21 (imported
# as `st`, unchanged): session types within each arena, arena types, animal-controlled
# arena types, animal IDs and all cells pooled. Continuous metrics: Kruskal-Wallis +
# Holm-corrected Mann-Whitney U (or v21's nested LMM, STATS_CONTINUOUS_TEST); yes/no and
# class outcomes: chi-square + Holm-corrected pairwise chi-square.

_STATS = {}          # the imported module and its plot style (rcParams), loaded once

DIRECTIONS = ['positive', 'negative', 'opposite signs', 'non-speed']
DIRECTION_COLOR = {'positive': CLASS_COLOR["Speed cell, positive"],
                   'negative': CLASS_COLOR["Speed cell, negative"],
                   'opposite signs': CLASS_COLOR["Speed cell, opposite signs"],
                   'non-speed': '#7F7F7F'}
CLASS_DIRECTION = {"Speed cell, positive": 'positive', "Speed cell, negative": 'negative',
                   "Speed cell, opposite signs": 'opposite signs'}
FITTED_CLASSES = [c for c, _col in CLASSES if c != "Not fitted"]

# STATS_CRITERIA: what counts as a speed cell, where the results go and what is compared.
#   speed_col / dir_col : stats_cells columns (yes/no; positive / negative / [opposite
#                         signs] / non-speed; None where the method(s) were not fitted)
SPEED_CRITERIA = {
    'Both': dict(subdir='', name='both tests', short='both', speed_col='is_speed_cell', dir_col='speed_direction',
                 directions=[d for d in DIRECTIONS if not (REQUIRE_SAME_SIGN and d == 'opposite signs')],
                 categorical=STATS_CATEGORICAL, class_plot=True,
                 denominator='fitted cells (both methods fitted)'),
    'Bin':  dict(subdir='Bin', name='binned regression alone', short='binned', speed_col='bin_speed_cell',
                 dir_col='bin_direction', directions=['positive', 'negative', 'non-speed'],
                 categorical={'bin_speed_cell': f'Speed cells by the binned regression alone, p < {ALPHA:g} '
                                                f'(% of cells with a binned fit)'},
                 class_plot=False, denominator='cells with a binned fit; direction = sign of bin_beta1'),
    'Inst': dict(subdir='Inst', name='instantaneous Pearson test alone', short='Pearson', speed_col='inst_speed_cell',
                 dir_col='inst_direction', directions=['positive', 'negative', 'non-speed'],
                 categorical={'inst_speed_cell': f'Speed cells by the instantaneous Pearson test alone, '
                                                 f'p < {ALPHA:g} (% of cells with an instantaneous fit)'},
                 class_plot=False, denominator='cells with an instantaneous fit; direction = sign of inst_r'),
}


def _stats_module():
    """ArenaSessionType_StatsComparison_v21 and the rcParams its import sets. The import
    changes matplotlib's global style (Arial, bold labels, no top/right spines); that is
    undone at once, and the style is applied only while the statistics are plotted
    (run_stats), so the per-cell figures keep their own look."""
    if not _STATS:
        before = {k: str(v) for k, v in matplotlib.rcParams.items()}
        with matplotlib.rc_context():
            st = importlib.import_module(STATS_MODULE_NAME)
            rc = {k: v for k, v in matplotlib.rcParams.items()
                  if k != 'backend' and str(v) != before.get(k)}
        _patch_stats_module(st)
        _STATS.update(st=st, rc=rc)
    _STATS['st'].CONTINUOUS_TEST = STATS_CONTINUOUS_TEST
    return _STATS['st'], _STATS['rc']


def _patch_stats_module(st):
    """Point markers of the speed metrics in v21's box plots, as its speed-score plot, from
    the 'speed_mark' column (the criterion's direction, run_speed_comparison):
    ^ positive speed cell, v negative, D opposite signs, X not a speed cell (the fill
    stays the cell's shade, darker = higher spatial information)."""
    markers = {'positive': st.MARKER_P, 'negative': st.MARKER_N, 'opposite signs': 'D'}
    orig = st._point_styles

    def point_styles(metric_col, sub, group, shades):
        styles = orig(metric_col, sub, group, shades)
        if metric_col not in STATS_CONTINUOUS or 'speed_mark' not in sub.columns:
            return styles
        return [(face, markers.get(c, st.MARKER_FAIL)) for (face, _m), c in zip(styles, sub['speed_mark'])]

    st._point_styles = point_styles
    for col in STATS_CONTINUOUS:
        st.SIGNIFICANCE_METRICS.add(col)


def _set_marker_legend(st, crit):
    """Marker legend of the speed metrics' box plots for criterion `crit`."""
    marks = {'positive': st.MARKER_P, 'negative': st.MARKER_N, 'opposite signs': 'D'}
    legend = [(marks[d], f'{d} speed cell ({crit["short"]})') for d in crit['directions'] if d in marks]
    legend.append((st.MARKER_FAIL, 'not a speed cell'))
    for col in STATS_CONTINUOUS:
        st._SIGNIFICANCE_LEGENDS[col] = legend


def _tri(ok, value):
    """True / False where `ok`, else None (not counted in the % outcomes)."""
    return [bool(v) if o else None for o, v in zip(ok, value)]


def stats_cells(st, cells):
    """The cells to compare (STATS_POPULATION), with the yes/no and class columns and v21's
    group columns (arena_type, session_type, animal, rec_day, cell_id, animal_id,
    all_cells). 'sir' (point shade) is taken from PC_WORKBOOK if missing."""
    df = cells.copy()
    if 'sir' not in df.columns:
        full = pd.read_excel(PC_WORKBOOK, sheet_name='Full')
        if 'sir' in full.columns:
            df = df.merge(full[['session', 'unit', 'sir']].drop_duplicates(['session', 'unit']),
                          on=['session', 'unit'], how='left')
    if STATS_POPULATION == 'place_cells':
        df = df[df['place_cell'].apply(st._to_bool)]
    elif STATS_POPULATION != 'all_units':
        raise ValueError(f"STATS_POPULATION must be 'place_cells' or 'all_units', got {STATS_POPULATION!r}")
    fitted = (df['class'] != "Not fitted").to_numpy()
    bin_p = pd.to_numeric(df['bin_p'], errors='coerce').to_numpy(dtype=float)
    inst_p = pd.to_numeric(df['inst_p'], errors='coerce').to_numpy(dtype=float)
    df['is_speed_cell'] = _tri(fitted, df['class'].isin(SPEED_CELL_CLASSES))
    df['bin_sig'] = _tri(fitted, bin_p < ALPHA)
    df['inst_sig'] = _tri(fitted, inst_p < ALPHA)
    df['speed_direction'] = [CLASS_DIRECTION.get(c, 'non-speed') if f else None
                             for c, f in zip(df['class'], fitted)]
    # each method by itself ('Bin' / 'Inst'): of the cells that method was fitted for
    for tag, p, score in (('bin', bin_p, 'bin_beta1'), ('inst', inst_p, 'inst_r')):
        ok = np.isfinite(p)
        sig = ok & (p < ALPHA)
        s = pd.to_numeric(df[score], errors='coerce').to_numpy(dtype=float)
        df[f'{tag}_speed_cell'] = _tri(ok, sig)
        df[f'{tag}_direction'] = [None if not o else 'non-speed' if not g else
                                  'positive' if v > 0 else 'negative' for o, g, v in zip(ok, sig, s)]
    for col in STATS_CONTINUOUS:
        df[col] = pd.to_numeric(df[col], errors='coerce')
    return st._tag_groups(df, 'unit(s) (speed analysis)')


def compare_nominal(st, df, col, cats, label, grp):
    """Groups x categories chi-square of `col` (one of `cats` per row) with Holm-corrected
    pairwise chi-square tests (v21's _chi_square_tests). Returns (desc, omnibus, posthoc)."""
    sub = df[df[grp.col].isin(grp.order) & df[col].isin(cats)]
    present = [g for g in grp.order if (sub[grp.col] == g).any()]
    table = [[int(((sub[grp.col] == g) & (sub[col] == c)).sum()) for c in cats] for g in present]
    omni, post_rows = (st._chi_square_tests(table, present, st.ccs.repetition_summary(sub, grp.col))
                       if len(present) >= 2 else (None, []))
    rows = []
    for g, counts in zip(present, table):
        n = sum(counts)
        r = {'metric': label, grp.col: g, 'n': n}
        for c, k in zip(cats, counts):
            r[f'n_{c}'] = k
            r[f'pct_{c}'] = 100.0 * k / n
        rows.append(r)
    omnibus = {'metric': label, 'n_groups': len(present),
               'groups': ', '.join(f'{g} (n={r["n"]})' for g, r in zip(present, rows))}
    if omni is None:
        omnibus.update({'test': 'insufficient data', 'statistic': np.nan, 'p_value': np.nan,
                        'dof': np.nan, 'significant': False})
        return pd.DataFrame(rows), omnibus, pd.DataFrame()
    omnibus.update(omni)
    omnibus['significant'] = bool(pd.notna(omni['p_value']) and omni['p_value'] < ALPHA)
    return (pd.DataFrame(rows), omnibus,
            pd.DataFrame([{'metric': label, **r} for r in post_rows]))


def _nominal_stats_lines(st, desc, omnibus, posthoc, cats, grp):
    lines = [f'{st._label(r[grp.col])} (n={int(r["n"])}): '
             + ', '.join(f'{c} {int(r[f"n_{c}"])} ({r[f"pct_{c}"]:.1f} %)' for c in cats if r[f'n_{c}'] > 0)
             for _, r in desc.iterrows()]
    return st._with_tests(lines, omnibus, posthoc, grp)


def plot_nominal(st, df, col, cats, colors, title, out_path, grp, stats_lines=None, posthoc_df=None,
                 ylabel='% of fitted cells'):
    """Stacked % bars of `col` per group (v21's speed-direction plot, any categories);
    % written in segments of >= 3 %."""
    present, ns, pcts = [], [], []
    for g in grp.order:
        v = df.loc[df[grp.col] == g, col]
        v = v[v.isin(cats)]
        if len(v):
            present.append(g)
            ns.append(len(v))
            pcts.append([100.0 * (v == c).sum() / len(v) for c in cats])
    if not present:
        return
    pcts = np.array(pcts)
    used = [i for i in range(len(cats)) if pcts[:, i].sum() > 0]
    fig_w = st._bar_fig_width(len(present))
    ncol = 1 if fig_w < 4 else 2
    stats_lines = st._wrap_stats(stats_lines, fig_w)
    fig, ax, ax_info = st._new_fig((fig_w, 5.5), legend_rows=int(np.ceil(len(used) / ncol)),
                                   stats_lines=stats_lines)
    pos = np.arange(len(present))
    bottom = np.zeros(len(present))
    for i in used:
        bars = ax.bar(pos, pcts[:, i], bottom=bottom, color=colors[cats[i]], label=cats[i],
                      edgecolor=st.BAR_EDGE, linewidth=st.BAR_EDGE_LW, width=st.BAR_WIDTH, zorder=2)
        st.plu.label_bars(ax, bars, values=[p if p >= 3 else np.nan for p in pcts[:, i]],
                          inside=True, fontsize=st.BAR_PCT_FS)
        bottom += pcts[:, i]
    ax.set_xticks(pos)
    ax.set_xticklabels([f'{st._label(g)}\n(n={n})' for g, n in zip(present, ns)])
    ax.set_ylabel(ylabel, fontsize=st.FS_LABEL, labelpad=8)
    st._set_percent_ylim(ax, dict(zip(present, pos)), posthoc_df, 100)
    st._set_title(ax, st._titled(title, grp))
    st._style_axes(ax)
    handles, labels = ax.get_legend_handles_labels()
    ax_info.legend(handles, labels, loc='upper center', fontsize=st.FS_LEGEND, ncol=ncol)
    st._draw_stats(ax_info, stats_lines)
    fig.tight_layout()
    st._save(fig, out_path)


def run_speed_comparison(st, grp, df, plots_dir, crit):
    """Every speed metric compared across the groups of `grp` (`df` already restricted to
    the cells to compare), speed cells as defined by criterion `crit` (SPEED_CRITERIA):
    box plots + histograms of STATS_CONTINUOUS (all fitted cells, then the criterion's
    speed cells only), % bars of its yes/no outcomes, stacked bars of its speed direction
    (and, for 'Both', of the class). Returns {table name: table}."""
    df = df.assign(speed_mark=df[crit['dir_col']])     # point markers (_patch_stats_module)
    name = (grp.title or grp.noun.capitalize()) + f' [speed cell: {crit["name"]}]'
    what = (f'comparing {grp.noun}: {[st._label(g) for g in grp.order]}' if grp.tests
            else f'{", ".join(grp.order)} pooled, no tests')
    print(f'\n{"=" * 70}\n{name} -- {what}\n{"=" * 70}')
    print(df[grp.col].value_counts().reindex(grp.order).fillna(0).astype(int).to_string())
    if not len(df):
        print('No cells; skipping.')
        return {}
    shade = st.cell_shades(df) if 'sir' in df.columns and df['sir'].notna().any() else None
    grp = replace(grp, shade=shade)
    os.makedirs(plots_dir, exist_ok=True)
    hist_dir = os.path.join(plots_dir, 'Histograms')
    os.makedirs(hist_dir, exist_ok=True)
    tables = {}

    # continuous: all cells, then speed cells only
    sc = df[df[crit['speed_col']] == True]      # noqa: E712
    sc_metrics = {c: f'{lab} (speed cells, {crit["name"]})' for c, lab in STATS_CONTINUOUS.items()}
    for tag, prefix, sub, metrics in (('', 'Speed', df, STATS_CONTINUOUS),
                                      ('SC_', 'SpeedCells', sc, sc_metrics)):
        d, o, p = st.run_all_comparisons(sub, metrics, prefix, grp, plots_dir)
        tables.update({f'{tag}Desc': d, f'{tag}Omnibus': o, f'{tag}PostHoc': p})
        for col, lab in metrics.items():
            if sub[col].notna().any():
                st.plot_histogram_by_group(sub, col, lab, os.path.join(hist_dir, f'Hist_{prefix}_{col}.png'), grp)

    # yes / no outcomes
    cd, co, cp = [], [], []
    for col, lab in crit['categorical'].items():
        d, o, p = st.compare_categorical(df, col, lab, grp)
        cd.append(d)
        co.append(o)
        cp.append(p)
        st.plot_categorical(df, col, lab, os.path.join(plots_dir, f'Categorical_{col}.png'), grp,
                            stats_lines=st._categorical_stats_lines(d, o, p, grp), posthoc_df=p,
                            ylabel='% of fitted cells')
    tables.update({'CatDesc': st._concat_tables(cd), 'CatOmnibus': pd.DataFrame(co),
                   'CatPostHoc': st._concat_tables(cp)})

    # speed direction (+ full class for 'Both')
    nominal = [('Dir', crit['dir_col'], crit['directions'], DIRECTION_COLOR,
                f'Speed-cell direction ({crit["name"]})')]
    if crit['class_plot']:
        nominal.append(('Class', 'class', FITTED_CLASSES, CLASS_COLOR, 'Speed-test outcome per cell'))
    for tag, col, cats, colors, title in nominal:
        label = f'{title} (% of fitted cells)'
        d, o, p = compare_nominal(st, df, col, cats, label, grp)
        plot_nominal(st, df, col, cats, colors, title, os.path.join(plots_dir, f'Categorical_{col}.png'), grp,
                     stats_lines=_nominal_stats_lines(st, d, o, p, cats, grp), posthoc_df=p)
        tables.update({f'{tag}_Desc': d, f'{tag}_Omnibus': pd.DataFrame([o]), f'{tag}_PostHoc': p})

    if grp.tests:
        st._print_significant(st._concat_tables([tables['Omnibus'], tables['SC_Omnibus']]),
                              f'{name}, continuous', 60, 16)
        st._print_significant(st._concat_tables([tables[k] for k in ('CatOmnibus', 'Dir_Omnibus',
                                                                     'Class_Omnibus') if k in tables]),
                              f'{name}, % outcomes', 70, 32)
    print(f'Plots saved to {plots_dir}')
    return tables


def run_speed_animal_controlled(st, df, out_dir, crit):
    """Level 3 (v21 run_animal_controlled): each ANIMAL_CONTROLLED_COMPARISONS entry compares
    its arenas with only its animals' cells; every plot is saved with the comparisons side
    by side (shared y-range), each with its own statistics (not tested against each other).
    Tables also in out_dir/AnimalControlled_Stats.xlsx."""
    out = {}
    names = list(st.ANIMAL_CONTROLLED_COMPARISONS)
    with tempfile.TemporaryDirectory() as tmp:
        dirs = [os.path.join(tmp, n) for n in names]
        with st.plu.shared_y_axes(dirs):
            for name, d in zip(names, dirs):
                animals, arenas = st.ANIMAL_CONTROLLED_COMPARISONS[name]
                grp = st.animal_controlled_grouping(animals, arenas)
                wanted = {a.lower() for a in animals}
                sel = df[df['animal'].astype(str).str.lower().isin(wanted) & df['arena_type'].isin(grp.order)]
                print(f'\n{name}: cells per animal and arena')
                print(pd.crosstab(sel['animal'], sel['arena_type'], margins=True).to_string())
                tag = 'AC' + ''.join(grp.order)
                for tname, tbl in run_speed_comparison(st, grp, sel, d, crit).items():
                    if len(tbl):
                        tbl.insert(0, 'animals', ', '.join(animals))
                    out[f'{tag}_{tname}'] = tbl
        st._combine_side_by_side(dirs, out_dir)
    if out:
        with pd.ExcelWriter(os.path.join(out_dir, 'AnimalControlled_Stats.xlsx'), engine='openpyxl') as xw:
            for sheet, tbl in out.items():
                tbl.to_excel(xw, sheet_name=sheet[:31], index=False)
    return out


def save_stats_metadata(st, meta_dir):
    meta_dir.mkdir(parents=True, exist_ok=True)
    meta = {'run_datetime': datetime.datetime.now().isoformat(timespec='seconds'),
            'stats_module_file': Path(st.__file__).resolve(),
            'STATS_POPULATION': STATS_POPULATION, 'STATS_CONTINUOUS_TEST': STATS_CONTINUOUS_TEST,
            'METRIC_TRANSFORM (LMM only)': st.METRIC_TRANSFORM, 'ALPHA': ALPHA,
            'LINK_CELLS_ACROSS_ARENAS': st.LINK_CELLS_ACROSS_ARENAS,
            'ANIMAL_CONTROLLED_COMPARISONS': st.ANIMAL_CONTROLLED_COMPARISONS,
            'ARENA_SESSION_TYPES': st.ARENA_SESSION_TYPES,
            'STATS_CONTINUOUS': STATS_CONTINUOUS, 'STATS_CRITERIA': STATS_CRITERIA,
            'categorical tests': 'chi-square + pairwise chi-square (Yates for 2 x 2), Holm'}
    for key in STATS_CRITERIA:
        c = SPEED_CRITERIA[key]
        meta[f'criterion {key}'] = (f'speed cell = {c["name"]}; folder OUTPUT_DIR/{c["subdir"]}; '
                                    f'% of {c["denominator"]}; outcomes {list(c["categorical"])}')
    pd.DataFrame({'parameter': list(meta), 'value': [str(v) for v in meta.values()]}).to_csv(
        meta_dir / 'stats_metadata.csv', index=False)
    shutil.copy2(st.__file__, meta_dir)


def run_stats_criterion(st, df, base, key):
    """Levels 1-5 of v21 for speed-cell criterion `key` (SPEED_CRITERIA) -> folder `base`;
    tables -> base/STATS_XLSX_NAME (+ _<key> for 'Bin' / 'Inst') and the CSV."""
    crit = SPEED_CRITERIA[key]
    _set_marker_legend(st, crit)
    print(f'\n{"#" * 70}\nSpeed cell = {crit["name"]}  ->  {base}\n{"#" * 70}')
    all_tables = {}
    # 1. session types within each arena
    for arena in st.ARENA_TYPES:
        grp = st.session_grouping(arena)
        sel = df[(df['arena_type'] == arena) & df['session_type'].isin(grp.order)]
        for name, tbl in run_speed_comparison(st, grp, sel, str(base / 'SessionType' / arena), crit).items():
            if len(tbl) and 'arena_type' not in tbl.columns:
                tbl.insert(0, 'arena_type', arena)
            all_tables[f'Ses{arena}_{name}'] = tbl
    # 2. arena types
    for name, tbl in run_speed_comparison(st, st.ARENA_GROUPING, df, str(base / 'ArenaType'), crit).items():
        all_tables[f'Arena_{name}'] = tbl
    # 3. arena types, only the animals recorded in all compared arenas
    all_tables.update(run_speed_animal_controlled(st, df, str(base / st.ANIMAL_CONTROLLED_DIR), crit))
    # 4. animal IDs
    for name, tbl in run_speed_comparison(st, st.animal_id_grouping(df), df, str(base / st.ANIMAL_ID_DIR),
                                          crit).items():
        all_tables[f'Animal_{name}'] = tbl
    # 5. all cells pooled: descriptives only
    for name, tbl in run_speed_comparison(st, st.ALL_CELLS_GROUPING, df, str(base / st.ALL_CELLS_DIR),
                                          crit).items():
        if 'Omnibus' not in name and 'PostHoc' not in name:
            all_tables[f'All_{name}'] = tbl

    suffix = '' if key == 'Both' else f'_{key}'
    xlsx = base / STATS_XLSX_NAME.replace('.xlsx', f'{suffix}.xlsx')
    csv = base / STATS_CSV_NAME.replace('.csv', f'{suffix}.csv')
    with pd.ExcelWriter(xlsx, engine='openpyxl') as xw:
        for sheet, tbl in all_tables.items():
            tbl.to_excel(xw, sheet_name=sheet[:31], index=False)
    parts = [tbl.assign(table=sheet)[['table'] + list(tbl.columns)] for sheet, tbl in all_tables.items()
             if tbl is not None and len(tbl)]
    if parts:
        pd.concat(parts, ignore_index=True).to_csv(csv, index=False, encoding='utf-8-sig')
    print(f'\nStatistics ({crit["name"]}) saved to {xlsx} (+ {csv.name}); plots under {base}')
    return all_tables


def run_stats(cells=None, out_dir=OUTPUT_DIR):
    """Statistics of the speed results across v21's conditions (levels 1-5), once per
    speed-cell criterion of STATS_CRITERIA ('Both' -> out_dir, 'Bin' -> out_dir/Bin,
    'Inst' -> out_dir/Inst). `cells`: the cells table of run(); None reads the cells sheet
    of out_dir/SpeedAnalysis_per_cell.xlsx. Returns {criterion: {table name: table}}."""
    out_dir = Path(out_dir)
    st, rc = _stats_module()
    if cells is None:
        cells = pd.read_excel(out_dir / 'SpeedAnalysis_per_cell.xlsx', sheet_name='cells')
    save_stats_metadata(st, out_dir / 'meta')
    results = {}
    with matplotlib.rc_context(rc):
        df = stats_cells(st, cells)
        print(f'\nStatistics: {len(df)} unit(s) ({STATS_POPULATION}); fitted: both methods '
              f'{int((df["class"] != "Not fitted").sum())}, binned {int(df["bin_speed_cell"].notna().sum())}, '
              f'instantaneous {int(df["inst_speed_cell"].notna().sum())}')
        print(pd.crosstab(df['arena_type'], df['session_type'].fillna('unrecognized'), margins=True).to_string())
        for key in STATS_CRITERIA:
            base = out_dir / SPEED_CRITERIA[key]['subdir']
            base.mkdir(parents=True, exist_ok=True)
            results[key] = run_stats_criterion(st, df, base, key)
    return results


# %% ==================== Run metadata ==============================================

def save_run_metadata(meta_dir):
    meta_dir.mkdir(parents=True, exist_ok=True)
    try:
        script = Path(__file__).resolve()
    except NameError:
        script = Path(PC_CODE_DIR) / 'PlaceCell_SpeedAnalysis_v1.py'
    meta = {
        'script_name': script.name, 'script_dir': script.parent,
        'run_datetime': datetime.datetime.now().isoformat(timespec='seconds'),
        'ROOT_DIR': ROOT_DIR, 'PC_WORKBOOK': PC_WORKBOOK, 'OUTPUT_DIR': OUTPUT_DIR,
        'pc_module_file': Path(pc.__file__).resolve(),
        'FPS': FPS, 'POS_JUMP_THRESH_CMS': pc.POS_JUMP_THRESH_CMS, 'POS_SMOOTH_SIGMA_SMP': pc.POS_SMOOTH_SIGMA_SMP,
        'MAX_GAP_US': pc.MAX_GAP_US, 'COORD_UNITS': pc.COORD_UNITS,
        'MIN_SPEED_CMS': f'{MIN_SPEED_CMS} (both methods; v22: > 1 cm/s)',
        'SPEED_UPPER_PCTILE': f'{SPEED_UPPER_PCTILE} (None = no upper cut; v22: < 90 cm/s)',
        'SPEED_BIN_WIDTH_CMS': f'{SPEED_BIN_WIDTH_CMS} (bins from MIN_SPEED_CMS, open-ended)',
        'MIN_BIN_FRAC': MIN_BIN_FRAC, 'MIN_FIT_BINS': MIN_FIT_BINS, 'BIN_X': BIN_X,
        'binned_value': 'spikes in bin / time in bin (unsmoothed); weights = frames per bin; WLS, slope t-test',
        'binned_smoothing': 'none (position smoothing only, as every version)',
        'SMOOTH_S': f'{SMOOTH_S} s Gaussian sigma (instantaneous method only; = {SMOOTH_S * FPS:g} frames)',
        'MIN_INST_POINTS': MIN_INST_POINTS,
        'DROP_ZERO_SPIKE_BINS': f'{DROP_ZERO_SPIKE_BINS} (binned: moving bins with no spike left out of the regression)',
        'DROP_ZERO_RATE_FRAMES': f'{DROP_ZERO_RATE_FRAMES} (instantaneous: frames with smoothed rate 0 left out '
                                 'of the Pearson test)',
        'ALPHA': ALPHA, 'REQUIRE_SAME_SIGN': REQUIRE_SAME_SIGN,
        'shuffle': 'none (removed for both methods)',
        'speed_cell_rule': 'binned slope p < ALPHA and instantaneous Pearson p < ALPHA'
                           + (' and same sign' if REQUIRE_SAME_SIGN else ''),
    }
    pd.DataFrame({'parameter': list(meta), 'value': [str(v) for v in meta.values()]}).to_csv(
        meta_dir / 'run_metadata.csv', index=False)
    if script.is_file():
        shutil.copy2(script, meta_dir)


def run(out_dir=OUTPUT_DIR, units=None):
    """Analyse every unit (or the `units` DataFrame rows) -> `out_dir`."""
    out_dir = Path(out_dir)
    per_cell_dir = out_dir / 'PerCell'
    per_cell_dir.mkdir(parents=True, exist_ok=True)
    save_run_metadata(out_dir / 'meta')
    units = list_units() if units is None else units
    units = units.sort_values(['session', 'unit']).reset_index(drop=True)

    rows, bins, cache = [], [], {}
    for i, u in units.iterrows():
        try:
            row, tbl = analyse_unit(u['session'], u['unit'], cache, per_cell_dir)
        except Exception as e:
            row, tbl = {"session": u['session'], "unit": u['unit'], "error": f"{type(e).__name__}: {e}"}, None
            traceback.print_exc()
        for c in ('place_cell', 'speed_cell_v22'):
            if c in u:
                row[c] = u[c]
        rows.append(row)
        if tbl is not None:
            bins.append(tbl)
        print(f"[{i + 1}/{len(units)}] {u['session']} | {u['unit']}: {row.get('class', row.get('error'))}")

    cells = pd.DataFrame(rows)
    if "class" not in cells.columns:
        cells["class"] = np.nan
    cells["class"] = cells["class"].fillna("Not fitted")
    cells["speed_cell"] = cells.get("speed_cell", pd.Series(index=cells.index, dtype=object)).fillna("not fitted")
    lead = ["session", "unit", "animal", "arena", "place_cell", "speed_cell", "class", "direction",
            "bin_beta1", "bin_beta1_se", "bin_intercept", "bin_r2", "bin_p", "bin_n_bins", "bin_n_bins_sparse",
            "inst_r", "inst_r2", "inst_p", "inst_slope", "inst_intercept", "inst_n_frames", "speed_cell_v22"]
    cells = cells[[c for c in lead if c in cells.columns] + [c for c in cells.columns if c not in lead]]
    bins_df = pd.concat(bins, ignore_index=True) if bins else pd.DataFrame()
    if len(bins_df):
        bins_df = bins_df[["session", "unit"] + [c for c in bins_df.columns if c not in ("session", "unit")]]
    summ = summary_table(cells)

    with pd.ExcelWriter(out_dir / 'SpeedAnalysis_per_cell.xlsx') as xw:
        cells.to_excel(xw, sheet_name='cells', index=False)
        bins_df.to_excel(xw, sheet_name='speed_bins', index=False)
        summ.to_excel(xw, sheet_name='summary', index=False)
    plot_summary(cells, out_dir / 'SpeedAnalysis_Summary.png')

    print(f"\nSaved -> {out_dir}")
    print(summ[["group", "n_units", "n_fitted", "n_speed_cells", "pct_speed_cells_of_fitted",
                "n_binned_sig", "n_inst_sig"]].to_string(index=False))
    return cells, bins_df, summ


if __name__ == "__main__":
    cells_out = None if STATS_ONLY else run()[0]
    if RUN_STATS:
        run_stats(cells_out)
