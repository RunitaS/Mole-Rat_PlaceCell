"""
Schematic figures for the Methods text on instantaneous theta frequency and
power (peak-trough interpolation, Dunn et al. 2022).

Every step runs the same functions the analysis uses
(ThetaVsSpeed_v10_Ferret_Mobility.py: filter_signal, _find_min_max,
_clean_peaks_troughs, _calc_peak_trough_params) on a SIMULATED LFP:
a 4.5-6 Hz theta with slow amplitude modulation, broadband noise, gamma
bursts and one theta reset (phase jump + amplitude dip). Panels B and C use
small hand-built traces so each detection / cleaning rule is visible.

Outputs (PNG 300 dpi + SVG + PDF) in OUT_DIR:
  A_RawAndFiltered, B_Hysteresis, C_Cleaning, D_Frequency, E_AmplitudePower,
  and PeakTroughMethod_AllSteps (all panels on one page).
"""

import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
from scipy.interpolate import PchipInterpolator
from scipy.signal import argrelextrema

CODE_DIR = r'C:\Runita\NMR\Mole-Rat_PlaceCell\Codes\Theta\Codes\ncsDropCorr'
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)
import ThetaVsSpeed_v10_Ferret_Mobility as tvs  # noqa: E402

OUT_DIR = Path(CODE_DIR) / 'Schematics' / 'PeakTroughMethod'

# ---- Colours (categorical slots 1-2 of the default palette, plus inks) ----
INK = '#191919'
INK2 = '#666666'
RAW = '#b3b3b3'
C_PEAK = '#f47230'     # orange: peaks
C_TROUGH = '#257de0'   # blue: troughs
C_DROP = '#dc3c3d'     # removed extrema (always with an X marker)
C_INSERT = '#00b894'   # inserted extremum (always with a star marker)
C_RESET = '#efefef'    # shading of the theta-reset window

plt.rcParams.update({
    'font.size': 9, 'axes.titlesize': 10, 'axes.titleweight': 'bold',
    'axes.labelsize': 9, 'axes.spines.top': False, 'axes.spines.right': False,
    'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
    'ytick.color': INK2, 'legend.frameon': False, 'legend.fontsize': 8,
    'svg.fonttype': 'none', 'pdf.fonttype': 42,
})

FS = tvs.FS_LFP
THRESH = tvs.PEAK_THRESH_PC
SIM_NOTE = 'Simulated LFP (schematic)'


# %% ==================== Simulated LFP ==========================================

def simulate_lfp(seed=3):
    """4 s of simulated LFP at FS: theta + noise + one theta reset. Returns the
    time axis, raw trace, theta-filtered trace (analysis filter, edges trimmed
    by 0.5 s) and the reset time."""
    rng = np.random.default_rng(seed)
    dur = 4.0
    t = np.arange(int(dur * FS)) / FS
    t_reset = 2.05

    freq = 5.2 + 0.6 * np.sin(2 * np.pi * t / 3.5)                 # 4.6-5.8 Hz drift
    phase = 2 * np.pi * np.cumsum(freq) / FS
    phase[t >= t_reset] += 0.65 * np.pi                            # theta reset: phase jump
    amp = 140 * (1 + 0.25 * np.sin(2 * np.pi * 0.35 * t + 1.0))
    amp *= 1 - 0.55 * np.exp(-((t - t_reset) / 0.09) ** 2)         # amplitude dip at the reset
    theta = amp * np.cos(phase)

    pink = np.cumsum(rng.normal(0, 1, t.size))
    pink -= np.convolve(pink, np.ones(400) / 400, mode='same')     # remove the random walk drift
    pink *= 45 / pink.std()
    gamma_env = sum(np.exp(-((t - c) / 0.05) ** 2) for c in (0.9, 1.7, 2.6, 3.2))
    gamma = 30 * gamma_env * np.sin(2 * np.pi * 45 * t + rng.uniform(0, 6.28))
    white = rng.normal(0, 18, t.size)
    delta = 50 * np.sin(2 * np.pi * 1.3 * t + 0.4)
    raw = theta + pink + gamma + white + delta

    filt = tvs.filter_signal(raw, FS, tvs.BANDPASS_CUTOFF, tvs.FILTER_ORDER)
    keep = (t >= 0.5) & (t < dur - 0.5)
    return t[keep] - 0.5, raw[keep], filt[keep], t_reset - 0.5


def run_pipeline(filt, t):
    max_p, min_p, min_change = tvs._find_min_max(filt, THRESH)
    extrema = tvs._clean_peaks_troughs(filt, max_p, min_p)
    freq, power = tvs._calc_peak_trough_params(extrema, t, np.isnan(filt))
    return extrema, freq, power, min_change


def shade_reset(ax, t_reset, label=None):
    ax.axvspan(t_reset - 0.12, t_reset + 0.12, color=C_RESET, zorder=0)
    if label:
        ax.text(t_reset, 0.98, label, transform=ax.get_xaxis_transform(),
                ha='center', va='top', color=INK2, fontsize=8,
                bbox=dict(fc='white', ec='none', pad=1))


def panel_title(ax, letter, text):
    ax.set_title(f'{letter}   {text}', loc='left')


# %% ==================== A: raw and theta-filtered ==============================

def draw_A(ax, t, raw, filt, t_reset, xlim):
    shade_reset(ax, t_reset, label='theta reset (phase jump)')
    ax.plot(t, raw, color=RAW, lw=0.8, label='raw LFP (noise, gamma bursts, delta)')
    lo, hi = tvs.BANDPASS_CUTOFF
    ax.plot(t, filt, color=INK, lw=1.6, label=f'theta-filtered ({lo:g}-{hi:g} Hz)')
    ax.axhline(0, color=INK2, lw=0.5, ls=':')
    ax.set_xlim(*xlim)
    amp = np.nanmax(np.abs(raw))
    ax.set_ylim(-1.35 * amp, 1.2 * amp)
    ax.set_ylabel('µV')
    ax.set_xlabel('Time (s)')
    ax.legend(loc='lower left', ncol=2)
    panel_title(ax, 'A', 'Raw LFP and theta-filtered trace  [' + SIM_NOTE + ']')


# %% ==================== B: hysteresis peak/trough detection ====================

def draw_B(ax):
    """Theta-like trace with a small residual ripple: plain local maxima/minima
    pick up every ripple; the hysteresis rule keeps one extremum per half-cycle."""
    t = np.arange(0, 0.75, 1 / FS)
    x = 100 * np.sin(2 * np.pi * 4.8 * t - 3.86) + 7 * np.sin(2 * np.pi * 31 * t)
    max_p, min_p, delta = tvs._find_min_max(x, THRESH)

    naive_max = argrelextrema(x, np.greater)[0]
    naive_min = argrelextrema(x, np.less)[0]
    ax.plot(t, x, color=INK, lw=1.4)
    ax.axhline(0, color=INK2, lw=0.5, ls=':')
    ax.plot(t[naive_max], x[naive_max], 'o', ms=4, mfc='none', mec=INK2, mew=0.8,
            label='every local max/min')
    ax.plot(t[naive_min], x[naive_min], 'o', ms=4, mfc='none', mec=INK2, mew=0.8)
    ax.plot(t[max_p[:, 0].astype(int)], max_p[:, 1], 'o', ms=8, color=C_PEAK,
            mec='white', mew=1.2, label='accepted peak')
    ax.plot(t[min_p[:, 0].astype(int)], min_p[:, 1], 'o', ms=8, color=C_TROUGH,
            mec='white', mew=1.2, label='accepted trough')

    # threshold of the first accepted peak and the sample that confirms it
    pk_i, pk_v = int(max_p[0, 0]), max_p[0, 1]
    conf = pk_i + int(np.flatnonzero(x[pk_i:] < pk_v - delta)[0])
    x_d = t[pk_i] - 0.035
    ax.hlines(pk_v - delta, x_d - 0.005, t[conf] + 0.02, color=C_PEAK, lw=1, ls='--')
    ax.hlines(pk_v, x_d - 0.005, t[pk_i], color=C_PEAK, lw=0.6, ls=':')
    ax.annotate('', xy=(x_d, pk_v - delta), xytext=(x_d, pk_v),
                arrowprops=dict(arrowstyle='<->', color=INK, lw=0.9, shrinkA=0, shrinkB=0))
    ax.text(x_d - 0.007, pk_v - delta / 2, 'δ = 0.25 ×\nmedian|x|', ha='right',
            va='center', fontsize=8)
    ax.plot(t[conf], x[conf], 'v', ms=7, color=INK, zorder=5)
    ax.annotate('peak accepted here:\nsignal has fallen δ below it', xy=(t[conf], x[conf]),
                xytext=(t[conf] + 0.025, 138), fontsize=8,
                arrowprops=dict(arrowstyle='->', color=INK, lw=0.8))
    # last ripple local maximum that is not an accepted peak (smaller than δ)
    rip = np.setdiff1d(naive_max, max_p[:, 0].astype(int))
    if rip.size:
        r = rip[-1]
        ax.annotate('ripples smaller than δ:\nnot accepted', xy=(t[r], x[r]),
                    xytext=(t[-1] - 0.005, 135), ha='right', fontsize=8, color=INK2,
                    arrowprops=dict(arrowstyle='->', color=INK2, lw=0.8))

    ax.set_ylim(-125, 180)
    ax.set_xlim(t[0], t[-1])
    ax.set_xlabel('Time (s)')
    ax.set_ylabel('µV')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=3, fontsize=7.5)
    panel_title(ax, 'B', 'Hysteresis detection of peaks and troughs')


# %% ==================== C: cleaning the extrema ================================

def knot_trace(knot_t, knot_v, fs=FS):
    """Smooth trace whose extrema are exactly the given knots (PCHIP is
    monotone between knots), plus the sample index of every knot."""
    t = np.arange(knot_t[0], knot_t[-1] + 1 / fs, 1 / fs)
    x = PchipInterpolator(knot_t, knot_v)(t)
    idx = np.round((np.asarray(knot_t) - knot_t[0]) * fs).astype(int)
    return t, x, idx


def as_extrema(idx, x, kinds):
    peaks = np.array([(i, x[i]) for i, k in zip(idx, kinds) if k == 1], dtype=float)
    troughs = np.array([(i, x[i]) for i, k in zip(idx, kinds) if k == -1], dtype=float)
    return peaks.reshape(-1, 2), troughs.reshape(-1, 2)


def plot_extrema(ax, t, ext, ms=7, **kw):
    for kind, col in ((1, C_PEAK), (-1, C_TROUGH)):
        e = ext[ext[:, 2] == kind] if ext.ndim == 2 and ext.shape[1] == 3 else ext
        ax.plot(t[e[:, 0].astype(int)], e[:, 1], 'o', ms=ms, color=col, mec='white',
                mew=1.0, zorder=4, **kw)


def mark_removed(ax, t, before, after):
    kept = set(after[:, 0].astype(int))
    for i, v, _k in before:
        if int(i) not in kept:
            ax.plot(t[int(i)], v, 'x', ms=10, mew=2.2, color=C_DROP, zorder=5)


def style_C(ax, t, title):
    ax.axhline(0, color=INK2, lw=0.6, ls=':')
    ax.set_xlim(t[0] - 0.01, t[-1] + 0.01)
    ax.set_ylim(-185, 200)
    ax.set_xticks([])
    ax.set_title(title, fontsize=8.5, fontweight='normal', loc='left')


def draw_C(axes):
    """C1-C2: noisy, low-amplitude stretch. C1 applies the sign rule; C2 then
    resolves the consecutive same-type extrema it leaves behind (no zero
    crossing between them: the weaker one goes). C3: a missed trough (zero
    crossing between two peaks) is inserted at the signal minimum."""
    ax1, ax2, ax3 = axes
    knot_t = [0.00, 0.10, 0.20, 0.27, 0.33, 0.40, 0.47, 0.57, 0.67, 0.77]
    knot_v = [110, -105, 95, -55, -18, -95, 70, 28, 115, -100]
    kinds = [1, -1, 1, -1, 1, -1, 1, -1, 1, -1]
    t, x, idx = knot_trace(knot_t, knot_v)
    # small noise ripple on the low-amplitude stretch (does not move the knots' sign)
    x = x + 6 * np.sin(2 * np.pi * 38 * (t - t[0])) * np.exp(-((t - 0.42) / 0.12) ** 2)
    peaks, troughs = as_extrema(idx, x, kinds)

    allext = np.column_stack([np.r_[peaks[:, 0], troughs[:, 0]], np.r_[peaks[:, 1], troughs[:, 1]],
                              np.r_[np.ones(len(peaks)), -np.ones(len(troughs))]])
    allext = allext[np.argsort(allext[:, 0])]
    # step 1 only: the sign rule (same two lines as _clean_peaks_troughs)
    bad = ((allext[:, 1] < 0) & (allext[:, 2] == 1)) | ((allext[:, 1] > 0) & (allext[:, 2] == -1))
    step1 = allext[~bad]
    # full cleaning (sign rule + same-type pairs)
    final = tvs._clean_peaks_troughs(x, peaks, troughs)

    ax1.axvspan(t[idx[3]] - 0.02, t[idx[7]] + 0.02, color=C_RESET, zorder=0)
    ax1.text(t[idx[5]], 150, 'noisy, low-amplitude stretch', ha='center', fontsize=7.5, color=INK2)
    ax1.plot(t, x, color=INK, lw=1.3)
    plot_extrema(ax1, t, allext)
    mark_removed(ax1, t, allext, step1)
    ax1.annotate('peak below 0', xy=(t[idx[4]], x[idx[4]]), xytext=(t[idx[4]] - 0.13, 40),
                 fontsize=7.5, arrowprops=dict(arrowstyle='->', lw=0.7, color=INK))
    ax1.annotate('trough above 0', xy=(t[idx[7]], x[idx[7]]), xytext=(t[idx[7]] - 0.02, -80),
                 fontsize=7.5, ha='center', arrowprops=dict(arrowstyle='->', lw=0.7, color=INK))
    style_C(ax1, t, 'C1  Peaks below 0 and troughs above 0 are discarded')
    ax1.set_ylabel('µV')

    ax2.axvspan(t[idx[3]] - 0.02, t[idx[7]] + 0.02, color=C_RESET, zorder=0)
    ax2.plot(t, x, color=INK, lw=1.3)
    plot_extrema(ax2, t, step1)
    mark_removed(ax2, t, step1, final)
    # consecutive same-type pairs left by step 1
    for a, b, y, txt in ((3, 5, -140, 'trough, trough:\nno crossing → drop weaker'),
                         (6, 8, 150, 'peak, peak: no crossing\n→ drop weaker')):
        ax2.annotate('', xy=(t[idx[a]], y), xytext=(t[idx[b]], y),
                     arrowprops=dict(arrowstyle='<->', lw=0.8, color=INK2))
        ax2.text((t[idx[a]] + t[idx[b]]) / 2, y + (6 if y > 0 else -6), txt, ha='center',
                 va='bottom' if y > 0 else 'top', fontsize=7.2, color=INK)
    style_C(ax2, t, 'C2  Same-type pair, no zero crossing → weaker dropped')

    # C3: missed trough between two peaks
    knot_t = [0.00, 0.10, 0.20, 0.31, 0.42, 0.52, 0.62]
    knot_v = [105, -100, 95, -120, 110, -95, 115]
    kinds = [1, -1, 1, -1, 1, -1, 1]
    t3, x3, idx3 = knot_trace(knot_t, knot_v)
    peaks3, troughs3 = as_extrema(idx3, x3, kinds)
    troughs3 = troughs3[troughs3[:, 0] != idx3[3]]            # the detector missed this trough
    final3 = tvs._clean_peaks_troughs(x3, peaks3, troughs3)
    ax3.plot(t3, x3, color=INK, lw=1.3)
    plot_extrema(ax3, t3, final3[final3[:, 0] != idx3[3]])
    ins = final3[final3[:, 0] == idx3[3]][0]
    ax3.plot(t3[int(ins[0])], ins[1], '*', ms=15, color=C_INSERT, mec='white', mew=0.8, zorder=5)
    ax3.annotate('', xy=(t3[idx3[2]], 140), xytext=(t3[idx3[4]], 140),
                 arrowprops=dict(arrowstyle='<->', lw=0.8, color=INK2))
    ax3.text(t3[idx3[3]], 146, 'peak, peak: signal crosses 0', ha='center', fontsize=7.2,
             va='bottom')
    ax3.annotate('trough missing from the detected\nlist: inserted at the signal minimum',
                 xy=(t3[int(ins[0])], ins[1]),
                 xytext=(t3[int(ins[0])] + 0.07, -160), fontsize=7.5,
                 arrowprops=dict(arrowstyle='->', lw=0.7, color=INK))
    style_C(ax3, t3, 'C3  Same-type pair with a zero crossing → missed extremum inserted')

    # shared legend for C
    h = [Line2D([], [], marker='o', ls='', color=C_PEAK, mec='white', ms=7, label='peak'),
         Line2D([], [], marker='o', ls='', color=C_TROUGH, mec='white', ms=7, label='trough'),
         Line2D([], [], marker='x', ls='', color=C_DROP, mew=2, ms=8, label='removed'),
         Line2D([], [], marker='*', ls='', color=C_INSERT, ms=11, label='inserted')]
    ax3.legend(handles=h, loc='upper right', bbox_to_anchor=(1.0, -0.02), fontsize=7.5, ncol=4)


# %% ==================== D: instantaneous frequency =============================

def draw_D(ax_sig, ax_f, t, filt, extrema, freq, t_reset, xlim):
    pk = extrema[extrema[:, 2] == 1][:, 0].astype(int)
    tr = extrema[extrema[:, 2] == -1][:, 0].astype(int)
    amp = np.nanmax(np.abs(filt))

    shade_reset(ax_sig, t_reset, label='theta reset: short cycle')
    shade_reset(ax_f, t_reset)
    ax_sig.plot(t, filt, color=INK, lw=1.3)
    ax_sig.axhline(0, color=INK2, lw=0.5, ls=':')
    ax_sig.plot(t[pk], filt[pk], 'o', ms=6, color=C_PEAK, mec='white', mew=1, zorder=4)
    ax_sig.plot(t[tr], filt[tr], 'o', ms=6, color=C_TROUGH, mec='white', mew=1, zorder=4)

    # peak-to-peak intervals above the trace, trough-to-trough below
    y_pk, y_tr = 1.22 * amp, -1.22 * amp
    for idx, y, col in ((pk, y_pk, C_PEAK), (tr, y_tr, C_TROUGH)):
        for a, b in zip(idx[:-1], idx[1:]):
            ax_sig.plot([t[a], t[b]], [y, y], color=col, lw=1.2, solid_capstyle='butt')
            ax_sig.plot([t[a], t[a]], [y - 0.05 * amp, y + 0.05 * amp], color=col, lw=1)
            ax_sig.plot((t[a] + t[b]) / 2, y, '|', ms=7, color=INK, mew=1)
        ax_sig.plot([t[idx[-1]]] * 2, [y - 0.05 * amp, y + 0.05 * amp], color=col, lw=1)
    a, b = pk[2], pk[3]
    ax_sig.text((t[a] + t[b]) / 2, y_pk + 0.08 * amp, 'Δt  →  f = 1/Δt\nplaced at midpoint',
                ha='center', va='bottom', fontsize=7.5)
    ax_sig.set_ylim(-1.55 * amp, 1.95 * amp)
    ax_sig.set_ylabel('µV')
    ax_sig.set_xlim(*xlim)
    ax_sig.tick_params(labelbottom=False)
    panel_title(ax_sig, 'D', 'Instantaneous frequency from peak-to-peak and trough-to-trough intervals')

    # per-interval estimates, interpolation, mean
    pk_mid = np.round(pk[:-1] + 0.5 * np.diff(pk)).astype(int)
    tr_mid = np.round(tr[:-1] + 0.5 * np.diff(tr)).astype(int)
    pk_f = 1 / np.diff(t[pk])
    tr_f = 1 / np.diff(t[tr])
    pk_ft = np.interp(t, t[pk_mid], pk_f, left=np.nan, right=np.nan)
    tr_ft = np.interp(t, t[tr_mid], tr_f, left=np.nan, right=np.nan)
    ax_f.plot(t, pk_ft, color=C_PEAK, lw=1, ls='--', label='peak-to-peak, interpolated')
    ax_f.plot(t, tr_ft, color=C_TROUGH, lw=1, ls='--', label='trough-to-trough, interpolated')
    ax_f.plot(t[pk_mid], pk_f, 'o', ms=6, color=C_PEAK, mec='white', mew=1, zorder=4)
    ax_f.plot(t[tr_mid], tr_f, 's', ms=5.5, color=C_TROUGH, mec='white', mew=1, zorder=4)
    ax_f.plot(t, freq, color=INK, lw=2, label='instantaneous frequency (mean)')
    ax_f.set_xlim(*xlim)
    ax_f.set_ylabel('Hz')
    ax_f.set_xlabel('Time (s)')
    ax_f.legend(loc='upper left', ncol=3)
    lo = np.nanmin(np.r_[pk_f, tr_f]); hi = np.nanmax(np.r_[pk_f, tr_f])
    ax_f.set_ylim(lo - 0.4, hi + 0.9)


# %% ==================== E: amplitude envelope and power ========================

def draw_E(ax_sig, ax_p, t, filt, extrema, power, t_reset, xlim):
    pk = extrema[extrema[:, 2] == 1]
    tr = extrema[extrema[:, 2] == -1]
    pk_amp = np.interp(t, t[pk[:, 0].astype(int)], pk[:, 1], left=np.nan, right=np.nan)
    tr_amp = np.interp(t, t[tr[:, 0].astype(int)], tr[:, 1], left=np.nan, right=np.nan)
    env = np.sqrt(power)

    shade_reset(ax_sig, t_reset, label='theta reset: amplitude dip')
    shade_reset(ax_p, t_reset)
    ax_sig.plot(t, filt, color=RAW, lw=1.1, label='theta-filtered')
    ax_sig.axhline(0, color=INK2, lw=0.5, ls=':')
    ax_sig.plot(t, pk_amp, color=C_PEAK, lw=1.3, label='peak amplitude, interpolated')
    ax_sig.plot(t, tr_amp, color=C_TROUGH, lw=1.3, label='trough amplitude, interpolated')
    ax_sig.plot(t, np.abs(tr_amp), color=C_TROUGH, lw=1, ls=':', label='|trough amplitude|')
    ax_sig.plot(t, env, color=INK, lw=2, label='envelope = mean(|peak|, |trough|)')
    ax_sig.plot(t[pk[:, 0].astype(int)], pk[:, 1], 'o', ms=5, color=C_PEAK, mec='white', mew=0.8)
    ax_sig.plot(t[tr[:, 0].astype(int)], tr[:, 1], 'o', ms=5, color=C_TROUGH, mec='white', mew=0.8)
    amp = np.nanmax(np.abs(filt))
    ax_sig.set_ylim(-2.05 * amp, 1.45 * amp)
    ax_sig.set_xlim(*xlim)
    ax_sig.set_ylabel('µV')
    ax_sig.tick_params(labelbottom=False)
    ax_sig.legend(loc='lower left', ncol=3, fontsize=7.5)
    panel_title(ax_sig, 'E', 'Amplitude envelope and instantaneous power')

    ax_p.plot(t, power, color=INK, lw=2, label='instantaneous power = envelope²')
    ax_p.fill_between(t, 0, power, color=INK, alpha=0.08, lw=0)
    ax_p.set_xlim(*xlim)
    ax_p.set_ylim(0, np.nanmax(power) * 1.15)
    ax_p.set_ylabel('µV²')
    ax_p.set_xlabel('Time (s)')
    ax_p.legend(loc='upper left')


# %% ==================== Figures ================================================

def save(fig, name):
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ('png', 'svg', 'pdf'):
        fig.savefig(OUT_DIR / f'{name}.{ext}', dpi=300, bbox_inches='tight')
    plt.close(fig)
    print('saved', OUT_DIR / f'{name}.png')


STEPS_TEXT = (
    'Steps\n\n'
    'A  Band-pass the LFP in the theta band.\n\n'
    'B  Accept a peak (trough) only once the signal has\n'
    '    moved δ = 0.25 × median|x| away from it.\n\n'
    'C  Discard peaks < 0 and troughs > 0. For two\n'
    '    consecutive extrema of one type: no zero crossing\n'
    '    → drop the weaker; zero crossing → insert the\n'
    '    missed opposite extremum.\n\n'
    'D  f = 1/interval for every peak-to-peak and\n'
    '    trough-to-trough interval, at its midpoint;\n'
    '    interpolate both series, then average them.\n\n'
    'E  Interpolate peak and trough amplitudes;\n'
    '    envelope = mean(|peak|, |trough|);\n'
    '    power = envelope² (µV²).'
)


def main():
    t, raw, filt, t_reset = simulate_lfp()
    extrema, freq, power, _ = run_pipeline(filt, t)
    # shared window: where both peak and trough series are defined (the edges,
    # where only one of them is interpolated, are left out of the schematic)
    e_t = t[extrema[:, 0].astype(int)]
    first = max(e_t[extrema[:, 2] == 1][0], e_t[extrema[:, 2] == -1][0])
    last = min(e_t[extrema[:, 2] == 1][-1], e_t[extrema[:, 2] == -1][-1])
    xlim = (first + 0.002, last - 0.002)

    fig, ax = plt.subplots(figsize=(11, 3.2))
    draw_A(ax, t, raw, filt, t_reset, xlim)
    save(fig, 'A_RawAndFiltered')

    fig, ax = plt.subplots(figsize=(7, 3.6))
    draw_B(ax)
    save(fig, 'B_Hysteresis')

    fig, axes = plt.subplots(1, 3, figsize=(15, 3.6), gridspec_kw=dict(wspace=0.12))
    draw_C(axes)
    fig.suptitle('C   Cleaning the extrema', x=0.125, ha='left', fontweight='bold', fontsize=10)
    save(fig, 'C_Cleaning')

    fig, (a1, a2) = plt.subplots(2, 1, figsize=(11, 5.4), sharex=True,
                                 gridspec_kw=dict(height_ratios=[1.3, 1], hspace=0.08))
    draw_D(a1, a2, t, filt, extrema, freq, t_reset, xlim)
    save(fig, 'D_Frequency')

    fig, (a1, a2) = plt.subplots(2, 1, figsize=(11, 5.4), sharex=True,
                                 gridspec_kw=dict(height_ratios=[1.3, 1], hspace=0.08))
    draw_E(a1, a2, t, filt, extrema, power, t_reset, xlim)
    save(fig, 'E_AmplitudePower')

    # all steps on one page
    fig = plt.figure(figsize=(15, 22))
    gs = fig.add_gridspec(5, 1, height_ratios=[0.9, 1.05, 1.0, 1.55, 1.55], hspace=0.45)
    draw_A(fig.add_subplot(gs[0]), t, raw, filt, t_reset, xlim)
    gB = GridSpecFromSubplotSpec(1, 2, gs[1], width_ratios=[1.2, 1], wspace=0.15)
    draw_B(fig.add_subplot(gB[0]))
    ax_txt = fig.add_subplot(gB[1])
    ax_txt.axis('off')
    ax_txt.text(0.05, 0.98, STEPS_TEXT, va='top', ha='left', fontsize=9, color=INK,
                transform=ax_txt.transAxes, linespacing=1.25)
    axC = GridSpecFromSubplotSpec(1, 3, gs[2], wspace=0.12)
    draw_C([fig.add_subplot(axC[i]) for i in range(3)])
    gD = GridSpecFromSubplotSpec(2, 1, gs[3], height_ratios=[1.3, 1], hspace=0.08)
    a1 = fig.add_subplot(gD[0]); a2 = fig.add_subplot(gD[1], sharex=a1)
    draw_D(a1, a2, t, filt, extrema, freq, t_reset, xlim)
    gE = GridSpecFromSubplotSpec(2, 1, gs[4], height_ratios=[1.3, 1], hspace=0.08)
    a1 = fig.add_subplot(gE[0]); a2 = fig.add_subplot(gE[1], sharex=a1)
    draw_E(a1, a2, t, filt, extrema, power, t_reset, xlim)
    save(fig, 'PeakTroughMethod_AllSteps')


if __name__ == '__main__':
    main()
