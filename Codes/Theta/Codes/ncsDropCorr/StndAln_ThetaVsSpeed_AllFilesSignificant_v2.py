"""
Re-draw IndividualCorrel_AllFilesSignificant.png of ThetaVsSpeed_v11_Ferret_Mobility.py
from its saved workbook (IndividualCorrel_AllFilesSignificant.xlsx, sheet
per_session). Nothing is refitted. The figure is saved as
IndividualCorrel_AllFilesSignificant_v2.png next to the workbook; the earlier
PNG is not touched.

Changes from the v11 figure (12 Dec 2026):
  * File-count shades: the light shade (1 file) is gone, because it looked
    like the 'n.s.' light red / blue of IndividualCorrel_PercentPositive. Now
    1 file = the significant colour itself (red / blue / violet), and every
    additional file is darker, down to DARKEST_FACTOR x the colour for the
    largest file count (not darker, so the bars do not turn almost black).
  * No text above the bars: the 'n/N all significant (%)' line and the
    'Not all significant: n (%)' label in the gray segment are removed.
    The session counts inside the coloured segments stay.
  * Layout like the 'All files' panel of IndividualCorrel_PercentPositive.png:
    the same plot-area size (PLOT_W x PLOT_H inches), bars at x = 0 and 1 of
    width 0.7, x-range -0.6..1.6, the same font sizes. The y-axis is still
    broken (0 .. largest all-significant % + 2, '~', short panel up to 100 %).

Counts, categories and colours (ALL_SIG_CATEGORIES, NOT_ALL_SIG_COLOR) are
imported from the v11 script, so they stay the same as in its own figure.
"""

import sys
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.colors as mcolors  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

CODE_DIR = r'C:\Runita\NMR\Mole-Rat_PlaceCell\Codes\Theta\Codes\ncsDropCorr'
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)
import ThetaVsSpeed_v11_Ferret_Mobility as tvs  # noqa: E402

# %% ==================== Configuration ===========================================

# Folder holding IndividualCorrel_AllFilesSignificant.xlsx (the v2 PNG goes
# here too). None: the v11 script's OUTPUT_DIR (Mobility_v8_ACGTheta_v2).
RESULTS_DIR = None
IN_XLSX_NAME = 'IndividualCorrel_AllFilesSignificant.xlsx'
OUT_PNG_NAME = 'IndividualCorrel_AllFilesSignificant_v2.png'

# Darkness of the largest file count: its colour = DARKEST_FACTOR x the
# significant colour (1 = no darkening). 1 file = the colour itself; the
# counts in between are spaced evenly.
DARKEST_FACTOR = 0.70

# Plot area (inches): the size of the 'All files' panel of
# IndividualCorrel_PercentPositive.png (gridspec of plot_percent_positive).
PLOT_W, PLOT_H = 2.82, 3.84
BAR_WIDTH = 0.7
# Broken y-axis: share of the plot height taken by the short upper panel
# (90-100 % region) and the gap between the two panels (inches)
HI_FRAC = 0.16
GAP_IN = 0.12


# %% ==================== Plot ====================================================

def file_count_shade(color, k, k_max):
    """Shade of `color` for a session with k fitted files (1..k_max): the colour
    itself for 1 file, DARKEST_FACTOR x the colour for k_max files, evenly in
    between."""
    base = np.array(mcolors.to_rgb(color))
    f = (k - 1) / (k_max - 1) if k_max > 1 else 0.0
    return tuple(np.clip(base * (1 - (1 - DARKEST_FACTOR) * f), 0, 1))


def plot_all_files_significant_v2(tbl, measures, out_path, sig_text, xname="running speed"):
    """% of sessions whose fitted files are all significant: one 100 % bar per
    measure (`measures`: [(column, title), ...]), split by sign and, within each
    sign, by the session's number of fitted files (darker = more files); the
    rest in light gray. No text above the bars."""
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
    fig_w, fig_h = left + PLOT_W + right, bottom + PLOT_H + 0.9
    fig = plt.figure(figsize=(fig_w, fig_h))
    fx, fy = (lambda v: v / fig_w), (lambda v: v / fig_h)
    if broken:
        hi_h = HI_FRAC * (PLOT_H - GAP_IN)
        lo_h = PLOT_H - GAP_IN - hi_h
        ax = fig.add_axes([fx(left), fy(bottom), fx(PLOT_W), fy(lo_h)])
        ax_hi = fig.add_axes([fx(left), fy(bottom + lo_h + GAP_IN), fx(PLOT_W), fy(hi_h)], sharex=ax)
        axes = (ax_hi, ax)
        y_hi_lo = 100 - hi_h / lo_h * y_top   # same % per inch as the lower panel
        y_span = y_top
    else:
        lo_h = PLOT_H
        ax_hi, ax = None, fig.add_axes([fx(left), fy(bottom), fx(PLOT_W), fy(PLOT_H)])
        axes = (ax,)
        y_span = 100.0
    inside_min = 0.07 * y_span            # thinner segments are labelled beside the bar

    notes = []
    for i, (col, title) in enumerate(measures):
        t = tbl[tbl["Measure"] == col]
        n_t = len(t)
        x = i
        bot = 0.0
        side = []
        for cat, color in tvs.ALL_SIG_CATEGORIES:
            cat_bottom = bot
            for k in levels:
                n = int(((t["Category"] == cat) & (t["n_files_fitted"] == k)).sum())
                if not n:
                    continue
                pct = 100 * n / n_t
                shade = file_count_shade(color, k, k_max)
                for a in axes:
                    # edge in the segment's own colour: no line between file counts of one sign
                    a.bar(x, pct, bottom=bot, width=BAR_WIDTH, color=shade, edgecolor=shade, linewidth=0.4)
                if pct >= inside_min:
                    lum = 0.299 * shade[0] + 0.587 * shade[1] + 0.114 * shade[2]
                    ax.text(x, bot + pct / 2, str(n), ha='center', va='center', fontsize=8,
                            color='white' if lum < 0.6 else '0.15')
                else:
                    side.append((bot + pct / 2, f"{n}"))
                bot += pct
            if cat_bottom < bot < 100:    # white line where the sign class changes
                for a in axes:
                    a.plot([x - BAR_WIDTH / 2, x + BAR_WIDTH / 2], [bot, bot], color='white', lw=1.5,
                           solid_capstyle='butt', zorder=3)
        y_prev = -np.inf
        for yc, txt in side:              # thin segments: count right of the bar
            yl = max(yc, y_prev + 0.06 * y_span)
            ax.annotate(txt, xy=(x + BAR_WIDTH / 2, yc), xytext=(x + BAR_WIDTH / 2 + 0.07, yl),
                        fontsize=6.5, va='center', ha='left', color='0.2',
                        arrowprops=dict(arrowstyle='-', color='0.55', lw=0.5))
            y_prev = yl
        rest = 100 - bot
        if rest > 0:
            for a in axes:
                a.bar(x, rest, bottom=bot, width=BAR_WIDTH, color=tvs.NOT_ALL_SIG_COLOR,
                      edgecolor='white', linewidth=1.5)
        n_all = int(t["AllFilesSignificant"].sum())
        notes.append(f"{title}: {n_all} of {n_t} sessions ({100 * n_all / n_t:.0f}%); "
                     + ", ".join(f"{cat.split(', ')[1]} {int((t['Category'] == cat).sum())}"
                                 for cat, _c in tvs.ALL_SIG_CATEGORIES)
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
        ax.annotate('~', xy=(0, 1), xycoords='axes fraction', xytext=(0, 0.5 * GAP_IN * 72),
                    textcoords='offset points', ha='center', va='center', fontsize=15,
                    annotation_clip=False)
        # label centred on the whole (broken) axis
        ax.yaxis.set_label_coords(-0.2, 0.5 * PLOT_H / lo_h)
        title_ax = ax_hi
    else:
        ax.set_ylim(0, 100)
        ax.set_yticks(range(0, 101, 20))
        title_ax = ax
    for a in axes:
        a.tick_params(labelsize=9)
    title_ax.set_title(f"Sessions with all theta files\nsignificantly correlated with {xname}",
                       fontsize=12, weight='bold', pad=10)

    # ---- legend + notes below the plot, centred on the plot area ----
    x_mid = fx(left + PLOT_W / 2)
    y_leg = fy(bottom - 0.45)
    handles, labels = [], []
    for k in levels:                      # one column per file count, one row per sign
        for cat, color in tvs.ALL_SIG_CATEGORIES:
            handles.append(plt.Rectangle((0, 0), 1, 1, color=file_count_shade(color, k, k_max)))
            labels.append(f"{cat.split(', ')[1]}, {k} file{'s' if k > 1 else ''}")
    handles.append(plt.Rectangle((0, 0), 1, 1, color=tvs.NOT_ALL_SIG_COLOR))
    labels.append("Not all files significant")
    leg = fig.legend(handles[:-1], labels[:-1], loc='upper center', bbox_to_anchor=(x_mid, y_leg),
                     ncol=len(levels), frameon=False, fontsize=7.5, columnspacing=1.0, handlelength=1.4,
                     title="All fitted files significant (darker = more files)", title_fontsize=8)
    fig.add_artist(leg)
    fig.legend(handles[-1:], labels[-1:], loc='upper center',
               bbox_to_anchor=(x_mid, y_leg - fy(legend_h - 0.25)), frameon=False, fontsize=7.5,
               handlelength=1.4)
    lines = notes + [
        f"Session = recording folder (its files recorded together); n = {n_ses} analysed sessions = 100%.",
        f"All significant = every fitted file significant ({sig_text}); files with no fit left out. "
        "Numbers in the bars = sessions."
        + (f" y-axis broken (~) between {y_top:.1f}% and 100%." if broken else ""),
    ]
    fig.text(x_mid, y_leg - fy(legend_h + 0.05), "\n".join(textwrap.fill(l, 75) for l in lines),
             ha='center', va='top', fontsize=7, linespacing=1.4)
    fig.savefig(out_path, dpi=200, bbox_inches='tight', pad_inches=0.2)
    plt.close(fig)


# %% ==================== Run =====================================================

def main(results_dir=RESULTS_DIR):
    results_dir = Path(results_dir) if results_dir is not None else Path(tvs.OUTPUT_DIR)
    in_xlsx = results_dir / IN_XLSX_NAME
    tbl = (pd.read_excel(in_xlsx, sheet_name='per_session')
             .rename(columns={"Session (recording folder)": "Recording"}))
    tbl["AllFilesSignificant"] = tbl["AllFilesSignificant"].astype(bool)
    measures = [(col, title) for col, title, _y in tvs.INDIV_MEASURES]
    out_png = results_dir / OUT_PNG_NAME
    plot_all_files_significant_v2(
        tbl, measures, out_png,
        sig_text=f"file slope p < {tvs.INDIV_ALPHA:g} / k, k = fitted files of the session")
    print(f'{tbl["Recording"].nunique()} sessions from {in_xlsx}\nSaved {out_png}')


if __name__ == '__main__':
    main()
