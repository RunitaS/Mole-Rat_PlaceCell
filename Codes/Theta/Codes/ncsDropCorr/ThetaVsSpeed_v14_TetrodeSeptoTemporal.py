"""
Theta vs. running speed per tetrode, along the septo-temporal axis of the drive
(18 Dec 2026, user's request and choices).

Reads the per-file Dunn fits of ThetaVsSpeed_v14_RegCorrected.py
(DunnFig3/DunnFig3_fits.xlsx; one row per .ncs file and measure, significant =
p < 0.05/k, k = fitted files of the recording) and asks whether some tetrodes
are more likely to show a significant speed correlation of
  1. theta frequency (Frequency) and
  2. theta power (PowerAbsdB, dB re 1 uV^2; same per-file slope as PowerdB).
Septal hippocampus is expected to show it more often than temporal.

Tetrode of each analysed file (user's answers, 18 Dec 2026):
  * CSCn = tetrode n, the same drive layout in all four animals;
  * Fa1059 / Fa23BD hold copied .ncs files (CSC1=CSC4, CSC2=CSC3,
    CSC5=CSC6=CSC7=CSC8; v14 analyses only CSC1, CSC2, CSC5). The signals were
    really recorded from CSC1 -> TT1, CSC2 -> TT2, CSC5 -> TT8 (TETRODE_OVERRIDE);
  * Fa8477: CSC1 -> TT1, CSC4 -> TT4; Fa5834: CSC8 -> TT8.
  A file with copies whose (animal, CSC) is not in TETRODE_OVERRIDE stops the
  script, so a new animal can't be placed by its file name alone.
Septal -> temporal order of the tetrodes in the drive: 7 > 2 > 6 > 3 > 5 > 4 > 8 > 1
(SEPTOTEMPORAL_ORDER; rank 1 = most septal ... 8 = most temporal).

Unit = .ncs file (one tetrode in one recording), as in v14. Files v14 could not
fit (< 3 speed bins) are left out of every denominator.

Output -> v14's OUTPUT_DIR / TetrodeSeptoTemporal:
  Tetrode_SeptoTemporal_Heatmap.png   per measure and sign: % of fitted files
                                      significant-negative / significant-positive,
                                      tetrodes (rows, septal at top) x animals + all
                                      (columns); cells give n_sig / n_fitted
  Tetrode_SeptoTemporal_DriveMap.png  the same pooled % (all animals) drawn at the
                                      tetrode positions of the drive diagram
  Tetrode_SeptoTemporal.xlsx          per_file, counts, logistic, mapping
  Tetrode_SeptoTemporal_summary.txt
Trend test (user's choice): per measure and outcome (significant negative,
significant positive, significant either sign), logistic regression
  significant ~ septo-temporal rank + C(Animal)
over the fitted files, so the rank effect is estimated within animals. Only
animals with >= 2 tetrodes and both outcomes present enter (an animal with one
tetrode, or with no / only significant files, carries no information on the
rank slope with its own intercept), and only with >= MIN_EVENTS (5)
significant and non-significant files. Reported: beta per rank step (positive =
more likely toward temporal), odds ratio, 95 % CI, the model p, and a
cluster-robust p (clusters = recordings, since the tetrodes of one recording
were recorded together). No multiple-comparison correction.
"""

import sys
import textwrap
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.patches import Circle
import statsmodels.formula.api as smf

SCRIPT_DIR = r'C:\Runita\NMR\Mole-Rat_PlaceCell\Codes\Theta\Codes\ncsDropCorr'
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import ThetaVsSpeed_v14_RegCorrected as tvs   # settings / paths only (its analysis runs under __main__)


# %% ==================== Configuration ===========================================

FITS_XLSX = tvs.DUNN_DIR / 'DunnFig3_fits.xlsx'
NCS_FILE_LIST_CSV = tvs.NCS_FILE_LIST_CSV
OUT_DIR = tvs.OUTPUT_DIR / 'TetrodeSeptoTemporal'

# (column of the fits workbook, label)
MEASURES = [("Frequency", "Theta frequency"), ("PowerAbsdB", "Theta power (dB)")]

# Septal -> temporal order of the tetrodes in the drive (user's diagram)
SEPTOTEMPORAL_ORDER = [7, 2, 6, 3, 5, 4, 8, 1]
ST_RANK = {tt: i + 1 for i, tt in enumerate(SEPTOTEMPORAL_ORDER)}   # 1 = septal

# (animal, CSC number of the analysed file) -> tetrode the signal was recorded
# from, where it is not simply CSCn = TTn (copied files; user, 18 Dec 2026)
TETRODE_OVERRIDE = {
    ("Fa1059", 1): 1, ("Fa1059", 2): 2, ("Fa1059", 5): 8,
    ("Fa23BD", 1): 1, ("Fa23BD", 2): 2, ("Fa23BD", 5): 8,
}

# Tetrode positions in the drive diagram (x right, y up; circle radius 1),
# read off the user's sketch: septal hippocampus top-left, temporal bottom-right
DRIVE_XY = {7: (-0.38, 0.58), 2: (0.19, 0.59), 6: (-0.69, 0.14), 3: (0.60, 0.10),
            5: (-0.61, -0.45), 4: (0.55, -0.47), 8: (-0.28, -0.74), 1: (0.12, -0.78)}

# (outcome column, label, colormap) -- the sign colours of v14's DUNN_SIGN_CLASSES
SIGN_OUTCOMES = [("sig_neg", "Significant negative", "Blues"),
                 ("sig_pos", "Significant positive", "Reds")]
TEST_OUTCOMES = [("sig_neg", "significant negative"), ("sig_pos", "significant positive"),
                 ("sig_any", "significant, either sign")]
# A logistic fit needs at least this many significant AND non-significant files
# (after the animal selection); fewer -> not fitted (one event gave p = 0)
MIN_EVENTS = 5
NO_DATA_COLOR = '#EEEEEE'
DPI = 200


# %% ==================== Data =====================================================

def load_ncs_list(path=NCS_FILE_LIST_CSV):
    """Analysed .ncs files (Make_NcsFileList.py list) with the session name v14
    gives them (recording folder with '_' + file stem) and their copies."""
    lst = pd.read_csv(path)
    lst["Session"] = (lst["folder"].str.replace("\\", "_", regex=False).str.replace("/", "_", regex=False)
                      + "_" + lst["file_name"].str.replace(r"\.ncs$", "", regex=True))
    lst["copies"] = lst["copies"].fillna("")
    return lst[["Session", "file_name", "n_copies", "copies"]]


def tetrode_of(animal, csc, has_copies):
    """Tetrode a file's signal was recorded from: TETRODE_OVERRIDE, else CSCn =
    TTn. A copied file must be in TETRODE_OVERRIDE (its name may not be its source)."""
    key = (animal, int(csc))
    if key in TETRODE_OVERRIDE:
        return TETRODE_OVERRIDE[key]
    if has_copies:
        raise ValueError(f"{animal} CSC{csc}: the file has copies but no entry in TETRODE_OVERRIDE -- "
                         f"add which tetrode the signal was recorded from.")
    return int(csc)


def load_fits(path=FITS_XLSX):
    """Per-file fits of both measures, long, with CSC, Tetrode, Rank and the
    outcome columns (fitted files only get them; not-fitted rows kept, fitted False)."""
    lst = load_ncs_list()
    parts = []
    for col, label in MEASURES:
        f = pd.read_excel(path, sheet_name=col).rename(columns={"File": "Session"})
        f["measure"], f["measure_label"] = col, label
        parts.append(f)
    d = pd.concat(parts, ignore_index=True)
    d = d.merge(lst, on="Session", how="left", validate="many_to_one")
    missing = d.loc[d["file_name"].isna(), "Session"].unique()
    if len(missing):
        raise ValueError(f"{len(missing)} file(s) of the fits are not in {NCS_FILE_LIST_CSV}, e.g. {missing[:3]}")
    d["CSC"] = d["Session"].str.extract(r"_CSC(\d+)ch\d", expand=False).astype(int)
    d["Tetrode"] = [tetrode_of(a, c, n > 0) for a, c, n in zip(d["Animal"], d["CSC"], d["n_copies"])]
    d["Rank"] = d["Tetrode"].map(ST_RANK)
    d["fitted"] = d["beta1"].notna()
    sig = d["significant"].astype(bool) & d["fitted"]
    d["sig_neg"] = (sig & (d["beta1"] < 0)).astype(int)
    d["sig_pos"] = (sig & (d["beta1"] > 0)).astype(int)
    d["sig_any"] = sig.astype(int)
    return d


def count_table(d):
    """Per measure, animal ('All' = pooled) and tetrode: fitted files, significant
    negative / positive / either, and their % of the fitted files."""
    rows = []
    fitted = d[d["fitted"]]
    for col, _label in MEASURES:
        fm = fitted[fitted["measure"] == col]
        for animal in [*tvs.ordered_animals(d["Animal"]), "All"]:
            fa = fm if animal == "All" else fm[fm["Animal"] == animal]
            for tt in SEPTOTEMPORAL_ORDER:
                ft = fa[fa["Tetrode"] == tt]
                n = len(ft)
                row = {"measure": col, "Animal": animal, "Tetrode": tt, "Rank": ST_RANK[tt],
                       "n_fitted": n,
                       "n_not_fitted": int(((d["measure"] == col) & ~d["fitted"] & (d["Tetrode"] == tt)
                                            & ((d["Animal"] == animal) | (animal == "All"))).sum())}
                for oc, _l, *_ in TEST_OUTCOMES:
                    k = int(ft[oc].sum())
                    row[f"n_{oc}"] = k
                    row[f"pct_{oc}"] = 100 * k / n if n else np.nan
                rows.append(row)
    return pd.DataFrame(rows)


# %% ==================== Trend test ===============================================

def logistic_trend(d):
    """Per measure and TEST_OUTCOMES outcome: logistic regression of the outcome
    on the septo-temporal rank with an Animal fixed effect, over the fitted
    files of animals with >= 2 tetrodes and both outcomes present."""
    rows = []
    for col, label in MEASURES:
        fm = d[(d["measure"] == col) & d["fitted"]]
        for oc, oc_label in TEST_OUTCOMES:
            keep = [a for a, g in fm.groupby("Animal")
                    if g["Tetrode"].nunique() >= 2 and 0 < g[oc].sum() < len(g)]
            g = fm[fm["Animal"].isin(keep)].copy()
            row = {"measure": col, "outcome": oc_label, "animals_used": ", ".join(tvs.ordered_animals(keep)),
                   "animals_left_out": ", ".join(a for a in tvs.ordered_animals(fm["Animal"]) if a not in keep),
                   "n_files": len(g), "n_events": int(g[oc].sum()) if len(g) else 0,
                   "tetrodes_used": ", ".join(f"TT{t}" for t in sorted(g["Tetrode"].unique(), key=ST_RANK.get)),
                   "beta_rank": np.nan, "beta_se": np.nan, "OR_per_rank_step": np.nan,
                   "OR_CI_low": np.nan, "OR_CI_high": np.nan, "p_model": np.nan, "p_cluster_recording": np.nan,
                   "note": ""}
            if g.empty or g["Rank"].nunique() < 2:
                row["note"] = "not fitted: < 2 tetrodes in animals with both outcomes"
                rows.append(row)
                continue
            if min(row["n_events"], row["n_files"] - row["n_events"]) < MIN_EVENTS:
                row["note"] = (f"not fitted: {row['n_events']} significant / {row['n_files']} files "
                               f"(< {MIN_EVENTS} of either outcome)")
                rows.append(row)
                continue
            formula = f"{oc} ~ Rank" + (" + C(Animal)" if g["Animal"].nunique() > 1 else "")
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    m = smf.logit(formula, data=g).fit(disp=False, maxiter=200)
                    groups = pd.factorize(g["Recording"])[0]
                    mc = smf.logit(formula, data=g).fit(disp=False, maxiter=200, cov_type="cluster",
                                                        cov_kwds={"groups": groups})
                b, se = m.params["Rank"], m.bse["Rank"]
                lo, hi = m.conf_int().loc["Rank"]
                row.update(beta_rank=b, beta_se=se, OR_per_rank_step=np.exp(b), OR_CI_low=np.exp(lo),
                           OR_CI_high=np.exp(hi), p_model=m.pvalues["Rank"],
                           p_cluster_recording=mc.pvalues["Rank"],
                           note="" if m.mle_retvals.get("converged", True) else "did not converge")
            except Exception as exc:          # e.g. perfect separation
                row["note"] = f"not fitted: {type(exc).__name__}: {exc}"
            row["formula"] = formula
            rows.append(row)
    return pd.DataFrame(rows)


# %% ==================== Figures ==================================================

def _tt_label(tt, with_data):
    pos = {1: "  septal", len(SEPTOTEMPORAL_ORDER): "  temporal"}.get(ST_RANK[tt], "")
    return f"TT{tt}{pos}" + ("" if with_data else "\n(no LFP)")


def plot_heatmap(counts, out_path):
    """One panel per measure and sign: tetrodes (rows, septal top) x animals + All."""
    animals = [a for a in counts["Animal"].unique() if a != "All"] + ["All"]
    has_data = counts[counts["Animal"] == "All"].groupby("Tetrode")["n_fitted"].sum() > 0
    n_r, n_c = len(SEPTOTEMPORAL_ORDER), len(animals)
    panels = [(col, label, oc, oc_label, cmap) for col, label in MEASURES
              for oc, oc_label, cmap in SIGN_OUTCOMES]
    fig, axes = plt.subplots(1, len(panels), figsize=(3.1 * len(panels) + 1.2, 6.4), sharey=True)
    norm = Normalize(0, 100)
    images = {}
    for ax, (col, label, oc, oc_label, cmap) in zip(axes, panels):
        c = counts[counts["measure"] == col]
        pct = np.full((n_r, n_c), np.nan)
        for i, tt in enumerate(SEPTOTEMPORAL_ORDER):
            for j, a in enumerate(animals):
                r = c[(c["Tetrode"] == tt) & (c["Animal"] == a)].iloc[0]
                pct[i, j] = r[f"pct_{oc}"]
                if r["n_fitted"]:
                    txt_color = "white" if r[f"pct_{oc}"] >= 55 else "#222222"
                    ax.text(j, i, f"{int(r[f'n_{oc}'])}/{int(r['n_fitted'])}\n{r[f'pct_{oc}']:.0f}%",
                            ha="center", va="center", fontsize=7.5, color=txt_color,
                            fontweight="bold" if a == "All" else "normal")
        cm = plt.get_cmap(cmap).copy()
        cm.set_bad(NO_DATA_COLOR)
        images[oc] = ax.imshow(np.ma.masked_invalid(pct), cmap=cm, norm=norm, aspect="auto")
        ax.set_xticks(range(n_c), animals, rotation=45, ha="right", fontsize=8.5)
        ax.set_yticks(range(n_r), [_tt_label(t, has_data.get(t, False)) for t in SEPTOTEMPORAL_ORDER],
                      fontsize=8.5)
        ax.set_xticks(np.arange(-0.5, n_c), minor=True)
        ax.set_yticks(np.arange(-0.5, n_r), minor=True)
        ax.grid(which="minor", color="white", linewidth=2)
        ax.tick_params(which="both", length=0)
        ax.axvline(n_c - 1.5, color="#444444", linewidth=1.2)     # animals | pooled
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_title(f"{label}\n{oc_label}", fontsize=10)
    axes[0].annotate("", xy=(-0.42, 0.02), xytext=(-0.42, 0.98), xycoords="axes fraction",
                     arrowprops=dict(arrowstyle="->", color="#555555", lw=1.2))
    axes[0].text(-0.47, 0.5, "septal  →  temporal", rotation=90, transform=axes[0].transAxes,
                 ha="center", va="center", fontsize=9, color="#555555")
    fig.tight_layout(rect=(0, 0.1, 0.93, 1))
    for k, (oc, oc_label, _cmap) in enumerate(SIGN_OUTCOMES):
        cax = fig.add_axes((0.945, 0.55 - 0.42 * k, 0.012, 0.35))
        cb = fig.colorbar(images[oc], cax=cax)
        cb.set_label(f"% of fitted files,\n{oc_label.lower()}", fontsize=8)
        cb.ax.tick_params(labelsize=7.5)
    note = ("Cells: significant / fitted .ncs files (one file = one tetrode in one recording) and %; gray = no "
            "LFP from that tetrode in that animal. Significant = v14 Dunn WLS fit, p < 0.05/k (k = fitted files "
            "of the recording). Not-fitted files are left out. Fa1059 / Fa23BD files are copies: their signals "
            "are placed at the tetrodes they were recorded from (CSC1 → TT1, CSC2 → TT2, CSC5 → TT8).")
    fig.text(0.47, 0.01, textwrap.fill(note, 175), ha="center", va="bottom", fontsize=7.5, color="#444444")
    fig.savefig(out_path, dpi=DPI, bbox_inches="tight")
    plt.close(fig)


def plot_drive_map(counts, out_path):
    """Pooled % (all animals) of each measure and sign at the tetrode positions
    of the drive diagram; tetrodes without LFP drawn hollow."""
    pooled = counts[counts["Animal"] == "All"]
    fig, axes = plt.subplots(len(MEASURES), len(SIGN_OUTCOMES), figsize=(9, 9.2))
    norm = Normalize(0, 100)
    for i, (col, label) in enumerate(MEASURES):
        for j, (oc, oc_label, cmap) in enumerate(SIGN_OUTCOMES):
            ax = axes[i, j]
            c = pooled[pooled["measure"] == col].set_index("Tetrode")
            ax.add_patch(Circle((0, 0), 1, fill=False, color="#333333", lw=1.5))
            for tt, (x, y) in DRIVE_XY.items():
                r = c.loc[tt]
                if r["n_fitted"]:
                    v = r[f"pct_{oc}"]
                    ax.add_patch(Circle((x, y), 0.17, color=plt.get_cmap(cmap)(norm(v)), ec="#333333", lw=0.8))
                    ax.text(x, y + 0.03, f"TT{tt}", ha="center", va="bottom", fontsize=8.5, fontweight="bold",
                            color="white" if v >= 55 else "#222222")
                    ax.text(x, y - 0.01, f"{int(r[f'n_{oc}'])}/{int(r['n_fitted'])}\n{v:.0f}%", ha="center",
                            va="top", fontsize=7, color="white" if v >= 55 else "#222222")
                else:
                    ax.add_patch(Circle((x, y), 0.17, fill=False, ec="#AAAAAA", lw=0.8, ls="--"))
                    ax.text(x, y, f"TT{tt}\nno LFP", ha="center", va="center", fontsize=7.5, color="#888888")
            ax.text(-1.08, 1.02, "Septal", ha="left", va="bottom", fontsize=9)
            ax.text(1.08, -1.05, "Temporal", ha="right", va="top", fontsize=9)
            ax.set_xlim(-1.2, 1.2)
            ax.set_ylim(-1.25, 1.2)
            ax.set_aspect("equal")
            ax.axis("off")
            ax.set_title(f"{label}\n{oc_label}", fontsize=10)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    note = ("All animals pooled: significant / fitted .ncs files at each tetrode's place in the drive (layout from "
            "the drive diagram, same in all animals). Colour scales 0–100 % (blue: negative, red: positive). "
            "Septal → temporal order: " + " > ".join(str(t) for t in SEPTOTEMPORAL_ORDER) + ".")
    fig.text(0.5, 0.01, textwrap.fill(note, 130), ha="center", va="bottom", fontsize=7.5, color="#444444")
    fig.savefig(out_path, dpi=DPI, bbox_inches="tight")
    plt.close(fig)


# %% ==================== Summary text =============================================

def summary_lines(d, counts, trend):
    lines = [f"Theta vs speed per tetrode (fits: {FITS_XLSX})",
             "Septal -> temporal: " + " > ".join(f"TT{t}" for t in SEPTOTEMPORAL_ORDER),
             "File -> tetrode: " + "; ".join(
                 f"{a} CSC{c} -> TT{t}" for (a, c), t in
                 sorted(d.groupby(["Animal", "CSC"])["Tetrode"].first().items())),
             ""]
    for col, label in MEASURES:
        lines.append(f"{label} [{col}], all animals pooled (sig- / sig+ of fitted files):")
        c = counts[(counts["measure"] == col) & (counts["Animal"] == "All") & (counts["n_fitted"] > 0)]
        for r in c.itertuples():
            lines.append(f"  TT{r.Tetrode} (rank {r.Rank}): n = {r.n_fitted}; negative {r.n_sig_neg} "
                         f"({r.pct_sig_neg:.0f}%), positive {r.n_sig_pos} ({r.pct_sig_pos:.0f}%)")
        lines.append("  Logistic regression, outcome ~ rank + C(Animal) (beta > 0: more likely temporal):")
        for r in trend[trend["measure"] == col].itertuples():
            if np.isfinite(r.beta_rank):
                lines.append(f"    {r.outcome}: beta = {r.beta_rank:.3f} (OR {r.OR_per_rank_step:.2f} per step, "
                             f"95% CI {r.OR_CI_low:.2f}-{r.OR_CI_high:.2f}), p = {r.p_model:.3g}, "
                             f"cluster-robust p = {r.p_cluster_recording:.3g}; {r.n_events}/{r.n_files} files, "
                             f"{r.tetrodes_used}; animals {r.animals_used}"
                             + (f" (left out: {r.animals_left_out})" if r.animals_left_out else "")
                             + (f" [{r.note}]" if r.note else ""))
            else:
                lines.append(f"    {r.outcome}: {r.note}")
        lines.append("")
    return lines


# %% ==================== Driver ===================================================

if __name__ == "__main__":
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    d = load_fits()
    counts = count_table(d)
    trend = logistic_trend(d)

    mapping = (d.groupby(["Animal", "CSC", "Tetrode", "Rank"]).agg(copies=("copies", "first"),
                                                                    n_files=("Session", "nunique"))
                 .reset_index())
    per_file = d[["Animal", "Recording", "Session", "file_name", "copies", "CSC", "Tetrode", "Rank", "measure",
                  "beta1", "pvalue", "alpha", "significant", "class", "fitted", "sig_neg", "sig_pos", "sig_any"]]
    with pd.ExcelWriter(OUT_DIR / "Tetrode_SeptoTemporal.xlsx") as xw:
        per_file.rename(columns={"Session": "File"}).to_excel(xw, sheet_name="per_file", index=False)
        counts.to_excel(xw, sheet_name="counts", index=False)
        trend.to_excel(xw, sheet_name="logistic", index=False)
        mapping.to_excel(xw, sheet_name="mapping", index=False)

    plot_heatmap(counts, OUT_DIR / "Tetrode_SeptoTemporal_Heatmap.png")
    plot_drive_map(counts, OUT_DIR / "Tetrode_SeptoTemporal_DriveMap.png")

    lines = summary_lines(d, counts, trend)
    (OUT_DIR / "Tetrode_SeptoTemporal_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"Saved -> {OUT_DIR}")
