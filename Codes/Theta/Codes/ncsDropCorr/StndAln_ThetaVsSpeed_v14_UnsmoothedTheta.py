"""
STANDALONE: the v14 speed-vs-theta analysis redone with UNSMOOTHED theta
(19 Dec 2026, user's choice), on the per-time-bin rows saved by the v14 run of
17 Dec 2026, so no .ncs file is re-read.

The 17 Dec v14 run Gaussian-smoothed speed AND theta (Frequency, Power,
PowerAbsdB; 0.3 s sigma within unbroken runs of time bins) before every
analysis, and kept the unsmoothed values as <column>_raw in its parquet. Here:
  * theta frequency and power are put back to their unsmoothed values
    (<column>_raw), speed stays smoothed (SMOOTH_COLUMNS = ["Speed"], the same
    smoothing as before, so Mobile and the speed bins are unchanged);
  * PowerAbsdB = 10*log10(unsmoothed Power), PowerdB / PowerRel / the dB
    baseline recomputed from the unsmoothed power;
  * everything that used the smoothed theta is redone with the method of
    ThetaVsSpeed_v14_RegCorrected.py (imported; its pipeline is behind __main__):
      - Dunn et al. 2022 Fig. 3 per-file WLS fits + summary figures/stats
      - PC_bin and PC_cont (place-cell method) fits + summary figures/stats
      - per-file overview figures (Dunn fit, PC_bin fit, ACG epochs)
      - tetrode septo-temporal analysis of the Dunn fits
        (ThetaVsSpeed_v14_TetrodeSeptoTemporal.py)
  * a comparison of the smoothed-theta (17 Dec) and unsmoothed-theta fits, per
    file and as class counts.

Input : v14 OUTPUT_DIR (Mobility_v14_RegCorrected_4cmsBins)
          ThetaVsSpeed_Mobility_out.parquet   (time bins, theta smoothed, *_raw unsmoothed)
          ACG_epochs.parquet                  (ACG epoch rows, for the per-file figures)
          DunnFig3/DunnFig3_fits.xlsx, PC_bin/PC_bin_fits.xlsx, PC_cont/PC_cont_fits.xlsx
                                              (smoothed-theta fits, for the comparison only)
Output: v14 OUTPUT_DIR / UnsmoothedTheta, or the folder given as the first
        command-line argument (the smoothed-theta results are left as they are):
  ThetaVsSpeed_UnsmoothedTheta.parquet     time bins used here
  dB_baseline_coverage.xlsx
  DunnFig3/DunnFig3_fits.xlsx, DunnFig3_speed_bins.xlsx, DunnFig3_summary.txt,
           PerFile/<file>.png              (per-file figures, three sections)
  DunnFig3_AllFiles*.png, FileSlopes_<measure>.png/.xlsx,
  IndividualCorrel_*.png/.xlsx             (summary figures + stats of the Dunn fits)
  PC_bin/, PC_cont/                        (place-cell method, fits + figures + stats)
  TetrodeSeptoTemporal/                    (septo-temporal counts, logistic trend, figures)
  Smoothed_vs_Unsmoothed_theta.xlsx/.txt   (old vs new fits)
  meta/                                    (run settings + script copies)
"""

import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(r'C:\Runita\NMR\Mole-Rat_PlaceCell\Codes\Theta\Codes\ncsDropCorr')
try:
    HERE = Path(__file__).resolve().parent
except NameError:      # run cell-by-cell
    pass
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import ThetaVsSpeed_v14_RegCorrected as tvs   # noqa: E402

# %% ==================== Configuration ===========================================

# Only speed is smoothed; theta (Frequency, Power, PowerAbsdB) is not. Set here
# as well as in v14, so this script gives unsmoothed theta whatever v14 says.
tvs.SMOOTH_COLUMNS = ["Speed"]

V14_DIR = tvs.OUTPUT_DIR                                        # Mobility_v14_RegCorrected_4cmsBins
SRC_PARQUET = V14_DIR / 'ThetaVsSpeed_Mobility_out.parquet'     # v14 time bins (17 Dec)
SRC_ACG_PARQUET = V14_DIR / 'ACG_epochs.parquet'                # v14 ACG epoch rows
OLD_FITS = {                                                    # smoothed-theta fits (17 Dec)
    'Dunn':    V14_DIR / tvs.DUNN_DIR.name / 'DunnFig3_fits.xlsx',
    'PC_bin':  V14_DIR / tvs.PC_BIN_DIR.name / 'PC_bin_fits.xlsx',
    'PC_cont': V14_DIR / tvs.PC_CONT_DIR.name / 'PC_cont_fits.xlsx',
}

OUT_DIR = Path(sys.argv[1]) if len(sys.argv) > 1 else V14_DIR / 'UnsmoothedTheta'
DUNN_DIR = OUT_DIR / tvs.DUNN_DIR.name          # DunnFig3
BIN_DIR = OUT_DIR / tvs.PC_BIN_DIR.name         # PC_bin
CONT_DIR = OUT_DIR / tvs.PC_CONT_DIR.name       # PC_cont
SEPTO_DIR = OUT_DIR / 'TetrodeSeptoTemporal'
META_DIR = OUT_DIR / 'meta'

PLOT_PER_FILE = True        # one overview figure per .ncs file (219 files: the slowest step)
RUN_SEPTOTEMPORAL = True

# (method, new fits workbook, sheets, file column, slope column, p column)
FIT_TABLES = [
    ('Dunn',    DUNN_DIR / 'DunnFig3_fits.xlsx', [m[0] for m in tvs.DUNN_MEASURES], 'File', 'beta1', 'pvalue'),
    ('PC_bin',  BIN_DIR / 'PC_bin_fits.xlsx',    [m[0] for m in tvs.PC_MEASURES],   'Session', 'slope', 'p'),
    ('PC_cont', CONT_DIR / 'PC_cont_fits.xlsx',  [m[0] for m in tvs.PC_MEASURES],   'Session', 'slope', 'p'),
]
CLASSES = [c for c, _color in tvs.DUNN_SIGN_CLASSES]


# %% ==================== Data =====================================================

def load_unsmoothed_theta_bins(path=SRC_PARQUET):
    """The v14 time bins with theta put back to unsmoothed (from <column>_raw)
    and speed smoothed again (tvs.SMOOTH_COLUMNS = ["Speed"]); Mobile, PowerAbsdB,
    PowerdB, PowerRel recomputed. Checked against the source parquet."""
    src = pd.read_parquet(path)
    missing = [c for c in ("Speed_raw", "Frequency_raw", "Power_raw") if c not in src.columns]
    if missing:
        raise ValueError(f"{path} has no {missing}: not a smoothed v14 parquet")
    d = tvs.smooth_time_bins(tvs.unsmoothed_time_bins(src))

    # checks: theta = the unsmoothed values, speed = the same smoothed speed
    s = src.sort_values(["Session", "Time"]).reset_index(drop=True)
    assert len(s) == len(d) and (s["Session"].to_numpy() == d["Session"].to_numpy()).all()
    for new, old in (("Frequency", "Frequency_raw"), ("Power", "Power_raw"), ("Speed", "Speed")):
        a, b = d[new].to_numpy(dtype=float), s[old].to_numpy(dtype=float)
        assert np.allclose(a, b, equal_nan=True), f"{new} differs from the source {old}"
    assert (d["Mobile"].to_numpy() == s["Mobile"].to_numpy()).all(), "Mobile changed"
    assert not any(c in d.columns for c in ("Frequency_raw", "Power_raw", "PowerAbsdB_raw")), \
        "theta was smoothed (tvs.SMOOTH_COLUMNS)"
    df_ = (s["Frequency"] - s["Frequency_raw"]).abs()
    print(f"Read {len(s)} time-bin rows of {s['Session'].nunique()} files <- {path}")
    print(f"  theta now unsmoothed: |smoothed - unsmoothed| frequency median {df_.median():.3f} Hz, "
          f"max {df_.max():.2f} Hz (17 Dec values replaced); speed smoothed as before")
    return d


def save_baseline_coverage(df, out_dir):
    """v14's dB_baseline_coverage.xlsx (baseline power now from the unsmoothed
    power) -> `out_dir` (v14 writes it to its OUTPUT_DIR)."""
    keep = tvs.OUTPUT_DIR
    tvs.OUTPUT_DIR = out_dir
    try:
        tvs.save_baseline_coverage(df)
    finally:
        tvs.OUTPUT_DIR = keep


# %% ==================== Tetrode septo-temporal analysis ===========================

def run_septotemporal(fits_xlsx, out_dir):
    """ThetaVsSpeed_v14_TetrodeSeptoTemporal.py's run on the new Dunn fits."""
    import ThetaVsSpeed_v14_TetrodeSeptoTemporal as st
    st.FITS_XLSX = fits_xlsx            # also named in its summary text
    out_dir.mkdir(parents=True, exist_ok=True)
    d = st.load_fits(fits_xlsx)
    counts = st.count_table(d)
    trend = st.logistic_trend(d)
    mapping = (d.groupby(["Animal", "CSC", "Tetrode", "Rank"]).agg(copies=("copies", "first"),
                                                                    n_files=("Session", "nunique"))
                 .reset_index())
    per_file = d[["Animal", "Recording", "Session", "file_name", "copies", "CSC", "Tetrode", "Rank", "measure",
                  "beta1", "pvalue", "alpha", "significant", "class", "fitted", "sig_neg", "sig_pos", "sig_any"]]
    with pd.ExcelWriter(out_dir / "Tetrode_SeptoTemporal.xlsx") as xw:
        per_file.rename(columns={"Session": "File"}).to_excel(xw, sheet_name="per_file", index=False)
        counts.to_excel(xw, sheet_name="counts", index=False)
        trend.to_excel(xw, sheet_name="logistic", index=False)
        mapping.to_excel(xw, sheet_name="mapping", index=False)
    st.plot_heatmap(counts, out_dir / "Tetrode_SeptoTemporal_Heatmap.png")
    st.plot_drive_map(counts, out_dir / "Tetrode_SeptoTemporal_DriveMap.png")
    lines = ["Theta frequency and power UNSMOOTHED (speed smoothed).", *st.summary_lines(d, counts, trend)]
    (out_dir / "Tetrode_SeptoTemporal_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"Saved -> {out_dir}")


# %% ==================== Smoothed vs. unsmoothed theta =============================

def _read_fits(path, sheet, file_col, slope_col, p_col):
    f = pd.read_excel(path, sheet_name=sheet)
    return f.rename(columns={file_col: "File", slope_col: "slope", p_col: "p"})[
        ["Animal", "Recording", "File", "slope", "p", "significant", "class"]]


def compare_smoothed_unsmoothed(out_dir):
    """Per method and measure: per-file slope, p and class of the smoothed-theta
    fits (17 Dec, OLD_FITS) and the unsmoothed-theta fits (this run), and the
    number of files per class in each -> Smoothed_vs_Unsmoothed_theta.xlsx/.txt."""
    count_rows, per_file, lines = [], {}, [
        "Speed vs. theta fits: theta smoothed (v14 run of 17 Dec 2026) vs. theta unsmoothed (this run); "
        "speed smoothed in both.", ""]
    for method, new_path, sheets, file_col, slope_col, p_col in FIT_TABLES:
        old_path = OLD_FITS[method]
        if not old_path.is_file():
            lines.append(f"{method}: no smoothed-theta fits at {old_path} -- not compared")
            continue
        for sheet in sheets:
            old = _read_fits(old_path, sheet, file_col, slope_col, p_col)
            new = _read_fits(new_path, sheet, file_col, slope_col, p_col)
            m = old.merge(new, on=["Animal", "Recording", "File"], how="outer",
                          suffixes=("_smoothed", "_unsmoothed"), validate="one_to_one")
            m["class_changed"] = m["class_smoothed"].fillna("") != m["class_unsmoothed"].fillna("")
            per_file[f"{method}_{sheet}"[:31]] = m
            both = m["slope_smoothed"].notna() & m["slope_unsmoothed"].notna()
            r = (np.corrcoef(m.loc[both, "slope_smoothed"], m.loc[both, "slope_unsmoothed"])[0, 1]
                 if both.sum() > 2 else np.nan)
            row = {"method": method, "measure": sheet,
                   "n_fitted_smoothed": int(m["slope_smoothed"].notna().sum()),
                   "n_fitted_unsmoothed": int(m["slope_unsmoothed"].notna().sum()),
                   "slope_mean_smoothed": m["slope_smoothed"].mean(),
                   "slope_mean_unsmoothed": m["slope_unsmoothed"].mean(),
                   "slope_r_smoothed_vs_unsmoothed": r,
                   "n_class_changed": int(m["class_changed"].sum())}
            for c in CLASSES:
                row[f"{c} (smoothed)"] = int((m["class_smoothed"] == c).sum())
                row[f"{c} (unsmoothed)"] = int((m["class_unsmoothed"] == c).sum())
            count_rows.append(row)
            lines.append(
                f"{method:7s} {sheet:10s}: fitted {row['n_fitted_smoothed']} -> {row['n_fitted_unsmoothed']}; "
                f"mean slope {row['slope_mean_smoothed']:.4g} -> {row['slope_mean_unsmoothed']:.4g} "
                f"(r across files {r:.3f}); class changed in {row['n_class_changed']} files")
            lines.append("      " + "; ".join(f"{c}: {row[f'{c} (smoothed)']} -> {row[f'{c} (unsmoothed)']}"
                                              for c in CLASSES))
    if not count_rows:
        print("\n".join(lines))
        return
    with pd.ExcelWriter(out_dir / "Smoothed_vs_Unsmoothed_theta.xlsx") as xw:
        pd.DataFrame(count_rows).to_excel(xw, sheet_name="counts", index=False)
        for name, m in per_file.items():
            m.to_excel(xw, sheet_name=name, index=False)
    (out_dir / "Smoothed_vs_Unsmoothed_theta.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"Saved -> {out_dir / 'Smoothed_vs_Unsmoothed_theta.xlsx'}")


# %% ==================== Run ======================================================

if __name__ == '__main__':
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print(f'Output -> {OUT_DIR}')
    print(f'Smoothed columns: {tvs.SMOOTH_COLUMNS} ({tvs.smooth_txt()})')

    df = load_unsmoothed_theta_bins()
    df.to_parquet(OUT_DIR / 'ThetaVsSpeed_UnsmoothedTheta.parquet', index=False)
    save_baseline_coverage(df, OUT_DIR)
    acg_epochs = pd.read_parquet(SRC_ACG_PARQUET)
    print(f'Read {len(acg_epochs)} ACG epoch rows <- {SRC_ACG_PARQUET}')

    # Dunn et al. 2022 Fig. 3 method (fits, summary figures and stats)
    dunn_fits, dunn_bins, _summary = tvs.run_dunn_speed_theta(df, out_dir=DUNN_DIR, summary_dir=OUT_DIR,
                                                              plot_files=False)
    # place-cell method, PC_bin / PC_cont (fits, summary figures and stats)
    pc_fits_bin, _pc_fits_cont, pc_samples = tvs.run_pc_speed_theta(df, bin_dir=BIN_DIR, cont_dir=CONT_DIR)

    compare_smoothed_unsmoothed(OUT_DIR)
    if RUN_SEPTOTEMPORAL:
        run_septotemporal(DUNN_DIR / 'DunnFig3_fits.xlsx', SEPTO_DIR)
    if PLOT_PER_FILE:
        tvs.run_per_file_figures(df, dunn_fits, dunn_bins, pc_fits_bin, pc_samples, acg_epochs,
                                 out_dir=DUNN_DIR / 'PerFile')

    # settings of this run: v14's metadata plus the inputs used here, and copies
    # of this script and the place-cell module (v14's save_run_metadata copies v14)
    tvs.save_run_metadata(META_DIR)
    meta = pd.read_csv(META_DIR / 'run_metadata.csv')
    extra = pd.DataFrame({'parameter': ['standalone_script', 'theta_smoothing', 'SMOOTH_COLUMNS (this run)',
                                        'input_parquet', 'input_acg_parquet', 'standalone_out_dir'],
                          'value': [Path(__file__).name if '__file__' in globals() else
                                    'StndAln_ThetaVsSpeed_v14_UnsmoothedTheta.py',
                                    'none: Frequency / Power / PowerAbsdB unsmoothed (from <column>_raw of the '
                                    'input parquet); speed smoothed as in v14',
                                    str(tvs.SMOOTH_COLUMNS), str(SRC_PARQUET), str(SRC_ACG_PARQUET), str(OUT_DIR)]})
    pd.concat([extra, meta], ignore_index=True).to_csv(META_DIR / 'run_metadata.csv', index=False)
    if '__file__' in globals():
        shutil.copy2(Path(__file__).resolve(), META_DIR)
    shutil.copy2(Path(tvs.pc.__file__).resolve(), META_DIR)
    print(f'Saved run settings -> {META_DIR}')
