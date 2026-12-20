"""
STANDALONE: ThetaVsSpeed_v15_Unsmoothed.py -- the v14 speed-vs-theta analysis
with NOTHING smoothed (19 Dec 2026, user's choice) -- on the per-time-bin rows
saved by the v14 run of 17 Dec 2026, so no .ncs file is re-read.

The 17 Dec v14 run Gaussian-smoothed speed and theta (0.3 s sigma within
unbroken runs of time bins) and kept the unsmoothed values as <column>_raw in
its parquet. Here every column is put back to its unsmoothed value (speed,
Frequency, Power; PowerAbsdB = 10*log10(unsmoothed Power)), and the Mobile
flag (speed >= 4 cm/s), PowerdB / PowerRel and the dB baseline are recomputed
from them. Then everything is redone with v15's method (imported; its pipeline
is behind __main__):
  - Dunn et al. 2022 Fig. 3 per-file WLS fits + summary figures/stats
  - PC_bin and PC_cont (place-cell method) fits + summary figures/stats
  - per-file overview figures (Dunn fit, PC_bin fit, ACG epochs)
  - tetrode septo-temporal analysis of the Dunn fits
    (ThetaVsSpeed_v14_TetrodeSeptoTemporal.py's functions)
  - a comparison with the smoothed fits of 17 Dec (speed and theta smoothed),
    per file and as class counts.
(The tracking position is still cleaned and smoothed before speed is computed,
as in every version; that is in the saved parquet's speed already.)

Input : v14 OUTPUT_DIR (Mobility_v14_RegCorrected_4cmsBins)
          ThetaVsSpeed_Mobility_out.parquet   (time bins, smoothed, *_raw unsmoothed)
          ACG_epochs.parquet                  (ACG epoch rows, for the per-file figures)
          DunnFig3/DunnFig3_fits.xlsx, PC_bin/PC_bin_fits.xlsx, PC_cont/PC_cont_fits.xlsx
                                              (smoothed fits, for the comparison only)
Output: v15 OUTPUT_DIR (Mobility_v15_Unsmoothed), or the folder given as the
        first command-line argument:
  ThetaVsSpeed_Unsmoothed.parquet          time bins used here
  dB_baseline_coverage.xlsx
  DunnFig3/DunnFig3_fits.xlsx, DunnFig3_speed_bins.xlsx, DunnFig3_summary.txt,
           PerFile/<file>.png              (per-file figures, three sections)
  DunnFig3_AllFiles*.png, FileSlopes_<measure>.png/.xlsx,
  IndividualCorrel_*.png/.xlsx             (summary figures + stats of the Dunn fits)
  PC_bin/, PC_cont/                        (place-cell method, fits + figures + stats)
  TetrodeSeptoTemporal/                    (septo-temporal counts, logistic trend, figures)
  Smoothed_vs_Unsmoothed.xlsx/.txt         (17 Dec smoothed fits vs these)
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

import ThetaVsSpeed_v15_Unsmoothed as tvs   # noqa: E402

# %% ==================== Configuration ===========================================

# Nothing smoothed (v15's setting; set here too so this script never smooths)
tvs.SMOOTH_COLUMNS = []

V14_DIR = Path(tvs.ROOT_DIR) / 'Results' / 'ThetaVsSpeed' / 'Mobility_v14_RegCorrected_4cmsBins'
SRC_PARQUET = V14_DIR / 'ThetaVsSpeed_Mobility_out.parquet'     # v14 time bins (17 Dec)
SRC_ACG_PARQUET = V14_DIR / 'ACG_epochs.parquet'                # v14 ACG epoch rows
OLD_FITS = {                                                    # smoothed fits (17 Dec)
    'Dunn':    V14_DIR / tvs.DUNN_DIR.name / 'DunnFig3_fits.xlsx',
    'PC_bin':  V14_DIR / tvs.PC_BIN_DIR.name / 'PC_bin_fits.xlsx',
    'PC_cont': V14_DIR / tvs.PC_CONT_DIR.name / 'PC_cont_fits.xlsx',
}

OUT_DIR = Path(sys.argv[1]) if len(sys.argv) > 1 else tvs.OUTPUT_DIR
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

def load_unsmoothed_bins(path=SRC_PARQUET):
    """The v14 time bins with every column put back to its unsmoothed value
    (<column>_raw) and nothing smoothed again; Mobile, PowerAbsdB, PowerdB,
    PowerRel recomputed. Checked against the source parquet."""
    src = pd.read_parquet(path)
    missing = [c for c in ("Speed_raw", "Frequency_raw", "Power_raw") if c not in src.columns]
    if missing:
        raise ValueError(f"{path} has no {missing}: not a smoothed v14 parquet")
    d = tvs.smooth_time_bins(src)

    # checks: speed and theta = the unsmoothed values, Mobile from unsmoothed speed
    s = src.sort_values(["Session", "Time"]).reset_index(drop=True)
    assert len(s) == len(d) and (s["Session"].to_numpy() == d["Session"].to_numpy()).all()
    for new, old in (("Speed", "Speed_raw"), ("Frequency", "Frequency_raw"), ("Power", "Power_raw")):
        assert np.allclose(d[new].to_numpy(dtype=float), s[old].to_numpy(dtype=float), equal_nan=True), \
            f"{new} differs from the source {old}"
    assert not any(c.endswith("_raw") for c in d.columns), "something was smoothed (tvs.SMOOTH_COLUMNS)"
    assert (d["Mobile"].to_numpy() == (d["Speed"] >= tvs.MIN_SPEED_CMS).to_numpy()).all()
    print(f"Read {len(s)} time-bin rows of {s['Session'].nunique()} files <- {path}")
    for col, unit in (("Speed", "cm/s"), ("Frequency", "Hz")):
        diff = (s[col] - s[f"{col}_raw"]).abs()
        print(f"  {col} now unsmoothed: |smoothed - unsmoothed| median {diff.median():.3f} {unit}, "
              f"max {diff.max():.2f} {unit}")
    changed = int((d["Mobile"].to_numpy() != s["Mobile"].to_numpy()).sum())
    print(f"  Mobile (speed >= {tvs.MIN_SPEED_CMS:g} cm/s) changed in {changed} of {len(d)} time bins "
          f"({(~d['Mobile']).mean():.1%} now immobile)")
    return d


def save_baseline_coverage(df, out_dir):
    """v15's dB_baseline_coverage.xlsx -> `out_dir` (v15 writes it to its OUTPUT_DIR)."""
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
    lines = ["Speed and theta UNSMOOTHED (v15).", *st.summary_lines(d, counts, trend)]
    (out_dir / "Tetrode_SeptoTemporal_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"Saved -> {out_dir}")


# %% ==================== Smoothed vs. unsmoothed ===================================

def _read_fits(path, sheet, file_col, slope_col, p_col):
    f = pd.read_excel(path, sheet_name=sheet)
    return f.rename(columns={file_col: "File", slope_col: "slope", p_col: "p"})[
        ["Animal", "Recording", "File", "slope", "p", "significant", "class"]]


def compare_smoothed_unsmoothed(out_dir):
    """Per method and measure: per-file slope, p and class of the smoothed fits
    (17 Dec, OLD_FITS: speed and theta smoothed) and the unsmoothed fits (this
    run), and the number of files per class in each -> Smoothed_vs_Unsmoothed.xlsx/.txt."""
    count_rows, per_file, lines = [], {}, [
        "Speed vs. theta fits: speed and theta smoothed (v14 run of 17 Dec 2026) vs. nothing smoothed "
        "(v15, this run).", ""]
    for method, new_path, sheets, file_col, slope_col, p_col in FIT_TABLES:
        old_path = OLD_FITS[method]
        if not old_path.is_file():
            lines.append(f"{method}: no smoothed fits at {old_path} -- not compared")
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
    with pd.ExcelWriter(out_dir / "Smoothed_vs_Unsmoothed.xlsx") as xw:
        pd.DataFrame(count_rows).to_excel(xw, sheet_name="counts", index=False)
        for name, m in per_file.items():
            m.to_excel(xw, sheet_name=name, index=False)
    (out_dir / "Smoothed_vs_Unsmoothed.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"Saved -> {out_dir / 'Smoothed_vs_Unsmoothed.xlsx'}")


# %% ==================== Run ======================================================

if __name__ == '__main__':
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print(f'Output -> {OUT_DIR}')
    print(f'Smoothed columns: {tvs.SMOOTH_COLUMNS} ({tvs.smooth_txt()})')

    df = load_unsmoothed_bins()
    df.to_parquet(OUT_DIR / 'ThetaVsSpeed_Unsmoothed.parquet', index=False)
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

    # settings of this run: v15's metadata plus the inputs used here, and copies
    # of this script and the place-cell module (v15's save_run_metadata copies v15)
    tvs.save_run_metadata(META_DIR)
    meta = pd.read_csv(META_DIR / 'run_metadata.csv')
    extra = pd.DataFrame({'parameter': ['standalone_script', 'smoothing', 'SMOOTH_COLUMNS (this run)',
                                        'input_parquet', 'input_acg_parquet', 'standalone_out_dir'],
                          'value': [Path(__file__).name if '__file__' in globals() else
                                    'StndAln_ThetaVsSpeed_v15_Unsmoothed.py',
                                    'none: Speed / Frequency / Power / PowerAbsdB unsmoothed (from <column>_raw '
                                    'of the input parquet)',
                                    str(tvs.SMOOTH_COLUMNS), str(SRC_PARQUET), str(SRC_ACG_PARQUET), str(OUT_DIR)]})
    pd.concat([extra, meta], ignore_index=True).to_csv(META_DIR / 'run_metadata.csv', index=False)
    if '__file__' in globals():
        shutil.copy2(Path(__file__).resolve(), META_DIR)
    shutil.copy2(Path(tvs.pc.__file__).resolve(), META_DIR)
    print(f'Saved run settings -> {META_DIR}')
