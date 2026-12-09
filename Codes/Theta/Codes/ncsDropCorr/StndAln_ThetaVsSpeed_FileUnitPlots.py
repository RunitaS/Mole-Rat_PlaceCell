"""
Re-draw the file-unit figures of ThetaVsSpeed_v10_Ferret_Mobility.py from its
saved per-time-bin parquet, without re-processing the .ncs files.

Changes of 9 Dec 2026 drawn here (all code is imported from the v10 script):
  * Fig3_file_slopes_<measure>.png + Fig3_group_slopes_<measure>.xlsx: one dot
    per .ncs FILE (before: Fig3_recording_slopes_, files averaged per session),
    significant files (p < 0.05 / k) outlined; t + Wilcoxon on the files and
    LMM beta1 ~ 1 + (1 | Recording).
  * IndividualCorrel_PercentPositive.png, IndividualCorrel_BothSignificant
    .png/.xlsx and IndividualCorrel_per_file.xlsx with the FILE as the unit.
  * New IndividualCorrel_AllFilesSignificant.png/.xlsx: sessions (recording
    folders) whose fitted files are all significant, Frequency and PowerdB.
    100% bars of all sessions: the all-significant part split by sign (red /
    blue / violet) and, within each, by the session's number of fitted files
    (light = 1 file -> dark = most files); the other sessions in light gray.
    Thin segments are labelled beside the bar. Broken y-axis: 0 to (largest
    all-significant % of the two measures + 2), then '~', then a short panel
    up to 100%. The workbook adds counts by
    number of files (sheet counts_by_n_files).
  * Comparisons/ (arena / session-type / animal-controlled) with the file as
    the unit (RUN_COMPARISONS; this part also refits the per-group mixed models).

The per-file correlation PNGs in IndivdualCorrel/ do not change and are only
redrawn with REDRAW_FILE_PLOTS = True. Files from the earlier recording-unit
run (Fig3_recording_slopes_*.png, RecFileStats/) are left in place.
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import pandas as pd  # noqa: E402

CODE_DIR = r'C:\Runita\NMR\Mole-Rat_PlaceCell\Codes\Theta\Codes\ncsDropCorr'
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)
import ThetaVsSpeed_v10_Ferret_Mobility as tvs   # noqa: E402

# Per-time-bin parquet written by the v10 run (theta-filtered bins). None: the
# first that exists of tvs.OUTPUT_PARQUET (Regrid-only v10:
# Mobility_v6_ACGThetaFilt/ThetaVsSpeed_Mobility_out.parquet) and the Regrid
# folder of the earlier three-mapping v10 run
# (Mobility_v6_ACGThetaFilt/Regrid/ThetaVsSpeed_Mobility_out.parquet; same bins).
PARQUET = None
# Output folder. None: the parquet's own folder (the v10 results folder).
OUT_DIR = None
# Redraw the per-file correlation PNGs (unchanged by the file-unit switch).
REDRAW_FILE_PLOTS = False
# Redraw the arena / session-type comparisons (slower: refits the mixed models).
RUN_COMPARISONS = True


def use_output_dir(out_dir):
    """Point the v10 module's output paths at `out_dir`."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tvs.OUTPUT_DIR = out_dir
    tvs.INDIV_DIR = out_dir / 'IndivdualCorrel'
    tvs.REC_FILE_DIR = out_dir / 'RecFileStats'
    tvs.COMPARISON_DIR = out_dir / 'Comparisons'


def default_parquet():
    """tvs.OUTPUT_PARQUET, else the earlier run's Regrid/ parquet."""
    main_pq = Path(tvs.OUTPUT_PARQUET)
    for p in (main_pq, main_pq.parent / 'Regrid' / main_pq.name):
        if p.is_file():
            return p
    raise FileNotFoundError(f'No {main_pq.name} in {main_pq.parent} or its Regrid folder; set PARQUET')


def main(parquet=PARQUET, out_dir=OUT_DIR):
    parquet = Path(parquet) if parquet is not None else default_parquet()
    out_dir = Path(out_dir) if out_dir is not None else parquet.parent
    use_output_dir(out_dir)
    df = pd.read_parquet(parquet)
    print(f'{len(df)} time bins, {df["Session"].nunique()} files, {df["Recording"].nunique()} '
          f'sessions from {parquet}\nOutput -> {out_dir}  (unit: {tvs.unit_name()})')

    # Fig. 3 per-file OLS: one dot per file
    tvs.run_speed_vs_theta_persession_stats(df)

    # individual-file classes: % summary, both significant, all files significant, tables
    if REDRAW_FILE_PLOTS:
        tvs.run_individual_correlations(df)
    else:
        cls_long, files_long, *_ = tvs.individual_fit_classes(df)
        tvs.plot_percent_positive(cls_long, out_dir / "IndividualCorrel_PercentPositive.png")
        tvs.save_both_significant(cls_long, out_dir)
        tvs.save_all_files_significant(files_long, out_dir)
        tvs.save_individual_correl_tables(cls_long, files_long,
                                          out_dir / "IndividualCorrel_per_file.xlsx")

    if RUN_COMPARISONS:
        tvs.run_arena_session_comparisons(df)
    print('Done.')


if __name__ == '__main__':
    main()
