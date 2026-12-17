"""
STANDALONE: the v14 speed-vs-theta analysis on the per-time-bin rows and ACG
epoch table saved by the v12 run, so no .ncs file is re-read (v12-v14 share
the loading, cleaning, theta estimation and ACG theta-epoch selection).

The method lives in ThetaVsSpeed_v14_RegCorrected.py (imported here; its
pipeline is behind __main__). v14 = v13 with
  * 4 cm/s Dunn speed bins, no upper (90th-percentile) speed cut, and moving
    bins with < 0.2 % of the file's moving epochs dropped (the PC_bin rule);
  * per-file figures with three sections: the Dunn fit, the PC_bin fit and the
    file's ACG theta epochs (frequency vs. peak range, speed in discrete bands);
  * (17 Dec 2026) speed and theta of the time bins smoothed (0.3 s Gaussian,
    within unbroken runs) for every analysis, and PC_bin / PC_cont on the
    regression's speed rules (>= 4 cm/s, no upper cut, its bins).

Input : Mobility_v9_DunnFig3/ThetaVsSpeed_Mobility_out.parquet (v12 time bins)
        Mobility_v9_DunnFig3/ACG_epochs.parquet                (v12 ACG epochs)
Output: v14's OUTPUT_DIR (Mobility_v11_RegCorrected_4cmsBins), or the folder
        given as the first command-line argument:
  DunnFig3/DunnFig3_fits.xlsx, DunnFig3_speed_bins.xlsx, DunnFig3_summary.txt,
           PerFile/<file>.png                  (per-file figures, three sections)
  DunnFig3_AllFiles*.png, FileSlopes_<measure>.png/.xlsx,
  IndividualCorrel_*.png/.xlsx                 (summary figures of the Dunn fits)
  PC_bin/, PC_cont/                            (place-cell method, fits + figures)
  meta/                                        (run settings + script copies)
"""

import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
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

V12_DIR = Path(tvs.ROOT_DIR) / 'Results' / 'ThetaVsSpeed' / 'Mobility_v9_DunnFig3'
SRC_PARQUET = V12_DIR / 'ThetaVsSpeed_Mobility_out.parquet'     # v12 per-time-bin rows
SRC_ACG_PARQUET = V12_DIR / 'ACG_epochs.parquet'                # v12 ACG epoch rows
OUT_DIR = Path(sys.argv[1]) if len(sys.argv) > 1 else tvs.OUTPUT_DIR
DUNN_DIR = OUT_DIR / tvs.DUNN_DIR.name          # DunnFig3
BIN_DIR = OUT_DIR / tvs.PC_BIN_DIR.name         # PC_bin
CONT_DIR = OUT_DIR / tvs.PC_CONT_DIR.name       # PC_cont
META_DIR = OUT_DIR / 'meta'

# %% ==================== Run ======================================================

if __name__ == '__main__':
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_parquet(SRC_PARQUET)
    acg_epochs = pd.read_parquet(SRC_ACG_PARQUET)
    print(f'Read {len(df)} time-bin rows of {df["Session"].nunique()} files <- {SRC_PARQUET}')
    # v12 time bins are unsmoothed: smooth speed and theta once here (v14, 17 Dec
    # 2026: every analysis uses the smoothed values; Mobile/PowerdB recomputed)
    df = tvs.smooth_time_bins(df)
    print(f'Read {len(acg_epochs)} ACG epoch rows <- {SRC_ACG_PARQUET}')
    print(f'Output -> {OUT_DIR}')

    dunn_fits, dunn_bins, _summary = tvs.run_dunn_speed_theta(df, out_dir=DUNN_DIR, summary_dir=OUT_DIR,
                                                              plot_files=False)
    pc_fits_bin, _pc_fits_cont, pc_samples = tvs.run_pc_speed_theta(df, bin_dir=BIN_DIR, cont_dir=CONT_DIR)
    tvs.run_per_file_figures(df, dunn_fits, dunn_bins, pc_fits_bin, pc_samples, acg_epochs,
                             out_dir=DUNN_DIR / 'PerFile')

    # settings of this run: v14's metadata plus the inputs used here, and a copy
    # of this script (v14's save_run_metadata copies v14 itself)
    tvs.save_run_metadata(META_DIR)
    meta = pd.read_csv(META_DIR / 'run_metadata.csv')
    extra = pd.DataFrame({'parameter': ['standalone_script', 'input_parquet', 'input_acg_parquet',
                                        'standalone_out_dir'],
                          'value': [Path(__file__).name if '__file__' in globals() else
                                    'StndAln_ThetaVsSpeed_v14.py', str(SRC_PARQUET), str(SRC_ACG_PARQUET),
                                    str(OUT_DIR)]})
    pd.concat([extra, meta], ignore_index=True).to_csv(META_DIR / 'run_metadata.csv', index=False)
    if '__file__' in globals():
        shutil.copy2(Path(__file__).resolve(), META_DIR)
    shutil.copy2(Path(tvs.pc.__file__).resolve(), META_DIR)
    print(f'Saved run settings -> {META_DIR}')
