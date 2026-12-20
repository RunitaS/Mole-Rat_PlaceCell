"""
STANDALONE: ThetaVsAcc_v7_Unsmoothed.py -- the v6 acceleration-vs-theta
analysis with NOTHING smoothed (19 Dec 2026, user's choice: speed, acceleration
and theta all unsmoothed) -- on the per-time-bin rows and ACG epoch table saved
by the v4 run (unsmoothed; same pipeline, same rows), so no .ncs file is re-read.

All logic is in ThetaVsAcc_v7_Unsmoothed.py (imported here; its pipeline is
behind __main__): run_dunn_analyses (nothing smoothed: SMOOTH_COLUMNS = []),
then the Dunn WLS, PC_bin / PC_cont and the per-file figures on all epochs and
on the Acc / Decel epochs.

Input : v4's Results/ThetaVsAcc_ACGTheta_v2/ThetaVsAcc_out.parquet and
        ACG_epochs.parquet
Output: argv[1] if given, else ThetaVsAcc_v7_Unsmoothed.OUTPUT_DIR
        (Results/ThetaVsAcc_ACGTheta_v5_Unsmoothed):
  <out>/                       summary figures + tables of the Dunn fits (all epochs)
  <out>/DunnFig3/              per-file fits, bins, summary, PerFile/<file>.png
  <out>/PC_bin, <out>/PC_cont  place-cell method (fits + summary figures)
  <out>/Acc, <out>/Decel       all of the above on the acceleration / deceleration epochs
  <out>/meta                   run metadata + copies of the scripts
Set PLOT_FILES = False (or argv[2] = 0) to skip the per-file figures (3 x 219).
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

import ThetaVsAcc_v7_Unsmoothed as tva   # noqa: E402

# %% ==================== Configuration ===========================================

tva.SMOOTH_COLUMNS = []     # nothing smoothed (v7's setting; set here too)
PLOT_FILES = True
V4_DIR = Path(tva.ROOT_DIR) / 'Results' / 'ThetaVsAcc_ACGTheta_v2'
V4_PARQUET = V4_DIR / 'ThetaVsAcc_out.parquet'        # v4 per-time-bin rows (unsmoothed)
V4_ACG_PARQUET = V4_DIR / 'ACG_epochs.parquet'        # v4 ACG epoch rows

# %% ==================== Run ======================================================

if __name__ == '__main__':
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else tva.OUTPUT_DIR
    plot_files = bool(int(sys.argv[2])) if len(sys.argv) > 2 else PLOT_FILES
    out_dir.mkdir(parents=True, exist_ok=True)

    src = pd.read_parquet(V4_PARQUET)
    acg_epochs = pd.read_parquet(V4_ACG_PARQUET)
    print(f'Read {len(src)} time-bin rows of {src["Session"].nunique()} files <- {V4_PARQUET}')
    print(f'Read {len(acg_epochs)} ACG epoch rows <- {V4_ACG_PARQUET}')
    print(f'Output -> {out_dir}')
    print(f'Smoothed columns: {tva.SMOOTH_COLUMNS} ({tva.smooth_txt()})')

    # check: nothing smoothed -- speed, acceleration and theta equal the v4 values
    d = tva.smooth_time_bins(src)
    s = src.sort_values(["Session", "Time"]).reset_index(drop=True)
    for col in ("Speed", "Acceleration", "Frequency", "Power"):
        assert np.allclose(d[col].to_numpy(dtype=float), s[col].to_numpy(dtype=float), equal_nan=True), \
            f'{col} changed: something was smoothed'
    assert not any(c.endswith('_raw') for c in d.columns)
    print('  check passed: speed, acceleration and theta are the unsmoothed v4 values')

    d.to_parquet(out_dir / 'ThetaVsAcc_Unsmoothed.parquet', index=False)
    keep = tva.OUTPUT_DIR            # dB_baseline_coverage.xlsx -> out_dir
    tva.OUTPUT_DIR = out_dir
    try:
        tva.save_baseline_coverage(d)
    finally:
        tva.OUTPUT_DIR = keep

    tva.run_dunn_analyses(d, out_dir, plot_files=plot_files, source=str(V4_PARQUET), acg_epochs=acg_epochs)

    # settings of this run: v7's metadata plus the inputs used here, and a copy of
    # this script (v7's save_run_metadata copies v7 itself)
    meta_dir = out_dir / 'meta'
    tva.save_run_metadata(meta_dir, source=str(V4_PARQUET))
    meta = pd.read_csv(meta_dir / 'run_metadata.csv')
    extra = pd.DataFrame({'parameter': ['standalone_script', 'smoothing', 'input_parquet', 'input_acg_parquet',
                                        'standalone_out_dir'],
                          'value': [Path(__file__).name if '__file__' in globals() else
                                    'StndAln_ThetaVsAcc_v7_Unsmoothed.py',
                                    'none: speed, acceleration and theta unsmoothed (SMOOTH_COLUMNS = [])',
                                    str(V4_PARQUET), str(V4_ACG_PARQUET), str(out_dir)]})
    pd.concat([extra, meta], ignore_index=True).to_csv(meta_dir / 'run_metadata.csv', index=False)
    if '__file__' in globals():
        shutil.copy2(Path(__file__).resolve(), meta_dir)
    print(f'Done -> {out_dir}')
