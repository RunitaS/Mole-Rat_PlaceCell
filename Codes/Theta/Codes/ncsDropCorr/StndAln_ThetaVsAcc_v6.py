"""
STANDALONE: the ThetaVsAcc_v6.py analysis (ThetaVsSpeed v14's regression rules
and figures, acceleration as the predictor) on the per-time-bin rows and ACG
epoch table saved by an earlier run, so no .ncs file is re-read (v4-v6 share the
loading, cleaning, theta estimation, ACG theta-epoch selection and acceleration).

All logic is in ThetaVsAcc_v6.py (imported here; its pipeline is behind
__main__): run_dunn_analyses smooths the time bins (tva.SMOOTH_COLUMNS: speed
and acceleration; theta unsmoothed since 19 Dec 2026; 0.3 s Gaussian within
unbroken runs), then runs the Dunn WLS, PC_bin / PC_cont
and the per-file figures on all epochs and on the Acc / Decel epochs.

Input : ThetaVsAcc_v6's OUTPUT_PARQUET / ACG_EPOCHS_PARQUET if they exist, else
        v4's Results/ThetaVsAcc_ACGTheta_v2/ThetaVsAcc_out.parquet and
        ACG_epochs.parquet (same pipeline, same rows).
Output: argv[1] if given, else ThetaVsAcc_v6.OUTPUT_DIR
        (Results/ThetaVsAcc_ACGTheta_v4_RegCorrected):
  <out>/                       summary figures + tables of the Dunn fits (all epochs)
  <out>/DunnFig3/              per-file fits, bins, summary, PerFile/<file>.png
                               (per-file figures: Dunn fit, PC_bin fit, ACG epochs)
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
import pandas as pd  # noqa: E402

HERE = Path(r'C:\Runita\NMR\Mole-Rat_PlaceCell\Codes\Theta\Codes\ncsDropCorr')
try:
    HERE = Path(__file__).resolve().parent
except NameError:      # run cell-by-cell
    pass
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import ThetaVsAcc_v6 as tva   # noqa: E402

# %% ==================== Configuration ===========================================

PLOT_FILES = True
V4_DIR = Path(tva.ROOT_DIR) / 'Results' / 'ThetaVsAcc_ACGTheta_v2'
V4_PARQUET = V4_DIR / 'ThetaVsAcc_out.parquet'        # v4 per-time-bin rows (unsmoothed)
V4_ACG_PARQUET = V4_DIR / 'ACG_epochs.parquet'        # v4 ACG epoch rows

# %% ==================== Run ======================================================

if __name__ == '__main__':
    src = Path(tva.OUTPUT_PARQUET) if Path(tva.OUTPUT_PARQUET).is_file() else V4_PARQUET
    src_acg = Path(tva.ACG_EPOCHS_PARQUET) if Path(tva.ACG_EPOCHS_PARQUET).is_file() else V4_ACG_PARQUET
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else tva.OUTPUT_DIR
    plot_files = bool(int(sys.argv[2])) if len(sys.argv) > 2 else PLOT_FILES
    out_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_parquet(src)
    acg_epochs = pd.read_parquet(src_acg)
    print(f'Read {len(df)} time-bin rows of {df["Session"].nunique()} files <- {src}')
    print(f'Read {len(acg_epochs)} ACG epoch rows <- {src_acg}')
    print(f'Output -> {out_dir}')
    tva.run_dunn_analyses(df, out_dir, plot_files=plot_files, source=str(src), acg_epochs=acg_epochs)

    # settings of this run: v6's metadata plus the inputs used here, and a copy of
    # this script (v6's save_run_metadata copies v6 itself)
    meta_dir = out_dir / 'meta'
    tva.save_run_metadata(meta_dir, source=str(src))
    meta = pd.read_csv(meta_dir / 'run_metadata.csv')
    extra = pd.DataFrame({'parameter': ['standalone_script', 'input_parquet', 'input_acg_parquet',
                                        'standalone_out_dir'],
                          'value': [Path(__file__).name if '__file__' in globals() else
                                    'StndAln_ThetaVsAcc_v6.py', str(src), str(src_acg), str(out_dir)]})
    pd.concat([extra, meta], ignore_index=True).to_csv(meta_dir / 'run_metadata.csv', index=False)
    if '__file__' in globals():
        shutil.copy2(Path(__file__).resolve(), meta_dir)
    print(f'Done -> {out_dir}')
