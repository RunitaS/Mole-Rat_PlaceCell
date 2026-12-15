"""
STANDALONE: the v13 speed-vs-theta fits (regression corrected) on the per-time-bin
rows saved by the v12 run, so no .ncs file is re-read.

The method lives in ThetaVsSpeed_v13_RegCorrected.py (imported here; its
pipeline is behind __main__). v13 = v12 with every regression line fitted by
wls_linregress:
  beta1 = sum(w (y - y_w)(x - x_w)) / sum(w (x - x_w)^2),  beta0 = y_w - beta1 x_w
(y_w, x_w = weighted means; all w = 1 gives the ordinary least-squares formulas).
  * Dunn Fig. 3 per-file fit: weighted least squares through the 5 cm/s speed-bin
    medians, weights = 0.25 s epochs per bin (v12: unweighted OLS);
  * PC_bin : count-weighted fit, as before (same formulas as the place-cell
             _weighted_linregress, so results equal v12's);
  * PC_cont: one point per sample, all weights 1 = OLS (results equal v12's).

Input : the v12 parquet (Mobility_v9_DunnFig3/ThetaVsSpeed_Mobility_out.parquet)
Output: Mobility_v9_DunnFig3/RegCorr
  DunnFig3/DunnFig3_fits.xlsx, DunnFig3_speed_bins.xlsx, DunnFig3_summary.txt,
           PerFile/<file>.png                    (per-file Fig. 3 panels)
  DunnFig3_AllFiles*.png, FileSlopes_<measure>.png/.xlsx,
  IndividualCorrel_*.png/.xlsx                   (summary figures of the Dunn fits)
  PC_bin/, PC_cont/                              (place-cell method, fits + figures)
  meta/                                          (run settings + script copies)
A different output folder can be given as the first command-line argument.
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

import ThetaVsSpeed_v13_RegCorrected as tvs   # noqa: E402

# %% ==================== Configuration ===========================================

V12_DIR = Path(tvs.ROOT_DIR) / 'Results' / 'ThetaVsSpeed' / 'Mobility_v9_DunnFig3'
SRC_PARQUET = V12_DIR / 'ThetaVsSpeed_Mobility_out.parquet'     # v12 per-time-bin rows
OUT_DIR = Path(sys.argv[1]) if len(sys.argv) > 1 else V12_DIR / 'RegCorr'
DUNN_DIR = OUT_DIR / tvs.DUNN_DIR.name          # DunnFig3
BIN_DIR = OUT_DIR / tvs.PC_BIN_DIR.name         # PC_bin
CONT_DIR = OUT_DIR / tvs.PC_CONT_DIR.name       # PC_cont
META_DIR = OUT_DIR / 'meta'

# %% ==================== Run ======================================================

if __name__ == '__main__':
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_parquet(SRC_PARQUET)
    print(f'Read {len(df)} time-bin rows of {df["Session"].nunique()} files <- {SRC_PARQUET}')
    print(f'Output -> {OUT_DIR}')

    tvs.run_dunn_speed_theta(df, out_dir=DUNN_DIR, summary_dir=OUT_DIR)
    tvs.run_pc_speed_theta(df, bin_dir=BIN_DIR, cont_dir=CONT_DIR)

    # settings of this run: v13's metadata plus the input used here, and a copy
    # of this script (v13's save_run_metadata copies v13 itself)
    tvs.save_run_metadata(META_DIR)
    meta = pd.read_csv(META_DIR / 'run_metadata.csv')
    extra = pd.DataFrame({'parameter': ['standalone_script', 'input_parquet', 'standalone_out_dir'],
                          'value': [Path(__file__).name if '__file__' in globals() else
                                    'StndAln_ThetaVsSpeed_RegCorr.py', str(SRC_PARQUET), str(OUT_DIR)]})
    pd.concat([extra, meta], ignore_index=True).to_csv(META_DIR / 'run_metadata.csv', index=False)
    if '__file__' in globals():
        shutil.copy2(Path(__file__).resolve(), META_DIR)
    shutil.copy2(Path(tvs.pc.__file__).resolve(), META_DIR)
    print(f'Saved run settings -> {META_DIR}')
