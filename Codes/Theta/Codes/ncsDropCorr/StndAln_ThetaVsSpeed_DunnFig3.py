"""
STANDALONE: the v12 speed-vs-theta analysis (Dunn et al. 2022 Fig. 3 method,
ThetaVsSpeed_v12_Ferret_Mobility.run_dunn_speed_theta) on the per-time-bin rows
saved by the last full v11 run, so no .ncs file is re-read.

v12's loading, cleaning, theta estimation, ACG theta-epoch selection and
saturation rejection are v11's, unchanged, so v11's parquet holds exactly the
rows a full v12 run would make (Frequency, Power, Speed, Session, Recording,
Animal are used; PowerAbsdB = 10*log10(Power) is added by the analysis).

Input : SRC_PARQUET (v11: Mobility_v8_ACGTheta_v2/ThetaVsSpeed_Mobility_out.parquet)
Output: OUT_DIR (default v12's OUTPUT_DIR, Mobility_v9_DunnFig3):
  DunnFig3/ (v12's DUNN_DIR):
  * DunnFig3_fits.xlsx         per-file beta1, R^2, p, significance, one sheet per
                               measure, + 'summary' (mean +/- SD, class counts)
  * DunnFig3_speed_bins.xlsx   every file's speed bins (median, IQR, 9-91 percentiles)
  * DunnFig3_summary.txt
  * PerFile/<file>.png         one Fig. 3c,d-style figure per file
  * meta/                      run settings + copies of the scripts
  OUT_DIR itself: the summary figures over all files (v12 run_dunn_summary_figures:
  DunnFig3_AllFiles*.png, FileSlopes_<measure>, IndividualCorrel_*); only these:
  StndAln_ThetaVsSpeed_DunnFig3_AllFiles.py.
A different output folder can be given as the first command-line argument.
Default input: the v12 run's own parquet if it exists, else v11's.

All analysis code lives in ThetaVsSpeed_v12_Ferret_Mobility.py (imported; its
pipeline is behind __main__).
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

import ThetaVsSpeed_v12_Ferret_Mobility as tvs   # noqa: E402

# %% ==================== Configuration ===========================================

# per-time-bin rows: the full v12 run's, else the last full v11 run's (same
# preprocessing as v12)
SRC_PARQUET = Path(tvs.OUTPUT_PARQUET)
if not SRC_PARQUET.is_file():
    SRC_PARQUET = (Path(tvs.ROOT_DIR) / 'Results' / 'ThetaVsSpeed' / 'Mobility_v8_ACGTheta_v2'
                   / 'ThetaVsSpeed_Mobility_out.parquet')
OUT_DIR = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tvs.OUTPUT_DIR)
DUNN_OUT = OUT_DIR / tvs.DUNN_DIR.name      # DunnFig3
PLOT_FILES = True      # one figure per file (219 files: a few minutes)

# %% ==================== Run ======================================================

if __name__ == '__main__':
    DUNN_OUT.mkdir(parents=True, exist_ok=True)
    df = pd.read_parquet(SRC_PARQUET)
    print(f'Read {len(df)} time-bin rows of {df["Session"].nunique()} files <- {SRC_PARQUET}')
    tvs.run_dunn_speed_theta(df, out_dir=DUNN_OUT, plot_files=PLOT_FILES, summary_dir=OUT_DIR)

    # settings of this run: v12's metadata (its OUTPUT_DIR is the full-run folder)
    # plus the input used here, and a copy of this script
    meta_dir = DUNN_OUT / 'meta'
    tvs.save_run_metadata(meta_dir)
    meta = pd.read_csv(meta_dir / 'run_metadata.csv')
    extra = pd.DataFrame({'parameter': ['standalone_script', 'input_parquet', 'standalone_out_dir'],
                          'value': [Path(__file__).name if '__file__' in globals() else
                                    'StndAln_ThetaVsSpeed_DunnFig3.py', str(SRC_PARQUET), str(OUT_DIR)]})
    pd.concat([extra, meta], ignore_index=True).to_csv(meta_dir / 'run_metadata.csv', index=False)
    if '__file__' in globals():
        shutil.copy2(Path(__file__).resolve(), meta_dir)
    print(f'Saved run settings -> {meta_dir}')
