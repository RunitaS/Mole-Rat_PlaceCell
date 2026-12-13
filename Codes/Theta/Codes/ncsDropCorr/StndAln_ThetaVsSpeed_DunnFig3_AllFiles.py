"""
STANDALONE: only the summary figures over all files of the v12 speed-vs-theta
analysis (ThetaVsSpeed_v12_Ferret_Mobility.run_dunn_summary_figures), drawn from
the per-time-bin rows of the full v12 run, so no .ncs file is re-read and the
per-file figures are not redrawn.

The fits are v12's (dunn_per_file: moving epochs >= 4 cm/s and <= each file's
90th percentile of moving speed, 5 cm/s bins from 4 cm/s, >= 3 bins to fit,
significant if p < 0.05 / k, k = fitted files of the recording).

Output -> OUT_DIR (default v12's SUMMARY_DIR = Mobility_v9_DunnFig3):
  * DunnFig3_AllFiles.png, DunnFig3_AllFiles_ByAnimal.png
                                    every file's epochs (Pastel1 animal colour) and
                                    OLS line (Set1 animal colour; black outline =
                                    p < 0.05 / k) in Fig. 3-style panels
  * FileSlopes_<measure>.png/.xlsx  beta1 per file by animal + t-test / Wilcoxon / LMM
  * IndividualCorrel_PercentPositive.png
  * IndividualCorrel_BothSignificant.png/.xlsx
  * IndividualCorrel_AllFilesSignificant.png/.xlsx
  * IndividualCorrel_per_file.xlsx
  * meta/<this script>
A different output folder can be given as the first command-line argument.
All the code is in ThetaVsSpeed_v12_Ferret_Mobility.py (section "Summary figures
over all files"); see there for the details.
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

# per-time-bin rows of the full v12 run
SRC_PARQUET = Path(tvs.OUTPUT_PARQUET)
OUT_DIR = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tvs.SUMMARY_DIR)

# %% ==================== Run ======================================================

if __name__ == '__main__':
    df = pd.read_parquet(SRC_PARQUET)
    print(f'Read {len(df)} time-bin rows of {df["Session"].nunique()} files <- {SRC_PARQUET}')
    d = tvs.add_absolute_power_db(df)
    fits, _bins = tvs.dunn_per_file(d)
    tvs.run_dunn_summary_figures(d, fits, OUT_DIR)
    if '__file__' in globals():
        meta_dir = OUT_DIR / 'meta'
        meta_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(Path(__file__).resolve(), meta_dir)
