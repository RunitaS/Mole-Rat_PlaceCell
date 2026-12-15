"""
STANDALONE: theta frequency / power vs. running speed with the place-cell
speed-modulation strategy (PlaceCell_Main_v22.py, _compute_speed_modulation),
run on the per-time-bin rows saved by the v12 run, so no .ncs file is re-read.

The method lives in ThetaVsSpeed_v12_Ferret_Mobility.py (section "Speed vs.
theta: place-cell speed-modulation method", run_pc_speed_theta; imported here,
its pipeline is behind __main__), which also runs it after the Dunn analysis in
a full v12 run. In short, per .ncs file and measure (Frequency, PowerAbsdB,
Power):
  * speed and theta smoothed (place-cell _smooth_1d, sigma 0.3 s) within each
    unbroken run of 0.25 s time bins, never across a gap; samples with
    1 < smoothed speed < 90 cm/s kept;
  * PC_bin : median per 4 cm/s speed bin vs. bin centre, count-weighted fit
             (place-cell _weighted_linregress): weighted Pearson r and p;
  * PC_cont: Pearson r of the smoothed samples (place-cell time-domain score);
  * no shuffle; significant if p < 0.05 / k, k = fitted files of the recording.

Input : the v12 parquet (Mobility_v9_DunnFig3/ThetaVsSpeed_Mobility_out.parquet)
Output: v12's OUTPUT_DIR (Mobility_v9_DunnFig3)
  PC_bin/PC_bin_fits.xlsx    one sheet per measure, one row per file
  PC_cont/PC_cont_fits.xlsx  one sheet per measure, one row per file
  in each of PC_bin / PC_cont, the Dunn-style summary figures of that strategy
  (all three measures; points = the smoothed samples; lines over each file's
  fitted speed range):
    PC_<bin|cont>_AllFiles.png, PC_<bin|cont>_AllFiles_ByAnimal.png,
    FileSlopes_<measure>.png/.xlsx, IndividualCorrel_PercentPositive.png,
    IndividualCorrel_AllMeasuresSignificant.png/.xlsx,
    IndividualCorrel_AllFilesSignificant.png/.xlsx, IndividualCorrel_per_file.xlsx
  PC_bin/meta, PC_cont/meta  run settings + copies of the scripts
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

import ThetaVsSpeed_v12_Ferret_Mobility as tvs   # noqa: E402

# %% ==================== Configuration ===========================================

SRC_PARQUET = Path(tvs.OUTPUT_PARQUET)          # v12 per-time-bin rows
OUT_DIR = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tvs.OUTPUT_DIR)
BIN_DIR = OUT_DIR / tvs.PC_BIN_DIR.name         # PC_bin
CONT_DIR = OUT_DIR / tvs.PC_CONT_DIR.name       # PC_cont

# %% ==================== Run ======================================================

if __name__ == '__main__':
    df = pd.read_parquet(SRC_PARQUET)
    print(f'Read {len(df)} time-bin rows of {df["Session"].nunique()} files <- {SRC_PARQUET}')
    tvs.run_pc_speed_theta(df, bin_dir=BIN_DIR, cont_dir=CONT_DIR)

    # settings of this run: v12's metadata plus the input used here, and a copy
    # of this script (v12's save_run_metadata copies v12 itself)
    for d in (BIN_DIR, CONT_DIR):
        meta_dir = d / 'meta'
        tvs.save_run_metadata(meta_dir)
        meta = pd.read_csv(meta_dir / 'run_metadata.csv')
        extra = pd.DataFrame({'parameter': ['standalone_script', 'input_parquet', 'standalone_out_dir'],
                              'value': [Path(__file__).name if '__file__' in globals() else
                                        'StndAln_ThetaVsSpeed_PCSpeedMod.py', str(SRC_PARQUET), str(d)]})
        pd.concat([extra, meta], ignore_index=True).to_csv(meta_dir / 'run_metadata.csv', index=False)
        if '__file__' in globals():
            shutil.copy2(Path(__file__).resolve(), meta_dir)
        shutil.copy2(Path(tvs.pc.__file__).resolve(), meta_dir)
        print(f'Saved run settings -> {meta_dir}')
