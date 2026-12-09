"""
STANDALONE re-run of the per-file statistics of ThetaVsSpeed_v9_Ferret_Mobility.py
(run_recfile_stats), without re-reading any .ncs file.

Reads the per-time-bin rows saved by the last full run
(ThetaVsSpeed_Mobility_out.parquet), redoes the per-file OLS fits (Dunn Fig. 3
fits: mobile speeds, per-file 90th-percentile cut, 4 cm/s speed-bin medians) and
the per-file Bonferroni test (p < 0.05 / k, k = fitted files of the recording),
and writes, with the .ncs FILE as the unit instead of the recording, to
OUTPUT_DIR/RecFileStats/:

  FileSlopes_Frequency.png/.xlsx, FileSlopes_PowerdB.png/.xlsx
      one dot per fitted file (its own slope), coloured by animal, significant
      files outlined in black; black bar = per-animal mean; group tests:
      one-sample t + Wilcoxon on all file slopes (files as independent) and
      the LMM beta1 ~ 1 + (1 | Recording)
  IndividualCorrel_PercentPositive_Files.png
      % of all analysed files (not-fitted included) per slope class, all +
      by animal; each file by its own slope sign and its own test
  IndividualCorrel_FileClasses.xlsx   per-file rows and class counts

All logic lives in ThetaVsSpeed_v9_Ferret_Mobility.py (imported; its pipeline
is behind __main__).
"""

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

import ThetaVsSpeed_v9_Ferret_Mobility as tvs   # noqa: E402

# None: tvs.REC_FILE_DIR (OUTPUT_DIR/RecFileStats); set a path to write elsewhere.
OUT_DIR = None


def load_rows():
    parquet = Path(tvs.OUTPUT_PARQUET)
    if not parquet.is_file():
        raise FileNotFoundError(f'{parquet} not found -- run ThetaVsSpeed_v9_Ferret_Mobility.py in full first.')
    df = pd.read_parquet(parquet)
    needed = {"Session", "Recording", "Animal", "Mobile", "Speed", "Frequency", "Power", "PowerdB"}
    missing = needed - set(df.columns)
    if missing:
        raise ValueError(f'{parquet.name} lacks columns {sorted(missing)} -- '
                         f're-run ThetaVsSpeed_v9_Ferret_Mobility.py in full.')
    print(f'Loaded {len(df)} time bins, {df["Session"].nunique()} files, '
          f'{df["Recording"].nunique()} recordings from {parquet}')
    return df


def main(out_dir=OUT_DIR):
    out_dir = Path(out_dir) if out_dir is not None else tvs.REC_FILE_DIR
    df = load_rows()
    _cls, files_long, *_ = tvs.individual_fit_classes(df)
    tvs.run_recfile_stats(files_long, out_dir)


if __name__ == "__main__":
    main()
