"""
STANDALONE (temporary -- delete once ThetaVsAcc.py has been re-run in full).

Draws only the individual-file % summary with dB theta power
(IndividualCorrel_PercentPositive_dB.png: Frequency + PowerdB, the PowerdB
counterpart of IndividualCorrel_PercentPositive.png, which uses PowerRel)
from the per-time-bin rows saved by the last full run
(ThetaVsAcc_out.parquet), so no .ncs file is re-read and the per-file PNGs
are not redrawn. Written for all three epoch sets:

  * All   : every mobile time bin                -> Results/ThetaVsAcc
  * Acc   : time bins with a >= 2 cm/s^2         -> Results/ThetaVsAcc/Acc
  * Decel : time bins with a < -2 cm/s^2, x = |a| -> Results/ThetaVsAcc/Decel

Each folder gets IndividualCorrel_PercentPositive_dB.png and
IndividualCorrel_per_file_dB (.xlsx in ThetaVsAcc, .csv in Acc / Decel).

All code lives in ThetaVsAcc.py (run_percent_positive_dB; imported, its
pipeline is behind __main__), so this script and a full ThetaVsAcc.py run give
the same output.
"""

import sys
from pathlib import Path

import pandas as pd

HERE = Path(r'C:\Runita\NMR\Mole-Rat_PlaceCell\Codes\Theta\Codes\ncsDropCorr')
try:
    HERE = Path(__file__).resolve().parent
except NameError:      # run cell-by-cell
    pass
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import ThetaVsAcc as tva   # noqa: E402

# Epoch sets to draw: 'All' (combined), 'Acc', 'Decel'
RUN_SETS = ['All', 'Acc', 'Decel']


if __name__ == "__main__":
    parquet = Path(tva.OUTPUT_PARQUET)
    if not parquet.is_file():
        raise FileNotFoundError(f'{parquet} not found -- run ThetaVsAcc.py in full first.')
    df = pd.read_parquet(parquet)
    needed = {"Session", "Recording", "Animal", "Mobile", "Speed", "Acceleration",
              "Frequency", "PowerdB"}
    missing = needed - set(df.columns)
    if missing:
        raise ValueError(f'{parquet.name} lacks columns {sorted(missing)} -- re-run ThetaVsAcc.py in full.')
    print(f'Loaded {len(df)} time bins, {df["Session"].nunique()} sessions from {parquet}')

    for key in RUN_SETS:
        if key == 'All':
            d, lab, out_dir = df, tva.LAB_ALL, Path(tva.OUTPUT_DIR)
        else:
            d, lab, out_dir = tva.split_acc_decel(df, key), tva.SPLIT_LABELS[key], Path(tva.OUTPUT_DIR) / key
        out_dir.mkdir(parents=True, exist_ok=True)
        print(f'\n===== {key}: {len(d)} time bins -> {out_dir}')
        tva.run_percent_positive_dB(d, out_dir, lab)
        print(f'  saved {out_dir / "IndividualCorrel_PercentPositive_dB.png"}')
