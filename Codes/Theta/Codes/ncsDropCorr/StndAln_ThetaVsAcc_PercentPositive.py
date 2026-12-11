"""
STANDALONE: re-draw only the individual-file % summary plots of
ThetaVsAcc_v2.py from the per-time-bin rows saved by its last full run
(ThetaVsAcc_ACGThetaFilt/ThetaVsAcc_out.parquet). No .ncs file is re-read and
the per-file correlation PNGs, mixed models and other figures are not redrawn.

Per epoch set (RUN_SETS) it writes, into the same folder as the full run:
  IndividualCorrel_PercentPositive.png     + IndividualCorrel_per_file      (Frequency + PowerRel)
  IndividualCorrel_PercentPositive_dB.png  + IndividualCorrel_per_file_dB   (Frequency + PowerdB)
(tables .xlsx in the combined folder, .csv in Acc / Decel, as in the full run).

The bars and percentages use the fitted files only: files with < 3
acceleration bins of >= INDIV_MIN_TIME_PER_BIN_S (5 s) of data are not fitted
and are left out; their count is given in the figure text.

Epoch sets:
  * All   : every mobile time bin                 -> ThetaVsAcc_ACGThetaFilt
  * Acc   : time bins with a >= 2 cm/s^2          -> ThetaVsAcc_ACGThetaFilt/Acc
  * Decel : time bins with a < -2 cm/s^2, x = |a| -> ThetaVsAcc_ACGThetaFilt/Decel

All logic is imported from ThetaVsAcc_v2.py (its pipeline is behind __main__),
so this script and a full run give the same plots.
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

import ThetaVsAcc_v2 as tva   # noqa: E402

# Epoch sets to draw: 'All' (combined), 'Acc', 'Decel'
RUN_SETS = ['All', 'Acc', 'Decel']
# Per-time-bin parquet of the full run. None: tva.OUTPUT_PARQUET
PARQUET = None
# Output root. None: the full run's OUTPUT_DIR (Acc / Decel go in subfolders)
OUT_ROOT = None


def load_rows(parquet=PARQUET):
    parquet = Path(parquet) if parquet is not None else Path(tva.OUTPUT_PARQUET)
    if not parquet.is_file():
        raise FileNotFoundError(f'{parquet} not found -- run ThetaVsAcc_v2.py in full first.')
    df = pd.read_parquet(parquet)
    needed = {"Session", "Recording", "Animal", "Mobile", "Speed", "Acceleration",
              "Frequency", "Power", "PowerRel", "PowerdB"}
    missing = needed - set(df.columns)
    if missing:
        raise ValueError(f'{parquet.name} lacks columns {sorted(missing)} -- re-run ThetaVsAcc_v2.py in full.')
    print(f'Loaded {len(df)} time bins, {df["Session"].nunique()} files from {parquet}')
    return df


def draw_set(df, key, out_root):
    """Both % summary plots (+ tables) for one epoch set."""
    if key == 'All':
        d, lab, out_dir = df, tva.LAB_ALL, out_root
    else:
        d, lab, out_dir = tva.split_acc_decel(df, key), tva.SPLIT_LABELS[key], out_root / key
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f'\n===== {key}: {len(d)} time bins -> {out_dir}')

    # same bins / fits / BH-FDR classes as run_individual_correlations
    _df_clean, df_binned = tva.fig3_trim_and_bin(d, min_bin_s=tva.INDIV_MIN_TIME_PER_BIN_S)
    meta = tva._individual_session_meta(d)
    per_measure = tva.classify_individual_measures(df_binned, meta, tva.INDIV_MEASURES)
    cls_long = pd.concat(per_measure.values(), ignore_index=True)
    tva.save_percent_positive(cls_long, out_dir, "IndividualCorrel_PercentPositive",
                              "IndividualCorrel_per_file", tva.INDIV_MEASURES, lab)
    tva.run_percent_positive_dB(d, out_dir, lab, cls_freq=per_measure.get("Frequency"),
                                df_binned=df_binned)
    for stem in ("IndividualCorrel_PercentPositive", "IndividualCorrel_PercentPositive_dB"):
        print(f'  saved {out_dir / (stem + ".png")}')


def main(parquet=PARQUET, out_root=OUT_ROOT, run_sets=RUN_SETS):
    df = load_rows(parquet)
    out_root = Path(out_root) if out_root is not None else Path(tva.OUTPUT_DIR)
    for key in run_sets:
        draw_set(df, key, out_root)
    print('Done.')


if __name__ == "__main__":
    main()
