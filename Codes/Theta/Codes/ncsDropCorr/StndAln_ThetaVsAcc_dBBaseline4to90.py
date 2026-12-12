"""
STANDALONE: every PowerdB analysis of the acceleration / deceleration split of
ThetaVsAcc_v3.py again, with the dB baseline taken over 4-90 cm/s running speed
instead of 4-7 cm/s.

PowerdB = 10*log10(Power / B), B = each file's (Session's) BIN_AGG_METHOD power
over its time bins with speed in [DB_BASELINE_LO, DB_BASELINE_HI) cm/s. As in
the full run, B is computed on ALL time bins of the file (before the split), and
the rows are then split into Acc (a >= ACC_BIN_WIDTH/2) and Decel
(a < -ACC_BIN_WIDTH/2) epochs with split_acc_decel.

Input : the per-time-bin rows saved by the last full ThetaVsAcc_v3 run
        (SRC_DIR/ThetaVsAcc_out.parquet, ACG theta epochs only) -- no .ncs file
        is re-read. PowerBaseline / PowerdB are recomputed with add_normalized_power.
Output: SRC_DIR/Acc/4to90dB and SRC_DIR/Decel/4to90dB, with the same file names
        as the full run's Acc / Decel folders (tables as .csv):
  * ThetaPower_dB_vs_Acc_MixedModel.png, MixedModel_Stats_Summary.txt,
    ThetaVsAcc_binned_medians.csv             mixed model on |a| bins
  * SpeedControlled_AccSlopes.png, SpeedControlled_MixedModel_*.csv,
    SpeedControlled_MixedModel_Summary.txt,
    SpeedControlled_speed_x_acc_binned_medians.csv   |a| + Speed 2-D model
  * Fig3_persession_OLS_PowerdB.csv, Fig3_group_slopes_PowerdB_*.csv,
    Fig3_file_slopes_PowerdB.png, Fig3_persession_OLS_summary.txt,
    Fig3_acc_binned_medians.csv               per-file OLS
  * IndividualCorrel_PercentPositive_dB.png, IndividualCorrel_per_file_dB_*.csv
  * IndividualCorrel_AllFilesSignificant.png / _*.csv  (Frequency + PowerdB)
  * Split_settings.csv, dB_baseline_coverage.xlsx (in each folder)
  * meta/ (in Acc/4to90dB): run settings + copies of both scripts
Only PowerdB among the power measures is analysed (Power and PowerRel do not
depend on the baseline). Frequency is still fitted where ThetaVsAcc_v3 puts it
beside PowerdB; its numbers are the same as in SRC_DIR/Acc and SRC_DIR/Decel.
Not re-made (no PowerdB in them): the per-file IndivdualCorrel/*.png plots,
IndividualCorrel_PercentPositive.png and IndividualCorrel_BothSignificant
(Frequency + PowerRel).

All analysis code lives in ThetaVsAcc_v3.py (imported; its pipeline is behind
__main__). This script only changes its settings.
"""

import datetime
import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import numpy as np   # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(r'C:\Runita\NMR\Mole-Rat_PlaceCell\Codes\Theta\Codes\ncsDropCorr')
try:
    HERE = Path(__file__).resolve().parent
except NameError:      # run cell-by-cell
    pass
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import ThetaVsAcc_v3 as tva   # noqa: E402

# %% ==================== Configuration ===========================================

# dB baseline speed window [lo, hi) cm/s
DB_BASELINE_LO = 4.0
DB_BASELINE_HI = 90.0

# Results of the full ThetaVsAcc_v3 run (4-7 cm/s baseline) whose parquet is re-used
SRC_DIR = Path(tva.ROOT_DIR) / 'Results' / 'ThetaVsAcc_ACGTheta_v2'
SRC_PARQUET = SRC_DIR / 'ThetaVsAcc_out.parquet'

# New results: <SRC_DIR>/<Acc|Decel>/<SUBFOLDER>
SUBFOLDER = f'{DB_BASELINE_LO:g}to{DB_BASELINE_HI:g}dB'


# %% ==================== Settings of the imported ThetaVsAcc_v3 module ===========

def configure_v3():
    """Set the 4-90 cm/s baseline and keep only PowerdB among the power
    measures. Module globals are read at call time; the ones built from other
    globals at import (labels, INDIV_MEASURES_DB) are rebuilt here. Output
    folders are passed to every function explicitly (their out_dir defaults
    were fixed at import)."""
    tva.DB_BASELINE_SPEED_CMS = (DB_BASELINE_LO, DB_BASELINE_HI)
    lo, hi = tva.DB_BASELINE_SPEED_CMS
    db_ylabel = f"Theta Power [dB re {lo:g}–{hi:g} cm/s]"
    tva.POWER_MEASURES = [
        ("PowerdB", "_dB", db_ylabel, "Theta Power vs. Acceleration (dB baseline)", "dB"),
    ]
    tva.INDIV_MEASURES_DB = [
        ("Frequency", "Theta frequency", "Theta Frequency [Hz]"),
        ("PowerdB", "Theta power (dB)", db_ylabel),
    ]


def load_rows():
    """Per-time-bin rows of the full run, PowerdB recomputed for the new baseline
    on all time bins (as in the full run, before the Acc / Decel split)."""
    if not SRC_PARQUET.is_file():
        raise FileNotFoundError(f'{SRC_PARQUET} not found -- run ThetaVsAcc_v3.py in full first.')
    df = pd.read_parquet(SRC_PARQUET)
    needed = {"Session", "Recording", "Animal", "Mobile", "Speed", "Acceleration",
              "Frequency", "Power", "TotalPower"}
    missing = needed - set(df.columns)
    if missing:
        raise ValueError(f'{SRC_PARQUET.name} lacks columns {sorted(missing)} -- re-run ThetaVsAcc_v3.py in full.')
    print(f'Loaded {len(df)} time bins, {df["Session"].nunique()} files from {SRC_PARQUET}')

    old_db = df["PowerdB"].copy() if "PowerdB" in df.columns else None
    df = tva.add_normalized_power(df.drop(columns=["PowerBaseline", "PowerdB", "PowerRel"], errors="ignore"))
    if old_db is not None:
        diff = (df["PowerdB"] - old_db).groupby(df["Session"]).median()
        print(f'  PowerdB change vs the saved 4-7 cm/s values (per-file median offset, dB): '
              f'median {diff.median():.2f}, range {diff.min():.2f} to {diff.max():.2f}')
    return df


def save_split_settings(d, df, key, lab, out_dir):
    """Split_settings.csv as in run_acc_decel_split, plus the baseline used."""
    k_all = tva.acc_bin_index(df["Acceleration"])
    mobile = df["Mobile"].to_numpy() & np.isfinite(df["Acceleration"].to_numpy())
    n_mob = int(d["Mobile"].sum())
    print(f'\n===== {key}: {len(d)} time bins ({n_mob} mobile = '
          f'{100 * n_mob / max(mobile.sum(), 1):.1f}% of mobile time bins; '
          f'{100 * ((k_all == 0) & mobile).sum() / max(mobile.sum(), 1):.1f}% of mobile bins '
          f'are in the excluded 0 bin) -> {out_dir}')
    settings = {
        'run_datetime': datetime.datetime.now().isoformat(timespec='seconds'),
        'script': 'StndAln_ThetaVsAcc_dBBaseline4to90.py',
        'input': str(SRC_PARQUET),
        'DB_BASELINE_SPEED_CMS': tva.DB_BASELINE_SPEED_CMS,
        'baseline_rows': 'all time bins of the file (before the Acc / Decel split)',
        'power_measures': [m[0] for m in tva.POWER_MEASURES],
        'subset': lab['note'],
        'epoch': f'one {tva.BINSIZE:g} s time bin, classed by the sign of its acceleration; no minimum run length',
        'predictor': '|a| (magnitude) in cm/s^2; signed value kept as AccelerationSigned',
        'ACC_BIN_WIDTH': tva.ACC_BIN_WIDTH, 'MIN_SPEED_CMS': tva.MIN_SPEED_CMS,
        'SPEED_BIN_WIDTH_CMS': tva.SPEED_BIN_WIDTH_CMS, 'BIN_AGG_METHOD': tva.BIN_AGG_METHOD,
        'INDIV_MIN_TIME_PER_BIN_S': tva.INDIV_MIN_TIME_PER_BIN_S, 'INDIV_FDR_Q': tva.INDIV_FDR_Q,
        'n_time_bins': len(d), 'n_mobile_time_bins': n_mob,
        'n_sessions': d["Session"].nunique(), 'n_animals': d["Animal"].nunique(),
        'abs_acc_mobile_p5_p50_p95': ' / '.join(
            f'{v:.1f}' for v in d.loc[d["Mobile"], "Acceleration"].quantile([0.05, 0.5, 0.95])),
    }
    pd.DataFrame({'parameter': list(settings), 'value': [str(v) for v in settings.values()]}
                 ).to_csv(out_dir / 'Split_settings.csv', index=False, encoding='utf-8-sig')


def run_split_dB(df):
    """The PowerdB analyses of run_acc_decel_split, per direction, into
    <SRC_DIR>/<Acc|Decel>/<SUBFOLDER>."""
    for key, lab in tva.SPLIT_LABELS.items():
        out_dir = SRC_DIR / key / SUBFOLDER
        out_dir.mkdir(parents=True, exist_ok=True)
        d = tva.split_acc_decel(df, key)
        save_split_settings(d, df, key, lab, out_dir)

        tva.OUTPUT_DIR = out_dir                  # save_baseline_coverage writes to OUTPUT_DIR
        tva.save_baseline_coverage(df)            # baseline is per file, over all time bins

        res = tva.run_acc_vs_theta_stats(d, out_dir, lab)
        tva.run_speed_controlled_model(d, res, out_dir, lab)
        tva.run_acc_vs_theta_persession_stats(d, out_dir=out_dir, lab=lab)
        cls_db = tva.run_percent_positive_dB(d, out_dir, lab)
        tva.save_all_files_significant(cls_db, out_dir, lab)


def save_metadata(meta_dir):
    """ThetaVsAcc_v3's run_metadata.csv (with this script's settings) + copies of
    ThetaVsAcc_v3, the ACG and LFP_Preprocess scripts, and of this script."""
    tva.save_run_metadata(meta_dir)
    try:
        shutil.copy2(Path(__file__).resolve(), meta_dir)
    except NameError:
        pass


# %% ==================== Driver =====================================================

if __name__ == "__main__":
    configure_v3()
    meta_dir = SRC_DIR / 'Acc' / SUBFOLDER / 'meta'
    tva.OUTPUT_DIR = SRC_DIR / 'Acc' / SUBFOLDER
    tva.OUTPUT_PARQUET = str(SRC_PARQUET)         # recorded in run_metadata.csv as the input
    meta_dir.mkdir(parents=True, exist_ok=True)
    save_metadata(meta_dir)

    df = load_rows()
    run_split_dB(df)
    print(f'\nDone -> {SRC_DIR / "Acc" / SUBFOLDER}, {SRC_DIR / "Decel" / SUBFOLDER}')
