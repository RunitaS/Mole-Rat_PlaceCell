"""
STANDALONE: every PowerdB analysis of ThetaVsSpeed_v11_Ferret_Mobility.py again,
with the dB baseline taken over 4-90 cm/s instead of 4-7 cm/s.

PowerdB = 10*log10(Power / B), B = each file's (Session's) BIN_AGG_METHOD power
over its time bins with speed in [DB_BASELINE_LO, DB_BASELINE_HI) cm/s. With
4-90 cm/s, B is in practice the median power of all mobile (>= 4 cm/s) theta
bins of the file, so 0 dB = the file's typical power while running.

Input : the per-time-bin rows saved by the last full v11 run
        (SRC_DIR/ThetaVsSpeed_Mobility_out.parquet, ACG theta epochs only) --
        no .ncs file is re-read. Power, Speed, Mobile, TotalPower are reused;
        PowerBaseline / PowerdB are recomputed with add_normalized_power.
Output: SRC_DIR/4to90dB (OUT_DIR), with the same file names as the full run:
  * dB_baseline_coverage.xlsx          seconds in the baseline window per file
  * ThetaPower_dB_vs_Speed_MixedModel.png, MixedModel_Stats_Summary.txt,
    ThetaVsSpeed_binned_medians.xlsx   pooled mixed model
  * Fig3_persession_OLS_PowerdB.xlsx, Fig3_group_slopes_PowerdB.xlsx,
    Fig3_file_slopes_PowerdB.png, Fig3_persession_OLS_summary.txt,
    Fig3_speed_binned_medians.xlsx     Dunn Fig. 3 per-file OLS
  * IndivdualCorrel/*.png, IndividualCorrel_PercentPositive / _BothSignificant /
    _AllFilesSignificant (.png/.xlsx), IndividualCorrel_per_file.xlsx
  * Comparisons/...                    arena / session-type comparisons
  * ThetaVsSpeed_Mobility_out.parquet  the input rows with the new PowerdB
  * meta/                              run settings + copies of both scripts
Only PowerdB among the power measures is analysed (Power and PowerRel do not
depend on the baseline). Frequency is still drawn and fitted where the v11
functions draw it beside PowerdB (mixed model, Fig. 3, individual-file plots,
both-significant, comparisons); its numbers are the same as in SRC_DIR.

All analysis code lives in ThetaVsSpeed_v11_Ferret_Mobility.py (imported; its
pipeline is behind __main__). This script only changes its settings.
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

import ThetaVsSpeed_v11_Ferret_Mobility as tvs   # noqa: E402

# %% ==================== Configuration ===========================================

# dB baseline speed window [lo, hi) cm/s
DB_BASELINE_LO = 4.0
DB_BASELINE_HI = 90.0

# Results of the full v11 run (4-7 cm/s baseline) whose parquet is re-used
SRC_DIR = (Path(tvs.ROOT_DIR) / 'Results' / 'ThetaVsSpeed' / 'Mobility_v8_ACGTheta_v2')
SRC_PARQUET = SRC_DIR / 'ThetaVsSpeed_Mobility_out.parquet'

# New results go in a subfolder of SRC_DIR
OUT_DIR = SRC_DIR / f'{DB_BASELINE_LO:g}to{DB_BASELINE_HI:g}dB'


# %% ==================== Settings of the imported v11 module =====================

def configure_v11():
    """Point the v11 module at OUT_DIR, set the 4-90 cm/s baseline and keep only
    PowerdB among the power measures. Module globals are read at call time, so
    the v11 functions use these values; the ones built from other globals at
    import (labels, sub-folders, INDIV_MEASURES) are rebuilt here."""
    tvs.DB_BASELINE_SPEED_CMS = (DB_BASELINE_LO, DB_BASELINE_HI)
    lo, hi = tvs.DB_BASELINE_SPEED_CMS
    db_ylabel = f"Theta Power [dB re {lo:g}–{hi:g} cm/s]"

    tvs.POWER_MEASURES = [
        ("PowerdB", "_dB", db_ylabel, "Theta Power vs. Speed (dB baseline)", "dB"),
    ]
    tvs.INDIV_MEASURES = [
        ("Frequency", "Theta frequency", "Theta Frequency [Hz]"),
        ("PowerdB", "Theta power (dB)", db_ylabel),
    ]
    tvs.BOTH_TEST_LABEL = "Significant for both " + " and ".join(t for _c, t, _y in tvs.INDIV_MEASURES)

    tvs.OUTPUT_DIR = OUT_DIR
    tvs.OUTPUT_PARQUET = str(OUT_DIR / 'ThetaVsSpeed_Mobility_out.parquet')
    tvs.META_DIR = OUT_DIR / 'meta'
    tvs.INDIV_DIR = OUT_DIR / 'IndivdualCorrel'
    tvs.REC_FILE_DIR = OUT_DIR / 'RecFileStats'
    tvs.COMPARISON_DIR = OUT_DIR / 'Comparisons'


def load_rows():
    """Per-time-bin rows of the full v11 run, with PowerdB recomputed for the
    new baseline (the old PowerBaseline / PowerdB columns are dropped first)."""
    if not SRC_PARQUET.is_file():
        raise FileNotFoundError(f'{SRC_PARQUET} not found -- run ThetaVsSpeed_v11_Ferret_Mobility.py in full first.')
    df = pd.read_parquet(SRC_PARQUET)
    needed = {"Session", "Recording", "Animal", "Mobile", "Speed", "Frequency", "Power", "TotalPower"}
    missing = needed - set(df.columns)
    if missing:
        raise ValueError(f'{SRC_PARQUET.name} lacks columns {sorted(missing)} -- '
                         f're-run ThetaVsSpeed_v11_Ferret_Mobility.py in full.')
    print(f'Loaded {len(df)} time bins, {df["Session"].nunique()} files from {SRC_PARQUET}')

    old_db = df["PowerdB"].copy() if "PowerdB" in df.columns else None
    df = tvs.add_normalized_power(df.drop(columns=["PowerBaseline", "PowerdB", "PowerRel"], errors="ignore"))
    if old_db is not None:
        diff = (df["PowerdB"] - old_db).groupby(df["Session"]).median()
        print(f'  PowerdB change vs the saved 4-7 cm/s values (per-file median offset, dB): '
              f'median {diff.median():.2f}, range {diff.min():.2f} to {diff.max():.2f}')
    return df


def save_metadata():
    """v11's run_metadata.csv (with this script's settings) + copies of v11, the
    ACG and LFP_Preprocess scripts, plus a copy of this script."""
    tvs.save_run_metadata(tvs.META_DIR)
    note = pd.DataFrame({'parameter': ['standalone_script', 'source_parquet', 'note'],
                         'value': [Path(__file__).name if '__file__' in globals() else
                                   'StndAln_ThetaVsSpeed_dBBaseline4to90.py',
                                   str(SRC_PARQUET),
                                   'PowerdB re-normalised from the saved per-time-bin rows; '
                                   'only PowerdB analysed among the power measures']})
    note.to_csv(tvs.META_DIR / 'standalone_note.csv', index=False)
    try:
        shutil.copy2(Path(__file__).resolve(), tvs.META_DIR)
    except NameError:
        pass


# %% ==================== Driver =====================================================

if __name__ == "__main__":
    configure_v11()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    save_metadata()

    df = load_rows()
    df.to_parquet(tvs.OUTPUT_PARQUET, index=False)
    print(f'Saved {len(df)} rows -> {tvs.OUTPUT_PARQUET}')
    tvs.save_baseline_coverage(df)

    tvs.run_speed_vs_theta_stats(df)              # mixed model (session as random intercept)
    tvs.run_speed_vs_theta_persession_stats(df)   # Dunn et al. Fig. 3 per-file OLS
    tvs.run_individual_correlations(df)           # one OLS plot per file + % / both / all-files figures
    tvs.run_arena_session_comparisons(df)         # all of the above per session / arena type
    print(f'\nDone -> {OUT_DIR}')
