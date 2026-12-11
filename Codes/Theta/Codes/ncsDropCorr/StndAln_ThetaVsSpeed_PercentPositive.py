"""
STANDALONE: re-draw only the individual-correlation % summary plot of
ThetaVsSpeed_v10_Ferret_Mobility.py from the per-time-bin rows saved by its
last full run (Mobility_v6_ACGThetaFilt/ThetaVsSpeed_Mobility_out.parquet). No
.ncs file is re-read and the per-file correlation PNGs, mixed models, slope
plots and arena / session-type comparisons are not redrawn.

Writes, into the parquet's folder (OUT_DIR):
  IndividualCorrel_PercentPositive.png   Frequency + PowerdB, all + by animal
  IndividualCorrel_per_file.xlsx         per-file rows + class counts
With a recording unit (REC_SIG_RULE != 'file') also
  RecFileStats/IndividualCorrel_PercentPositive_Files.png (+ FileClasses.xlsx)
(the file-unit version; with the file unit, v10's default, it would repeat the
figure above).

The bars and percentages use the fitted units only: files with < 3 speed bins
(recordings with no fitted file, with a recording unit) are not fitted and are
left out; their count is given in the figure text.

The arena / session-type comparison version (Comparisons/.../
IndividualCorrel_PercentPositive.png) uses the same bars but is drawn only by
the comparison run (StndAln_ThetaVsSpeed_FileUnitPlots.py, RUN_COMPARISONS).

All logic is imported from ThetaVsSpeed_v10_Ferret_Mobility.py (its pipeline is
behind __main__), so this script and a full run give the same plot.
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

import ThetaVsSpeed_v10_Ferret_Mobility as tvs   # noqa: E402

# Per-time-bin parquet of the full run. None: the first that exists of
# tvs.OUTPUT_PARQUET (Mobility_v6_ACGThetaFilt/ThetaVsSpeed_Mobility_out.parquet)
# and the Regrid folder of the earlier three-mapping v10 run (same bins)
PARQUET = None
# Output folder. None: the parquet's own folder (where that run's figures are,
# e.g. Mobility_v6_ACGThetaFilt/Regrid)
OUT_DIR = None


def default_parquet():
    """tvs.OUTPUT_PARQUET, else the earlier run's Regrid/ parquet."""
    main_pq = Path(tvs.OUTPUT_PARQUET)
    for p in (main_pq, main_pq.parent / 'Regrid' / main_pq.name):
        if p.is_file():
            return p
    raise FileNotFoundError(f'No {main_pq.name} in {main_pq.parent} or its Regrid folder -- '
                            f'run ThetaVsSpeed_v10_Ferret_Mobility.py in full first, or set PARQUET.')


def load_rows(parquet=PARQUET):
    parquet = Path(parquet) if parquet is not None else default_parquet()
    if not parquet.is_file():
        raise FileNotFoundError(f'{parquet} not found -- run ThetaVsSpeed_v10_Ferret_Mobility.py in full first.')
    df = pd.read_parquet(parquet)
    needed = {"Session", "Recording", "Animal", "Mobile", "Speed", "Frequency", "Power", "PowerdB"}
    missing = needed - set(df.columns)
    if missing:
        raise ValueError(f'{parquet.name} lacks columns {sorted(missing)} -- '
                         f're-run ThetaVsSpeed_v10_Ferret_Mobility.py in full.')
    print(f'Loaded {len(df)} time bins, {df["Session"].nunique()} files, '
          f'{df["Recording"].nunique()} recordings from {parquet}')
    return df, parquet


def main(parquet=PARQUET, out_dir=OUT_DIR):
    df, parquet = load_rows(parquet)
    out_dir = Path(out_dir) if out_dir is not None else parquet.parent
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f'Output -> {out_dir}  (unit: {tvs.unit_name()})')

    cls_long, files_long, *_ = tvs.individual_fit_classes(df)
    tvs.plot_percent_positive(cls_long, out_dir / "IndividualCorrel_PercentPositive.png")
    tvs.save_individual_correl_tables(cls_long, files_long, out_dir / "IndividualCorrel_per_file.xlsx")
    print(f'  saved {out_dir / "IndividualCorrel_PercentPositive.png"}')
    if not tvs.unit_is_file():
        tvs.run_recfile_stats(files_long, out_dir / tvs.REC_FILE_DIR.name)
    print('Done.')


if __name__ == "__main__":
    main()
