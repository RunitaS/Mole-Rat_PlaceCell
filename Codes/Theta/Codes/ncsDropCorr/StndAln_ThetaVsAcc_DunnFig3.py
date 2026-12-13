"""
Standalone: the ThetaVsAcc_v5.py analysis (Dunn et al. 2022 Fig. 3 method with
acceleration as the predictor) from a saved per-time-bin parquet, without
re-running the LFP pipeline.

Input: ThetaVsAcc_v5's OUTPUT_PARQUET if it exists, else v4's
Results/ThetaVsAcc_ACGTheta_v2/ThetaVsAcc_out.parquet (same pipeline, same rows).
Output: argv[1] if given, else ThetaVsAcc_v5.OUTPUT_DIR
(Results/ThetaVsAcc_ACGTheta_v3_DunnFig3):
  <out>/                 summary figures + tables over all epochs
  <out>/DunnFig3/        per-file fits, bins, summary, PerFile/<file>.png
  <out>/Acc, <out>/Decel the same on the acceleration / deceleration epochs
  <out>/meta             run metadata + copies of the scripts
Set PLOT_FILES = False (or argv[2] = 0) to skip the ~650 per-file figures.

All logic is in ThetaVsAcc_v5.py (run_dunn_analyses).
"""
import shutil
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, r'C:\Runita\NMR\Mole-Rat_PlaceCell\Codes\Theta\Codes\ncsDropCorr')
import ThetaVsAcc_v5 as tva

PLOT_FILES = True
V4_PARQUET = Path(tva.ROOT_DIR) / 'Results' / 'ThetaVsAcc_ACGTheta_v2' / 'ThetaVsAcc_out.parquet'

if __name__ == "__main__":
    src = Path(tva.OUTPUT_PARQUET) if Path(tva.OUTPUT_PARQUET).is_file() else V4_PARQUET
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else tva.OUTPUT_DIR
    plot_files = bool(int(sys.argv[2])) if len(sys.argv) > 2 else PLOT_FILES
    out_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_parquet(src)
    print(f'Read {len(df)} rows, {df["Session"].nunique()} files <- {src}')
    tva.run_dunn_analyses(df, out_dir, plot_files=plot_files, source=str(src))

    meta_dir = out_dir / 'meta'
    tva.save_run_metadata(meta_dir, source=str(src))
    shutil.copy2(Path(__file__).resolve(), meta_dir)
    print(f'Done -> {out_dir}')
