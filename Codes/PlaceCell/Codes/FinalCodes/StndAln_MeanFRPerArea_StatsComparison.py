# -*- coding: utf-8 -*-
"""
STANDALONE (temporary): MEAN FIRING RATE x COVERED AREA of the place cells
only, so that the full ArenaSessionType_StatsComparison_v21.py does not have to
be re-run. The same analysis is part of v21 (INCLUDE_AREA_NORM_FR,
EXTRA_FULL_METRICS[asc.AREA_NORM_FR_COL]); this script imports everything from
there (`asc`) and only chooses the inputs and what is compared. Multiply or
divide: asc.AREA_NORM_FR_MODE (set in v21; 'multiply' by default, 'divide' =
the first version, mean_fr_per_area). File names below are for 'multiply';
'divide' writes ..._mean_fr_per_area.png and MeanFRPerArea_*.

Per place cell:
  covered area (cm^2) = number of valid bins of the session's ratemap
                        (INPUT_EXCEL 'PlaceFields' total_occupied_bins; the
                        valid-bin mask comes from the occupancy alone, so it is
                        the same for every cell of a session)
                        x the area of one bin:
                          Linear / Open (2-D maps): 2 cm x 2 cm = 4 cm^2
                          Circle (angular bins, 2 cm of arc each):
                          2 cm x track_width_cm (as the Circle field area_cm2)
                        Time spent in each bin is not used.
  mean_fr_x_area      = mean_fr ('Full') x covered area, in Hz x cm^2
                        (asc.AREA_NORM_FR_UNIT_CM2). With even occupancy this
                        is the rate summed over the covered bins x bin area,
                        so a larger arena does not dilute it (mean_fr / area
                        did: smaller for larger arenas).

Statistics: v21's continuous test (asc.CONTINUOUS_TEST = 'KW': Kruskal-Wallis
omnibus + pairwise Mann-Whitney U, Holm-corrected), one value per place cell,
at v21's five levels.

Output, in v21's OUTPUT_DIR next to the mean_fr figures (only the new files are
written; Full_mean_fr*.png and SessionArena_Stats.xlsx are not touched):
    SessionType\\<arena>\\            Full_mean_fr_x_area.png
                                     Histograms\\Hist_Full_mean_fr_x_area.png
                                     WallDistance\\WallDist_Full_mean_fr_x_area.png
    ArenaType\\                       Circle / Linear / Open (same three files)
    AnimalControlledArenaType\\       Circle vs Open | Linear vs Open, side by side
                                     (+ MeanFRxArea_AnimalControlled_Stats.xlsx)
    AnimalID\\                        animals (same three files)
    AllCells\\                        all cells pooled, no tests, no wall distance
    MeanFRxArea_Stats.xlsx           Desc / Omnibus / PostHoc (+ WD_*) per level
    MeanFRxArea_AllStats.csv         the same, long format
    MeanFRxArea_PerCell.xlsx         'PerCell' (valid bins, area, mean_fr,
                                     mean_fr_x_area of every place cell) and
                                     'PerSession' (valid bins + area per session)
    RunSnapshots\\<time>_MeanFRxArea\\  code + every parameter

Run:  python StndAln_MeanFRPerArea_StatsComparison.py
"""

import os
import sys
import shutil
import tempfile
import platform
import importlib.metadata
from dataclasses import replace
from datetime import datetime

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ArenaSessionType_StatsComparison_v21 as asc   # noqa: E402

# ── Parameters ──────────────────────────────────────────────────────────────

# v21's OUTPUT_DIR: the plots go next to Full_mean_fr.png at every level.
OUTPUT_DIR = asc.OUTPUT_DIR

# The metric (v21's column, label and area unit).
METRIC_COL = asc.AREA_NORM_FR_COL
METRICS    = {METRIC_COL: asc.AREA_NORM_FR_LABEL}

# Wall-distance plot / trend tests (v21's run_wall_distance), with the cells' wall
# distances from 'WD_Cells' of WD_CELLS_EXCEL (a full v21 run).
INCLUDE_WALL_DISTANCE = True
WD_CELLS_EXCEL        = asc.STATS_XLSX

# Output-file stem: 'MeanFRxArea' (multiply) or 'MeanFRPerArea' (divide).
TAG = 'MeanFRxArea' if asc.AREA_NORM_FR_MODE == 'multiply' else 'MeanFRPerArea'
STATS_XLSX    = os.path.join(OUTPUT_DIR, f'{TAG}_Stats.xlsx')
STATS_CSV     = os.path.join(OUTPUT_DIR, f'{TAG}_AllStats.csv')
PER_CELL_XLSX = os.path.join(OUTPUT_DIR, f'{TAG}_PerCell.xlsx')
AC_STATS_XLSX = f'{TAG}_AnimalControlled_Stats.xlsx'   # in OUTPUT_DIR\ANIMAL_CONTROLLED_DIR

# v21's wall-distance step loops over every metric of wd_metric_specs(); here only this one.
_v21_wd_metric_specs = asc.wd_metric_specs
asc.wd_metric_specs = lambda: [m for m in _v21_wd_metric_specs() if m.col == METRIC_COL]


# ── Run snapshot ─────────────────────────────────────────────────────────────

def save_run_snapshot() -> str:
    """This script, v21 and their local modules + RunMetadata.xlsx in
    OUTPUT_DIR\\RunSnapshots\\<time>_<TAG>."""
    now = datetime.now()
    snap_dir = os.path.join(OUTPUT_DIR, asc.RUN_SNAPSHOT_SUBDIR,
                            now.strftime('%Y%m%d_%H%M%S') + f'_{TAG}')
    code_dir = os.path.join(snap_dir, 'code')
    os.makedirs(code_dir, exist_ok=True)
    mods = [asc, asc.ccs, asc.pfs, asc.pc, asc.plu]
    paths = [os.path.abspath(__file__)] + [m.__file__ for m in mods]
    for p in paths:
        shutil.copy2(p, code_dir)
    run_rows = [('run_timestamp', now.isoformat(timespec='seconds')),
                ('script', os.path.abspath(__file__)),
                ('git_commit', asc._git('rev-parse', 'HEAD') or 'n/a'),
                ('git_uncommitted_changes', asc._git('status', '--porcelain', '--', *paths) or 'none'),
                ('python', sys.version.replace('\n', ' ')),
                ('platform', platform.platform()), ('machine', platform.node())]
    for pkg in asc._SNAPSHOT_PACKAGES:
        try:
            run_rows.append((f'{pkg}_version', importlib.metadata.version(pkg)))
        except importlib.metadata.PackageNotFoundError:
            run_rows.append((f'{pkg}_version', 'not installed'))
    params = [r for m in [sys.modules[__name__]] + mods for r in asc._module_parameters(m)]
    with pd.ExcelWriter(os.path.join(snap_dir, 'RunMetadata.xlsx'), engine='openpyxl') as w:
        pd.DataFrame(run_rows, columns=['item', 'value']).to_excel(w, sheet_name='Run', index=False)
        pd.DataFrame(params, columns=['module', 'parameter', 'value']).to_excel(
            w, sheet_name='Parameters', index=False)
    print(f'Run snapshot (code + metadata) saved to {snap_dir}')
    return snap_dir


# ── Data ─────────────────────────────────────────────────────────────────────

def load_data() -> tuple:
    """(full_df with mean_fr_per_area, all_units_df, per-session area table)."""
    print(f'Loading {asc.INPUT_EXCEL} ...')
    full   = pd.read_excel(asc.INPUT_EXCEL, sheet_name='Full')
    fields = pd.read_excel(asc.INPUT_EXCEL, sheet_name='PlaceFields')
    full_df = asc.add_area_normalized_fr(asc.build_full_metrics_df(full), fields)
    return full_df, asc.build_all_units_df(full), asc.session_covered_area(fields)


def save_per_cell(full_df: pd.DataFrame, ses: pd.DataFrame):
    cols = ['session', 'unit', 'animal', 'animal_id', 'arena_type', 'session_type',
            'n_valid_bins', 'bin_area_cm2', 'covered_area_cm2', 'mean_fr', METRIC_COL]
    _write_xlsx({'PerCell': full_df[[c for c in cols if c in full_df.columns]],
                 'PerSession': ses}, PER_CELL_XLSX)
    print(f'Per-cell / per-session values saved to {PER_CELL_XLSX}')


def build_wd_dfs(full_df: pd.DataFrame) -> dict:
    cells = pd.read_excel(WD_CELLS_EXCEL, sheet_name='WD_Cells')
    cells['_skey'] = cells['session'].map(asc._session_key)
    cells['_ukey'] = cells['unit'].map(asc._unit_key)
    print(f'\nWall distance of {len(cells)} unit(s) read from {WD_CELLS_EXCEL} (WD_Cells)')
    return {'full': asc.attach_distance(full_df, cells, "Wall distance, table 'full'")}


# ── One comparison ───────────────────────────────────────────────────────────

def run_metric_comparison(grp, full_df: pd.DataFrame, plots_dir: str,
                          wd_dfs: dict | None = None) -> dict:
    """Box plot in `plots_dir`, histogram in `plots_dir`\\Histograms (as v21's
    EXTRA_FULL_METRICS part of run_comparison). Returns {table_name: table}."""
    name = grp.title or grp.noun.capitalize()
    what = (f'comparing {grp.noun}: {[asc._label(g) for g in grp.order]}' if grp.tests
            else f'{", ".join(grp.order)} pooled, no tests')
    print(f'\n{"=" * 70}\n{name} -- {asc.AREA_NORM_FR_LABEL}, {what}\n{"=" * 70}')
    print('Place cells per group:')
    print(full_df[grp.col].value_counts().reindex(grp.order).fillna(0).astype(int))
    if not len(full_df):
        print('No place cells; skipping.')
        return {}

    grp = replace(grp, shade=asc.cell_shades(full_df))
    desc, omni, post = asc.run_all_comparisons(full_df, METRICS, 'Full', grp, plots_dir)
    hist_dir = os.path.join(plots_dir, 'Histograms')
    os.makedirs(hist_dir, exist_ok=True)
    for col, label in METRICS.items():
        asc.plot_histogram_by_group(full_df, col, label,
                                    os.path.join(hist_dir, f'Hist_Full_{col}.png'), grp)
    print(f'Box plot saved to {plots_dir}, histogram to {hist_dir}')
    if grp.tests:
        asc._print_significant(omni, f'{name}, {asc.AREA_NORM_FR_LABEL}', 45, 16)

    tables = {'Desc': desc, 'Omnibus': omni, 'PostHoc': post}
    if wd_dfs is not None:
        tables.update(asc.run_wall_distance(grp, wd_dfs, os.path.join(plots_dir, asc.WD_PLOTS_SUBDIR),
                                            metric_tables=('full',)))
    return tables


def run_animal_controlled(full_df: pd.DataFrame, wd_dfs: dict | None) -> dict:
    """Level 3: each comparison in a temporary folder, then combined side by side
    (same y-range) into OUTPUT_DIR\\ANIMAL_CONTROLLED_DIR (only this metric's files)."""
    out_dir = os.path.join(OUTPUT_DIR, asc.ANIMAL_CONTROLLED_DIR)
    all_tables = {}
    with tempfile.TemporaryDirectory() as tmp_dir:
        names = list(asc.ANIMAL_CONTROLLED_COMPARISONS)
        with asc.plu.shared_y_axes([os.path.join(tmp_dir, n) for n in names]):
            for name, (animals, arenas) in asc.ANIMAL_CONTROLLED_COMPARISONS.items():
                grp = asc.animal_controlled_grouping(animals, arenas)
                wanted = {a.lower() for a in animals}

                def _select(d, grp=grp, wanted=wanted):
                    return d[d['animal'].astype(str).str.lower().isin(wanted)
                             & d['arena_type'].isin(grp.order)]

                sel = _select(full_df)
                print(f'\n{name}: place cells per animal and arena:')
                print(pd.crosstab(sel['animal'], sel['arena_type'], margins=True))
                tables = run_metric_comparison(
                    grp, sel, os.path.join(tmp_dir, name),
                    wd_dfs=None if wd_dfs is None else {k: _select(d) for k, d in wd_dfs.items()})
                tag = 'AC' + ''.join(grp.order)
                for tname, tbl in tables.items():
                    if len(tbl):
                        tbl.insert(0, 'animals', ', '.join(animals))
                    all_tables[f'{tag}_{tname}'] = tbl
        asc._combine_side_by_side([os.path.join(tmp_dir, n) for n in names], out_dir)
    if all_tables:
        xlsx = os.path.join(out_dir, AC_STATS_XLSX)
        _write_xlsx(all_tables, xlsx)
        print(f'\nAnimal-controlled statistics saved to {xlsx}')
    return all_tables


def _write_xlsx(tables: dict, path: str):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with pd.ExcelWriter(path, engine='openpyxl') as writer:
        for sheet, tbl in tables.items():
            tbl.to_excel(writer, sheet_name=sheet[:31], index=False)


# ── Main ─────────────────────────────────────────────────────────────────────

def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    save_run_snapshot()

    full_df, all_units_df, ses = load_data()
    save_per_cell(full_df, ses)
    wd_dfs = build_wd_dfs(full_df) if INCLUDE_WALL_DISTANCE else None

    def _sub(dfs, select):
        return None if dfs is None else {k: select(d) for k, d in dfs.items()}

    all_tables = {}
    # 1. Session types within each arena
    for arena in asc.ARENA_TYPES:
        grp = asc.session_grouping(arena)

        def _in_arena(d, arena=arena, grp=grp):
            return d[(d['arena_type'] == arena) & d['session_type'].isin(grp.order)]

        tables = run_metric_comparison(grp, _in_arena(full_df),
                                       os.path.join(OUTPUT_DIR, 'SessionType', arena),
                                       wd_dfs=_sub(wd_dfs, _in_arena))
        for name, tbl in tables.items():
            if len(tbl) and 'arena_type' not in tbl.columns:
                tbl.insert(0, 'arena_type', arena)
            all_tables[f'Ses{arena}_{name}'] = tbl

    # 2. Arena types
    for name, tbl in run_metric_comparison(asc.ARENA_GROUPING, full_df,
                                           os.path.join(OUTPUT_DIR, 'ArenaType'),
                                           wd_dfs=wd_dfs).items():
        all_tables[f'Arena_{name}'] = tbl

    # 3. Animal-controlled arena types
    all_tables.update(run_animal_controlled(full_df, wd_dfs))

    # 4. Animal IDs
    animal_grp = asc.animal_id_grouping(all_units_df)
    for name, tbl in run_metric_comparison(animal_grp, full_df,
                                           os.path.join(OUTPUT_DIR, asc.ANIMAL_ID_DIR),
                                           wd_dfs=wd_dfs).items():
        all_tables[f'Animal_{name}'] = tbl

    # 5. All cells pooled (no tests, no wall distance -- as in v21)
    for name, tbl in run_metric_comparison(asc.ALL_CELLS_GROUPING, full_df,
                                           os.path.join(OUTPUT_DIR, asc.ALL_CELLS_DIR)).items():
        if 'Omnibus' not in name and 'PostHoc' not in name:
            all_tables[f'All_{name}'] = tbl

    _write_xlsx(all_tables, STATS_XLSX)
    print(f'\nStatistics saved to {STATS_XLSX}')
    parts = []
    for sheet, tbl in all_tables.items():
        if tbl is not None and len(tbl):
            tbl = tbl.copy()
            tbl.insert(0, 'table', sheet)
            parts.append(tbl)
    if parts:
        pd.concat(parts, ignore_index=True).to_csv(STATS_CSV, index=False, encoding='utf-8-sig')
        print(f'Also saved to {STATS_CSV}')
    print(f'\nDone. Plots saved under {OUTPUT_DIR} (next to Full_mean_fr.png)')


if __name__ == '__main__':
    main()
