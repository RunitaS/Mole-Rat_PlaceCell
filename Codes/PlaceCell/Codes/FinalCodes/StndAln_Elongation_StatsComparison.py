# -*- coding: utf-8 -*-
"""
STANDALONE (temporary): place-field ELONGATION along the curved centre line
only, so that the full ArenaSessionType_StatsComparison_v21.py does not have to
be re-run. The same analysis is part of v21 (FIELD_SHAPE_METRICS /
ELONGATION_METRICS); this script imports everything from there (`asc`) and from
PlaceFieldShape_Utils (`asc.pfs`), and only chooses the inputs and the output
folder.

Per place field (PlaceFieldShape_Utils.field_elongation), from the field's bins
alone (firing rates not used; bins as squares, bin b spans b .. b + 1). Every
line stays inside the field, so arc-shaped fields (along the wall of the round
arena) are measured along the arc:
  1. ends           = the two field points farthest apart along paths inside
                      the field
  2. centre line    = the path between them that keeps furthest from the
                      field's edges, smoothed (1 bin); its length =
                      fld_cmax_len_cm
  3. cross-sections = perpendicular to the centre line at 1/4, 1/2 and 3/4 of
                      its length, each the continuous piece of field it crosses
                      there (stops at the first gap); their mean = fld_cmin_len_cm
  4. elongation ratio = fld_cmax_len_cm / fld_cmin_len_cm
  Circle fields: on the linearized 2-D map of the ring (the same 2-D bins as
  v21's field shape; LIN_SOURCE below).

Statistics: v21's continuous test (asc.CONTINUOUS_TEST = 'KW': Kruskal-Wallis
omnibus + pairwise Mann-Whitney U, Holm-corrected), at v21's five levels, for
fld_cmax_len_cm, fld_cmin_len_cm and fld_elongation_ratio (one value per field
of a place cell).

Output, all in ELONG_DIR = OUTPUT_DIR\\Elongation (nothing else is modified):
    SessionType\\<arena>\\            FieldShape_<metric>.png + Histograms\\Hist_FieldShape_<metric>.png
    ArenaType\\                       Circle / Linear / Open
    AnimalControlledArenaType\\       Circle vs Open | Linear vs Open, side by side
                                     (+ Elongation_AnimalControlled_Stats.xlsx)
    AnimalID\\                        animals
    AllCells\\                        all fields pooled, no tests
    (with INCLUDE_WALL_DISTANCE: WallDistance\\WallDist_FieldShape_<metric>.png in each)
    FieldMaps\\<session>\\<unit>_field_dimensions.png  (RUN_FIELD_MAPS) v21's field
                                     dimension figure with the curved centre line
                                     (magenta) and its three cross-sections (dashed
                                     magenta)
    Elongation_Stats.xlsx            Desc / Omnibus / PostHoc per level
    Elongation_AllStats.csv          the same, long format
    Elongation_PerField.xlsx         per-field values (the three cross-sections,
                                     centre-line straightness, ...), place-cell
                                     fields with a shape
    RunSnapshots\\<time>_Elongation\\  code + every parameter

Run:  python StndAln_Elongation_StatsComparison.py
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

pfs = asc.pfs

# ── Parameters ──────────────────────────────────────────────────────────────

# v21's OUTPUT_DIR; everything of this script goes into its 'Elongation' subfolder.
OUTPUT_DIR = asc.OUTPUT_DIR
ELONG_DIR  = os.path.join(OUTPUT_DIR, 'Elongation')

# Circle fields' linearized 2-D bins:
#   'auto'   : from asc.FIELD_SHAPE_EXCEL (written by v21 / FieldShape_StatsComparison_v1)
#              if it has the fld_lin_* columns, else rebuilt
#   'excel'  : from asc.FIELD_SHAPE_EXCEL (error if missing)
#   'rebuild': rebuilt from the .ntt + tracking files (asc.run_circle_linearization, slow)
LIN_SOURCE = 'auto'

# Per-cell field figures with the elongation lines (slow: every ratemap is rebuilt),
# for the cells of FD_ARENAS (None = every arena), in ELONG_DIR\FIELD_MAPS_SUBDIR.
RUN_FIELD_MAPS   = True
FD_ARENAS        = None
FIELD_MAPS_SUBDIR = 'FieldMaps'

# Elongation metrics vs the wall distance of the cell's raw-map peak bin (v21's
# wall-distance plots / trend tests; 'WD_Cells' of WD_CELLS_EXCEL from a full v21 run).
INCLUDE_WALL_DISTANCE = False
WD_CELLS_EXCEL        = os.path.join(OUTPUT_DIR, 'SessionArena_Stats.xlsx')

STATS_XLSX     = os.path.join(ELONG_DIR, 'Elongation_Stats.xlsx')
STATS_CSV      = os.path.join(ELONG_DIR, 'Elongation_AllStats.csv')
PER_FIELD_XLSX = os.path.join(ELONG_DIR, 'Elongation_PerField.xlsx')
AC_STATS_XLSX  = 'Elongation_AnimalControlled_Stats.xlsx'   # in ELONG_DIR\ANIMAL_CONTROLLED_DIR

# Only the elongation metrics, with v21's labels.
METRICS = {c: asc.FIELD_SHAPE_METRICS[c] for c in asc.ELONGATION_METRICS}

# v21 functions read these module globals: only the elongation metrics are compared
# (also by the wall-distance step), field figures go to ELONG_DIR.
asc.FIELD_SHAPE_METRICS = dict(METRICS)
asc.FD_ARENAS    = FD_ARENAS
asc.FD_SAVE_ROOT = os.path.join(ELONG_DIR, FIELD_MAPS_SUBDIR)


# ── Run snapshot ─────────────────────────────────────────────────────────────

def save_run_snapshot() -> str:
    """This script, v21 and their local modules + RunMetadata.xlsx in
    ELONG_DIR\\RunSnapshots\\<time>_Elongation."""
    now = datetime.now()
    snap_dir = os.path.join(ELONG_DIR, asc.RUN_SNAPSHOT_SUBDIR,
                            now.strftime('%Y%m%d_%H%M%S') + '_Elongation')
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

def load_saved_linearization() -> pd.DataFrame | None:
    """Circle linearization table (keys + CIRCLE_LIN_COLUMNS) from
    asc.FIELD_SHAPE_EXCEL, or None if it has none."""
    if not os.path.isfile(asc.FIELD_SHAPE_EXCEL):
        return None
    shp = pd.read_excel(asc.FIELD_SHAPE_EXCEL, sheet_name='PlaceFields')
    missing = [c for c in asc.CIRCLE_LIN_COLUMNS if c not in shp.columns]
    if missing:
        return None
    keys = ['session', 'unit', 'field_number']
    return shp[keys + asc.CIRCLE_LIN_COLUMNS]


def load_sheets() -> tuple:
    """INPUT_EXCEL 'Full' and 'PlaceFields' with every shape column (v21's
    widths + the elongation columns); Circle fields on the linearized map."""
    print(f'Loading {asc.INPUT_EXCEL} ...')
    full   = pd.read_excel(asc.INPUT_EXCEL, sheet_name='Full')
    fields = pd.read_excel(asc.INPUT_EXCEL, sheet_name='PlaceFields')
    lin = None
    if asc.CIRCLE_LIN_FIELD_SHAPE and LIN_SOURCE in ('auto', 'excel'):
        lin = load_saved_linearization()
        if lin is None and LIN_SOURCE == 'excel':
            raise RuntimeError(f'No fld_lin_* columns in {asc.FIELD_SHAPE_EXCEL}; '
                               f"run v21 first or set LIN_SOURCE = 'rebuild'.")
        if lin is not None:
            print(f'Circle linearization ({int((lin["fld_lin_status"] == "ok").sum())} fields ok) '
                  f'read from {asc.FIELD_SHAPE_EXCEL}')
    elif LIN_SOURCE not in ('auto', 'excel', 'rebuild'):
        raise ValueError(f"LIN_SOURCE must be 'auto', 'excel' or 'rebuild', got {LIN_SOURCE!r}")
    if asc.CIRCLE_LIN_FIELD_SHAPE and lin is None:
        print('Rebuilding the Circle linearization from the .ntt + tracking files ...')
    return full, asc.add_all_field_shapes(full, fields, lin=lin)


def summarize(shape_df: pd.DataFrame):
    n = len(shape_df)
    curved = int((shape_df['fld_cline_straightness'] < 0.9).sum())
    print(f'\nElongation: {n} place field(s) with a shape; {curved} with a curved centre line '
          f'(straightness < 0.9).')
    cols = list(METRICS) + ['fld_cline_straightness']
    print(shape_df.groupby('arena_type')[cols].median().round(3)
          .rename(columns=lambda c: f'median {c}').to_string())


def save_per_field(shape_df: pd.DataFrame):
    cols = (['session', 'unit', 'field_number', 'animal', 'arena_type', 'session_type']
            + pfs.ELONGATION_COLUMNS + ['fld_max_width_cm', 'fld_min_width_cm', 'fld_width_ratio'])
    cols = [c for c in cols if c in shape_df.columns]
    _write_xlsx({'PerField': shape_df[cols]}, PER_FIELD_XLSX)
    print(f'Per-field elongation values saved to {PER_FIELD_XLSX}')


# ── Wall distance ────────────────────────────────────────────────────────────

def build_wd_dfs(full_df: pd.DataFrame, shape_df: pd.DataFrame) -> dict:
    cells = pd.read_excel(WD_CELLS_EXCEL, sheet_name='WD_Cells')
    cells['_skey'] = cells['session'].map(asc._session_key)
    cells['_ukey'] = cells['unit'].map(asc._unit_key)
    print(f'\nWall distance of {len(cells)} unit(s) read from {WD_CELLS_EXCEL} (WD_Cells)')
    return {'full':  asc.attach_distance(full_df, cells, "Wall distance, table 'full'"),
            'shape': asc.attach_distance(shape_df, cells, "Wall distance, table 'shape'")}


# ── One comparison ───────────────────────────────────────────────────────────

def run_elongation_comparison(grp, full_df: pd.DataFrame, shape_df: pd.DataFrame,
                              plots_dir: str, wd_dfs: dict | None = None) -> dict:
    """Box plots in `plots_dir`, histograms in `plots_dir`\\Histograms (as v21's
    field-shape part of run_comparison). Returns {table_name: table}."""
    name = grp.title or grp.noun.capitalize()
    what = (f'comparing {grp.noun}: {[asc._label(g) for g in grp.order]}' if grp.tests
            else f'{", ".join(grp.order)} pooled, no tests')
    print(f'\n{"=" * 70}\n{name} -- elongation, {what}\n{"=" * 70}')
    print('Place fields per group:')
    print(shape_df[grp.col].value_counts().reindex(grp.order).fillna(0).astype(int))
    if not len(full_df) or not len(shape_df):
        print('No place fields; skipping.')
        return {}

    grp = replace(grp, shade=asc.cell_shades(full_df))
    desc, omni, post = asc.run_all_comparisons(shape_df, METRICS, 'FieldShape', grp, plots_dir)
    hist_dir = os.path.join(plots_dir, 'Histograms')
    os.makedirs(hist_dir, exist_ok=True)
    for col, label in METRICS.items():
        asc.plot_histogram_by_group(shape_df, col, label,
                                    os.path.join(hist_dir, f'Hist_FieldShape_{col}.png'), grp)
    print(f'Box plots saved to {plots_dir}, histograms to {hist_dir}')
    if grp.tests:
        asc._print_significant(omni, f'{name}, elongation', 45, 16)

    tables = {'Desc': desc, 'Omnibus': omni, 'PostHoc': post}
    if wd_dfs is not None:
        tables.update(asc.run_wall_distance(grp, wd_dfs, os.path.join(plots_dir, asc.WD_PLOTS_SUBDIR),
                                            metric_tables=('shape',)))
    return tables


def run_animal_controlled(full_df, shape_df, wd_dfs) -> dict:
    """Level 3: each comparison in a temporary folder, then combined side by side
    (same y-range) into ELONG_DIR\\ANIMAL_CONTROLLED_DIR."""
    out_dir = os.path.join(ELONG_DIR, asc.ANIMAL_CONTROLLED_DIR)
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

                sel_shape = _select(shape_df)
                print(f'\n{name}: place fields per animal and arena:')
                print(pd.crosstab(sel_shape['animal'], sel_shape['arena_type'], margins=True))
                tables = run_elongation_comparison(
                    grp, _select(full_df), sel_shape, os.path.join(tmp_dir, name),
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
        print(f'\nAnimal-controlled elongation statistics saved to {xlsx}')
    return all_tables


def _write_xlsx(tables: dict, path: str):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with pd.ExcelWriter(path, engine='openpyxl') as writer:
        for sheet, tbl in tables.items():
            tbl.to_excel(writer, sheet_name=sheet[:31], index=False)


# ── Main ─────────────────────────────────────────────────────────────────────

def main():
    os.makedirs(ELONG_DIR, exist_ok=True)
    save_run_snapshot()

    full, fields = load_sheets()
    full_df      = asc.build_full_metrics_df(full)
    shape_df     = asc.build_field_shape_df(full, fields)
    all_units_df = asc.build_all_units_df(full)
    summarize(shape_df)
    save_per_field(shape_df)

    if RUN_FIELD_MAPS:
        asc.run_field_dimension_maps()

    wd_dfs = build_wd_dfs(full_df, shape_df) if INCLUDE_WALL_DISTANCE else None

    def _sub(dfs, select):
        return None if dfs is None else {k: select(d) for k, d in dfs.items()}

    all_tables = {}
    # 1. Session types within each arena
    for arena in asc.ARENA_TYPES:
        grp = asc.session_grouping(arena)

        def _in_arena(d, arena=arena, grp=grp):
            return d[(d['arena_type'] == arena) & d['session_type'].isin(grp.order)]

        tables = run_elongation_comparison(grp, _in_arena(full_df), _in_arena(shape_df),
                                           os.path.join(ELONG_DIR, 'SessionType', arena),
                                           wd_dfs=_sub(wd_dfs, _in_arena))
        for name, tbl in tables.items():
            if len(tbl) and 'arena_type' not in tbl.columns:
                tbl.insert(0, 'arena_type', arena)
            all_tables[f'Ses{arena}_{name}'] = tbl

    # 2. Arena types
    for name, tbl in run_elongation_comparison(asc.ARENA_GROUPING, full_df, shape_df,
                                               os.path.join(ELONG_DIR, 'ArenaType'),
                                               wd_dfs=wd_dfs).items():
        all_tables[f'Arena_{name}'] = tbl

    # 3. Animal-controlled arena types
    all_tables.update(run_animal_controlled(full_df, shape_df, wd_dfs))

    # 4. Animal IDs
    animal_grp = asc.animal_id_grouping(all_units_df)
    for name, tbl in run_elongation_comparison(animal_grp, full_df, shape_df,
                                               os.path.join(ELONG_DIR, asc.ANIMAL_ID_DIR),
                                               wd_dfs=wd_dfs).items():
        all_tables[f'Animal_{name}'] = tbl

    # 5. All cells pooled (no tests, no wall distance -- as in v21)
    for name, tbl in run_elongation_comparison(asc.ALL_CELLS_GROUPING, full_df, shape_df,
                                               os.path.join(ELONG_DIR, asc.ALL_CELLS_DIR)).items():
        if 'Omnibus' not in name and 'PostHoc' not in name:
            all_tables[f'All_{name}'] = tbl

    _write_xlsx(all_tables, STATS_XLSX)
    print(f'\nElongation statistics saved to {STATS_XLSX}')
    parts = []
    for sheet, tbl in all_tables.items():
        if tbl is not None and len(tbl):
            tbl = tbl.copy()
            tbl.insert(0, 'table', sheet)
            parts.append(tbl)
    if parts:
        pd.concat(parts, ignore_index=True).to_csv(STATS_CSV, index=False, encoding='utf-8-sig')
        print(f'Also saved to {STATS_CSV}')
    print(f'\nDone. Elongation plots saved under {ELONG_DIR}')


if __name__ == '__main__':
    main()
