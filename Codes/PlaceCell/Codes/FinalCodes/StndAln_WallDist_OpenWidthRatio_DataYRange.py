# -*- coding: utf-8 -*-
"""
StndAln_WallDist_OpenWidthRatio_DataYRange.py

Redraws ONE plot of WallDistance_Continuum_v2.py:
    WallDistanceContinuum\\Arena\\Open\\WallDist_FieldShape_fld_width_ratio.png
with the y-axis fitted to the values in that plot (Open fields only: lowest to highest value,
padded by Y_PAD_FRAC as in the main script) instead of the common range over all arenas.
Everything else (data, tests, point shades, layout) comes from WallDistance_Continuum_v2.py,
which is imported and not changed.

Wall distances: by default read from the 'WD_Cells' sheet of the main script's
WallDistance_Stats.xlsx (the run that drew the original plot), so no .ntt re-scan is needed.
RESCAN = True re-scans WD_PLACE_CELL_DIR as the main script does (slow).

Output: <WDC>\\Arena\\Open\\temp\\WallDist_FieldShape_fld_width_ratio_DataYRange.png
"""

import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import WallDistance_Continuum_v2 as wdc     # noqa: E402
v = wdc.v

ARENA = 'Open'
METRIC_STEM = 'FieldShape_fld_width_ratio'
RESCAN = False
OUT_DIR = os.path.join(wdc.WDC_DIR, 'Arena', ARENA, 'temp')
OUT_NAME = f'WallDist_{METRIC_STEM}_DataYRange.png'
OLD_YNOTE = 'y-axis: the same range in every wall-distance plot of this metric.'
NEW_YNOTE = (f'y-axis: fitted to the values in this plot ({ARENA} only), '
             f'padded by {100 * wdc.Y_PAD_FRAC:g} % of their range.')


def cells_from_saved_stats() -> pd.DataFrame:
    path = os.path.join(wdc.WDC_DIR, wdc.STATS_NAME)
    cells = pd.read_excel(path, sheet_name='WD_Cells')
    cells['_skey'] = cells['session'].map(v._session_key)
    cells['_ukey'] = cells['unit'].map(v._unit_key)
    print(f'Wall distances from {path} (WD_Cells, {len(cells)} units)')
    # Warn if an input changed since that run.
    saved = pd.read_excel(path, sheet_name='Inputs').set_index('input')['md5']
    for key, p in wdc.INPUTS.items():
        if key in saved.index and isinstance(saved[key], str) and wdc._md5(p) != saved[key]:
            print(f'WARNING: {key} changed since the saved run ({p}); values may differ from '
                  f'the original plot.')
    return cells


def main():
    m = next(s for s in v.wd_metric_specs() if s.stem == METRIC_STEM)

    full, fields = wdc.load_full_and_fields()
    full_df = v.build_full_metrics_df(full)
    if v.INCLUDE_INFIELD_RATE:
        full_df = v.merge_infield_rate(full_df, pd.read_excel(wdc.INPUTS['IFR_EXCEL'],
                                                              sheet_name='PerCell'))
    tables = {'full': full_df, 'shape': v.build_field_shape_df(full, fields)}

    if RESCAN:
        geoms = v.make_geometries()
        units = {a: v.wall_dist_units(g, a) for a, g in geoms.items()}
        _sessions, cells_df = v.scan_place_cell_dir(geoms, units)
    else:
        cells_df = cells_from_saved_stats()
    wd = wdc.attach_wall_distance(tables, cells_df)

    # Same analysis as the main script (all arenas; shades ranked over all arenas), then the
    # Open-alone plot exactly as plot_level(per_group=True) builds it.
    grp, results, _tables = wdc.analyse_level(v.ARENA_GROUPING, wd, [m])
    res = results[m.stem]
    if ARENA not in res['trend']:
        raise RuntimeError(f'No {ARENA} cells for {m.stem}.')
    g = ARENA
    g_res = dict(subs={g: res['subs'][g]}, trend={g: res['trend'][g]},
                 across={g: res['across'][g]} if g in res['across'] else {},
                 pooled=None, interaction=None, matched=[])
    g_grp = v.replace(grp, order=[g], title=f'{v._label(g)} arena')

    # y-range from the values shown (same padding rule as wdc.y_ranges).
    y = res['subs'][g]['_y'].to_numpy(float)
    lo, hi = float(np.min(y)), float(np.max(y))
    pad = wdc.Y_PAD_FRAC * (hi - lo) if hi > lo else max(abs(hi) * 0.1, 1.0)
    ylim = (lo - pad, hi + pad)
    print(f'{ARENA} {m.stem}: n = {len(y)}, values {lo:.3f} - {hi:.3f}, ylim {ylim[0]:.3f} - '
          f'{ylim[1]:.3f}')

    # Swap the footnote on the y-axis (plot_trend looks _fig up at call time).
    orig_fig = wdc._fig

    def _fig_note(ax_w, title, handles, lines, top_extra=0.0):
        lines = [NEW_YNOTE if ln == OLD_YNOTE else ln for ln in lines]
        return orig_fig(ax_w, title, handles, lines, top_extra)
    wdc._fig = _fig_note
    try:
        out_path = os.path.join(OUT_DIR, OUT_NAME)
        wdc.plot_trend(m, g_res, g_grp, out_path, ylim)
    finally:
        wdc._fig = orig_fig
    print(f'Saved {out_path}')


if __name__ == '__main__':
    main()
