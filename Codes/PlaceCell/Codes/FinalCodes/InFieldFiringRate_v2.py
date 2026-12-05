# -*- coding: utf-8 -*-
"""
Within-field mean firing rate of every place cell, compared across the
conditions of ArenaSessionType_StatsComparison_v21.py -- standalone, so it can
run without re-running PlaceCell_Main_v22 or the whole v21 analysis.

Within-field mean firing rate (one value per place cell):
    spikes while the animal was inside any of the cell's place fields
    / time the animal spent inside them,
pooled over all of the cell's fields, moving frames only (speed >=
pc.IMMOBILITY_SPEED_CMS, and the spikes assigned to those frames: the data behind
mean_fr, the ratemaps and field_n_spikes). Equal to the occupancy-weighted mean
of the raw rate over all field bins. Same computation as PlaceCell_Main_v22
(pc._infield_firing_rate) and v21 (asc.run_infield_rate, used here):
  1. Place cells (place_cell True) and their fields (bin_coords) from INPUT_EXCEL
     ('Full', 'PlaceFields'), the workbook of the v21 statistics.
  2. Each cell's moving-only spike-count and occupancy maps are rebuilt with
     PlaceCell_Main_v22.compute_metrics from its .ntt + tracking file in
     PLACE_CELL_FOLDER (2-D grid; Circle track: the angular maps of
     pc._build_ratemap_circular, the maps its fields were detected on).
  3. Per field: field_n_spikes, field_dwell_s, field_mean_fr_hz; per cell:
     infield_n_spikes / infield_dwell_s = infield_mean_fr.
  Checks: ratemap_check is False if a field's rebuilt PLACE_FIELD_RATEMAP_TYPE
  peak differs from its INPUT_EXCEL peak_fr_hz by > asc.IFR_RATEMAP_CHECK_TOL_HZ
  (its bins may not line up with the rebuilt grid; INPUT_EXCEL predates the
  2 Nov tracking edits); spikes_match compares the rebuilt in-field spikes with
  INPUT_EXCEL field_n_spikes. EXCLUDE_RATEMAP_MISMATCH = True leaves cells that
  fail ratemap_check out of the statistics.

Statistics and plots (functions of ArenaSessionType_StatsComparison_v21,
imported as asc; same tests, colours, point shading by SIR, Holm correction),
one folder per level in OUTPUT_DIR:
  SessionType\\<arena>\\       level 1, session types within each arena
  ArenaType\\                  level 2, Circle / Linear / Open
  AnimalControlledArenaType\\  level 3, asc.ANIMAL_CONTROLLED_COMPARISONS side by side
                               (same y-range in both panels)
  AnimalID\\                   level 4, animals
  AllCells\\                   level 5, every place cell pooled, descriptives only
Each folder:
  Full_infield_mean_fr.png                 box plot + points, asc.CONTINUOUS_TEST
                                           (Kruskal-Wallis + pairwise Mann-Whitney U,
                                           Holm-Bonferroni; rows = unit x session)
  Histograms\\Hist_Full_infield_mean_fr.png one histogram per group
The wall-distance analysis of v21 is not repeated here.

V2 (5 Dec 2026) -- peak firing rate vs peak-bin sampling (INCLUDE_PEAK_DWELL_CONTROL).
Does the peak_fr difference between groups come from how long the animal sat in the
peak bin? peak_fr (INPUT_EXCEL 'Full', the raw-map maximum) falls as the dwell in its
bin rises (a short dwell gives a few spikes / a short time = a high, noisy rate).
Dwell = peak_fr_bin_dwell_s: moving-only occupancy (s) of the raw-map bin behind
peak_fr, from the PerCell sheet of v21's temporal stability workbook
(PEAK_DWELL_TS_XLSX, saved run; RUN_TEMPORAL_STABILITY = True rebuilds it), matched
by asc.add_peak_dwell_flag (session + unit). Rows with no dwell are left out of these
plots. Rows (unit x session) are treated as independent (KW + MWU, Holm), as in v21.
Two plots in every comparison folder (levels 1-4):
  PeakFR_DwellMatched.png    condition 1, occupancy-matched groups. The peak-bin dwell
                             of the comparison's cells (all groups pooled) is cut into
                             MATCH_N_STRATA equal-count strata (deciles; tied edges are
                             merged by pd.qcut). In each stratum every group keeps as many
                             randomly drawn cells as the smallest group has there (joint
                             matching over all groups; a stratum missing a group is
                             dropped), so every group has the same dwell distribution.
                             Drawn MATCH_N_SUBSAMPLES times (seed MATCH_SEED); each
                             subsample: Kruskal-Wallis + Mann-Whitney U (Holm). Stats
                             text: median statistic / p over the subsamples and the % of
                             subsamples with p < ALPHA; brackets from the median p(Holm).
                             Points / boxes: the subsample whose KW p is the median.
  PeakFR_DwellQuartiles.png  condition 2, DWELL_N_QUANTILES dwell quartiles (edges from
                             the comparison's cells pooled; right-inclusive), one panel
                             per quartile side by side (same y-range): the groups
                             compared within that quartile (KW + MWU, Holm within the
                             panel only; no correction across quartiles).
Level 5 (AllCells): no matching (one group); PeakFR_DwellQuartiles.png is one plot with
the quartiles on the x-axis, descriptives only (no tests).

Outputs:
  OUTPUT_DIR\\InFieldFiringRate.xlsx    PerCell, PerField (written by asc.run_infield_rate)
  OUTPUT_DIR\\InFieldRate_Stats.xlsx    sheets 'Ses<arena>_*', 'Arena_*', 'AC<A><B>_*',
                                       'Animal_*', 'All_*' (Desc / Omnibus / PostHoc);
                                       peak-dwell control: '*_PkMatch_Summary' (KW over the
                                       subsamples), '*_PkMatch_PostHoc', '*_PkMatch_Desc'
                                       (shown subsample), '*_PkMatch_Strata' (edges, cells
                                       per group, kept per group), '*_PkMatch_Repeats' (every
                                       subsample's tests; not in the CSV), '*_PkQuart_Desc /
                                       _Omnibus / _PostHoc' (per quartile)
  OUTPUT_DIR\\InFieldRate_AllStats.csv
  OUTPUT_DIR\\RunSnapshots\\<timestamp>\\ code + RunMetadata.xlsx
"""

import os
import sys
import shutil
import platform
import tempfile
import importlib.metadata
from dataclasses import replace
from datetime import datetime

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use('Agg')

# CellClusteredStats_Utils.py lives one folder up (appended, so this folder's
# PlaceCell_Main_v22.py and ArenaSessionType_StatsComparison_v21.py come first).
sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import PlaceCell_Main_v22 as pc
import ArenaSessionType_StatsComparison_v21 as asc   # rate rebuild, statistics, plot style
import CellClusteredStats_Utils as ccs

# ── Parameters ──────────────────────────────────────────────────────────────

# Place cells ('Full') and their fields ('PlaceFields', bin_coords): v21's INPUT_EXCEL.
INPUT_EXCEL = asc.INPUT_EXCEL

# .ntt + tracking files of those place cells (one folder per session).
PLACE_CELL_FOLDER = asc.TS_PLACE_CELL_FOLDER

OUTPUT_DIR = r'X:\NMR_group_data\Runita\Analysis\Thesis\Corr_Data_SpkQltyFilt\SpikeQualityFilt\SpikeQualityFilt_v1_PlaceCellData\PC_True_SiSkaggsAdptBin_Final\Results\PC_Char\InFieldFiringRate_v2'

# True: rebuild the rate of every cell (RESULTS_XLSX), then the statistics.
# False: run the statistics on the PerCell sheet of an existing RESULTS_XLSX.
RUN_INFIELD_RATE = True

# True: cells with a field that failed ratemap_check are left out of the statistics.
EXCLUDE_RATEMAP_MISMATCH = False

RESULTS_XLSX = os.path.join(OUTPUT_DIR, 'InFieldFiringRate.xlsx')
STATS_XLSX   = os.path.join(OUTPUT_DIR, 'InFieldRate_Stats.xlsx')
STATS_CSV    = os.path.join(OUTPUT_DIR, 'InFieldRate_AllStats.csv')
RUN_SNAPSHOT_SUBDIR = 'RunSnapshots'

METRICS = {asc.INFIELD_RATE_COL: asc.INFIELD_RATE_LABEL}
PLOT_PREFIX = 'Full'

# Rate-rebuild settings of v21 / PlaceCell_Main_v22 (listed so the run snapshot records them).
RATEMAP_CHECK_TOL_HZ = asc.IFR_RATEMAP_CHECK_TOL_HZ
MAX_WORKERS          = asc.IFR_MAX_WORKERS
IMMOBILITY_SPEED_CMS = pc.IMMOBILITY_SPEED_CMS
TARGET_BIN_CM        = pc.target_bin_cm
CONTINUOUS_TEST      = asc.CONTINUOUS_TEST

# ── Peak firing rate vs peak-bin dwell (V2) ─────────────────────────────────
INCLUDE_PEAK_DWELL_CONTROL = True

# Dwell in the raw-map bin behind peak_fr (PerCell column peak_fr_bin_dwell_s of v21's
# temporal stability workbook). False: read PEAK_DWELL_TS_XLSX (a saved v21 run);
# True: rebuild it with asc.run_ts_maps (every .ntt under asc.TS_PLACE_CELL_FOLDER;
# writes OUTPUT_DIR\asc.TS_RESULTS_XLSX and the per-cell temporal stability figures).
RUN_TEMPORAL_STABILITY = False
PEAK_DWELL_TS_XLSX = os.path.join(asc.OUTPUT_DIR, asc.TS_RESULTS_XLSX)

PEAK_COL   = 'peak_fr'
PEAK_LABEL = asc.FULL_METRICS[PEAK_COL]
DWELL_COL  = 'peak_fr_bin_dwell_s'

# Condition 1: equal-count dwell strata (pooled over the comparison's groups),
# random subsamples, seed.
MATCH_N_STRATA     = 10
MATCH_N_SUBSAMPLES = 1000
MATCH_SEED         = 0
# Condition 2: number of equal-count dwell sets (quartiles).
DWELL_N_QUANTILES  = 4

PEAK_MATCH_PNG = 'PeakFR_DwellMatched.png'
PEAK_QUART_PNG = 'PeakFR_DwellQuartiles.png'


# ── Peak firing rate vs peak-bin dwell (V2) ─────────────────────────────────

def load_peak_dwell_table() -> pd.DataFrame:
    """PerCell temporal stability table (session, unit, peak_fr_bin_dwell_s ...): read
    from PEAK_DWELL_TS_XLSX, or rebuilt by asc.run_ts_maps (RUN_TEMPORAL_STABILITY)."""
    if not RUN_TEMPORAL_STABILITY:
        print(f'Loading the peak-bin dwell (PerCell) of {PEAK_DWELL_TS_XLSX} ...')
        return pd.read_excel(PEAK_DWELL_TS_XLSX, sheet_name='PerCell')
    old_out = asc.OUTPUT_DIR
    asc.OUTPUT_DIR = OUTPUT_DIR          # run_ts_maps writes OUTPUT_DIR\TS_RESULTS_XLSX
    try:
        return asc.run_ts_maps()
    finally:
        asc.OUTPUT_DIR = old_out


def _peak_rows(df: pd.DataFrame, grp) -> pd.DataFrame:
    """Rows of the groups of `grp` with both a peak_fr and a peak-bin dwell. The red-ring
    flag of v21 is dropped, so asc.plot_metric draws a single plot without rings."""
    d = df.drop(columns=['low_peak_dwell'], errors='ignore').copy()
    for c in (PEAK_COL, DWELL_COL):
        d[c] = pd.to_numeric(d[c], errors='coerce')
    d = d.dropna(subset=[PEAK_COL, DWELL_COL])
    return d[d[grp.col].isin(grp.order)]


def _iqr_str(v) -> str:
    v = np.asarray(v, dtype=float)
    return (f'{np.median(v):.3g} [{np.percentile(v, 25):.3g}, {np.percentile(v, 75):.3g}]'
            if len(v) else 'n/a')


def _peak_desc_lines(d: pd.DataFrame, grp, present: list) -> list:
    """Per group: n, peak_fr (mean ± SD | median [Q1, Q3]) and peak-bin dwell (median [Q1, Q3])."""
    lines = []
    for g in present:
        sub = d[d[grp.col] == g]
        lines.append(f'{asc._label(g)} (n={len(sub)}): {asc._desc_str(sub[PEAK_COL])} Hz; '
                     f'peak-bin dwell median {_iqr_str(sub[DWELL_COL])} s')
    return lines


def _kw_mwu(groups: dict):
    """Kruskal-Wallis + pairwise Mann-Whitney U (Holm) of {group: values}, as v21's 'KW'
    test (ccs._classic_continuous). (None, []) if a group has < 2 values or all values tie."""
    if len(groups) < 2 or any(len(v) < 2 for v in groups.values()):
        return None, []
    try:
        return ccs._classic_continuous(groups, '')
    except ValueError:
        return None, []


def _median_pick(p: np.ndarray) -> int:
    """Index of the subsample whose p is the median (lower middle for an even count;
    NaN p values are sorted last and not counted)."""
    n_ok = int(np.isfinite(p).sum())
    order = np.argsort(np.where(np.isfinite(p), p, np.inf), kind='stable')
    return int(order[max(n_ok - 1, 0) // 2])


def run_dwell_matched(grp, df: pd.DataFrame, plots_dir: str) -> dict:
    """Condition 1: peak_fr of groups matched on peak-bin dwell (stratified random
    subsampling, joint over all groups). Saves plots_dir\\PEAK_MATCH_PNG; returns tables."""
    d = _peak_rows(df, grp)
    present = [g for g in grp.order if (d[grp.col] == g).any()]
    if len(present) < 2:
        print('Dwell-matched peak rate: fewer than 2 groups with a peak-bin dwell; skipped.')
        return {}
    d = d[d[grp.col].isin(present)].copy()

    # Equal-count strata of the pooled dwell (tied edges merged).
    d['_stratum'], edges = pd.qcut(d[DWELL_COL], MATCH_N_STRATA, labels=False,
                                   retbins=True, duplicates='drop')
    counts = (pd.crosstab(d['_stratum'], d[grp.col])
                .reindex(index=range(len(edges) - 1), columns=present, fill_value=0))
    keep = counts.min(axis=1)                                  # cells per group per stratum
    strata_tbl = pd.DataFrame({'stratum': np.arange(1, len(edges)),
                               'dwell_lo_s': edges[:-1], 'dwell_hi_s': edges[1:]})
    for g in present:
        strata_tbl[f'n_{g}'] = counts[g].to_numpy()
    strata_tbl['n_kept_per_group'] = keep.to_numpy()
    n_used, n_per = int((keep > 0).sum()), int(keep.sum())
    n_before = {g: int((d[grp.col] == g).sum()) for g in present}
    print(f'Dwell-matched peak rate: {len(edges) - 1} dwell strata, {n_used} hold every group; '
          f'{n_per} cells per group kept (before: '
          + ', '.join(f'{asc._label(g)} {n}' for g, n in n_before.items()) + ')')
    print(strata_tbl.to_string(index=False))
    if n_per < 2:
        print('    fewer than 2 matched cells per group; no test, no plot.')
        return {'PkMatch_Strata': strata_tbl}

    # Random subsamples: in each stratum, keep[s] cells drawn from every group.
    pools = {(s, g): d.index[(d['_stratum'] == s) & (d[grp.col] == g)].to_numpy()
             for s in keep.index[keep > 0] for g in present}
    rng = np.random.default_rng(MATCH_SEED)
    peak = d[PEAK_COL]
    rep_rows, picks = [], []
    for r in range(MATCH_N_SUBSAMPLES):
        idx = {g: np.concatenate([rng.choice(pools[(s, g)], int(keep[s]), replace=False)
                                  for s in keep.index[keep > 0]]) for g in present}
        omni, post = _kw_mwu({g: peak.loc[idx[g]].to_numpy(float) for g in present})
        row = {'subsample': r + 1,
               'H': omni['statistic'] if omni else np.nan,
               'p_value': omni['p_value'] if omni else np.nan}
        for p in post:
            row.update({f'{p["comparison"]} U': p['statistic'],
                        f'{p["comparison"]} p_raw': p['p_raw'],
                        f'{p["comparison"]} p_holm': p['p_holm']})
        rep_rows.append(row)
        picks.append(idx)
    reps = pd.DataFrame(rep_rows)
    pick = _median_pick(reps['p_value'].to_numpy(dtype=float))
    shown = d.loc[np.concatenate([picks[pick][g] for g in present])]
    label = f'{PEAK_LABEL} (peak-bin dwell matched)'
    desc, shown_omni, shown_post = asc.compare_groups(shown, PEAK_COL, label, grp)

    alpha = asc.ALPHA
    pairs = [f'{a} vs {b}' for i, a in enumerate(present) for b in present[i + 1:]]
    summary = pd.DataFrame([{
        'metric': label, 'test': 'Kruskal-Wallis over dwell-matched subsamples',
        'groups': ', '.join(present), 'n_before': ', '.join(f'{g} {n}' for g, n in n_before.items()),
        'n_strata': len(edges) - 1, 'n_strata_used': n_used, 'n_per_group': n_per,
        'n_subsamples': MATCH_N_SUBSAMPLES, 'seed': MATCH_SEED,
        'median_H': reps['H'].median(), 'median_p': reps['p_value'].median(),
        'pct_p_below_alpha': 100.0 * (reps['p_value'] < alpha).mean(),
        'shown_subsample': pick + 1, 'shown_H': shown_omni.get('statistic'),
        'shown_p': shown_omni.get('p_value')}])
    post_rows = []
    for c in pairs:
        if f'{c} p_holm' not in reps:
            continue
        shown_holm = (shown_post.loc[shown_post['comparison'] == c, 'p_holm'].iloc[0]
                      if len(shown_post) and (shown_post['comparison'] == c).any() else np.nan)
        post_rows.append({'metric': label, 'comparison': c, 'test': 'Mann-Whitney U',
                          'stat_name': 'U',
                          'median_U': reps[f'{c} U'].median(),
                          'median_p_raw': reps[f'{c} p_raw'].median(),
                          'p_holm': reps[f'{c} p_holm'].median(),   # median; drives the brackets
                          'pct_p_holm_below_alpha': 100.0 * (reps[f'{c} p_holm'] < alpha).mean(),
                          'shown_p_holm': shown_holm})
    post_tbl = pd.DataFrame(post_rows)

    # Stats text under the plot.
    lines = _peak_desc_lines(shown, grp, present)
    lines.append('Before matching: ' + '; '.join(
        f'{asc._label(g)} n={n_before[g]}, peak-bin dwell median '
        f'{_iqr_str(d.loc[d[grp.col] == g, DWELL_COL])} s' for g in present))
    lines.append(f'Matching: peak-bin dwell (raw-map bin of peak_fr, moving only) of all groups '
                 f'pooled, cut into {len(edges) - 1} equal-count strata (deciles; tied edges '
                 f'merged); in each stratum every group keeps as many random cells as the '
                 f'smallest group has there; {n_used}/{len(edges) - 1} strata hold every group; '
                 f'{n_per} cells per group.')
    lines.append(f'{MATCH_N_SUBSAMPLES} random subsamples (seed {MATCH_SEED}); shown: '
                 f'subsample {pick + 1}, the one with the median Kruskal-Wallis p.')
    if grp.tests and reps['p_value'].notna().any():
        mp = reps['p_value'].median()
        lines.append(f'Kruskal-Wallis over the subsamples: median H = {reps["H"].median():.3f}, '
                     f'dof = {len(present) - 1}, median p = {asc._fmt_p(mp)} {asc._stars(mp)}; '
                     f'p < {alpha:g} in {summary["pct_p_below_alpha"].iloc[0]:.1f} % of subsamples')
        lines.append('Post-hoc Mann-Whitney U (Holm-Bonferroni within each subsample), '
                     'median over the subsamples:')
        for _, r in post_tbl.iterrows():
            lines.append(f'{asc._pair_label(r["comparison"])}: U = {r["median_U"]:.1f}, '
                         f'p = {asc._fmt_p(r["median_p_raw"])}, p(Holm) = {asc._fmt_p(r["p_holm"])} '
                         f'{asc._stars(r["p_holm"])}; p(Holm) < {alpha:g} in '
                         f'{r["pct_p_holm_below_alpha"]:.1f} % of subsamples')
        lines.append('Brackets: median p(Holm) < 0.05. Rows (unit x session) treated as independent.')
    elif grp.tests:
        lines.append('Insufficient data for a statistical test')
    os.makedirs(plots_dir, exist_ok=True)
    asc.plot_metric(shown, PEAK_COL, label, os.path.join(plots_dir, PEAK_MATCH_PNG), grp,
                    stats_lines=lines, posthoc_df=post_tbl if grp.tests else None)
    for c in pairs:
        r = post_tbl[post_tbl['comparison'] == c]
        if len(r):
            print(f'    {c}: median p(Holm) {r["p_holm"].iloc[0]:.4g}, '
                  f'p(Holm) < {alpha:g} in {r["pct_p_holm_below_alpha"].iloc[0]:.1f} %')
    print(f'    KW: median p {summary["median_p"].iloc[0]:.4g}, '
          f'p < {alpha:g} in {summary["pct_p_below_alpha"].iloc[0]:.1f} % of subsamples')
    return {'PkMatch_Summary': summary, 'PkMatch_PostHoc': post_tbl, 'PkMatch_Desc': desc,
            'PkMatch_Strata': strata_tbl, 'PkMatch_Repeats': reps}


def _quartile_title(grp, q: int, lo: float, hi: float) -> str:
    return (f'{grp.title + " | " if grp.title else ""}'
            f'peak-bin dwell Q{q} ({lo:.3g}–{hi:.3g} s)')


def run_dwell_quartiles(grp, df: pd.DataFrame, plots_dir: str) -> dict:
    """Condition 2: the comparison's cells split into DWELL_N_QUANTILES equal-count sets of
    peak-bin dwell (pooled edges); groups compared within each set, one panel per set side
    by side (plots_dir\\PEAK_QUART_PNG). Level 5 (no tests): one plot, sets on the x-axis."""
    d = _peak_rows(df, grp)
    if not len(d):
        print('Dwell quartiles: no row with a peak-bin dwell; skipped.')
        return {}
    d['_q'], edges = pd.qcut(d[DWELL_COL], DWELL_N_QUANTILES, labels=False,
                             retbins=True, duplicates='drop')
    n_q = len(edges) - 1
    print(f'Dwell quartiles (pooled edges, s): {np.round(edges, 4).tolist()}')
    print(pd.crosstab(d['_q'] + 1, d[grp.col]).reindex(columns=[g for g in grp.order
                                                                 if g in set(d[grp.col])]).to_string())
    os.makedirs(plots_dir, exist_ok=True)
    out_path = os.path.join(plots_dir, PEAK_QUART_PNG)
    label = PEAK_LABEL

    if not grp.tests:
        # One group (level 5): the sets themselves on the x-axis, descriptives only.
        names = [f'Q{q + 1}\n{edges[q]:.3g}–{edges[q + 1]:.3g} s' for q in range(n_q)]
        d['dwell_quartile'] = [names[int(q)] for q in d['_q']]
        qgrp = asc.Grouping('dwell_quartile', names, 'peak-bin dwell quartiles',
                            title=grp.title, shade=grp.shade, tests=False)
        desc, _o, _p = asc.compare_groups(d, PEAK_COL, label, qgrp)
        lines = _peak_desc_lines(d, qgrp, [n for n in names if (d['dwell_quartile'] == n).any()])
        lines.append(f'Peak-bin dwell cut into {n_q} equal-count sets (pooled edges, right-inclusive).')
        asc.plot_metric(d, PEAK_COL, label, out_path, qgrp, stats_lines=lines)
        desc.insert(0, 'dwell_quartile', desc.pop('dwell_quartile').str.split('\n').str[0])
        return {'PkQuart_Desc': desc}

    descs, omnis, posts = [], [], []
    with tempfile.TemporaryDirectory() as tmp:
        dirs = [os.path.join(tmp, f'Q{q + 1}') for q in range(n_q)]
        for p in dirs:
            os.makedirs(p)
        # Same y-range in the panels of all sets.
        with asc.plu.shared_y_axes(dirs):
            for q in range(n_q):
                sub = d[d['_q'] == q]
                qgrp = replace(grp, title=_quartile_title(grp, q + 1, edges[q], edges[q + 1]))
                present = [g for g in grp.order if (sub[grp.col] == g).any()]
                print(f'  Q{q + 1} ({edges[q]:.4g}-{edges[q + 1]:.4g} s): '
                      + ', '.join(f'{asc._label(g)} {int((sub[grp.col] == g).sum())}' for g in present))
                if not present:
                    continue
                desc, omni, post = asc.compare_groups(sub, PEAK_COL, label, qgrp)
                lines = (_peak_desc_lines(sub, qgrp, present)
                         + asc._test_lines(omni, post) + asc._model_note_lines(omni)
                         + ['Dwell sets: pooled equal-count edges of this comparison; Holm '
                            'within this panel only.'])
                asc.plot_metric(sub, PEAK_COL, label, os.path.join(dirs[q], 'panel.png'), qgrp,
                                stats_lines=lines, posthoc_df=post)
                info = {'dwell_quartile': f'Q{q + 1}', 'dwell_lo_s': edges[q], 'dwell_hi_s': edges[q + 1]}
                for tbl, store in ((desc, descs), (post, posts)):
                    if len(tbl):
                        t = tbl.copy()
                        for i, (k, v) in enumerate(info.items()):
                            t.insert(i, k, v)
                        store.append(t)
                omnis.append({**info, **omni})
                if omni.get('significant'):
                    print(f'    KW p = {omni["p_value"]:.4g} (significant)')
        panels = [os.path.join(p, 'panel.png') for p in dirs]
        panels = [p if os.path.isfile(p) else None for p in panels]
        if any(panels):
            asc._stitch_side_by_side(panels, out_path)
    return {'PkQuart_Desc': pd.concat(descs, ignore_index=True) if descs else pd.DataFrame(),
            'PkQuart_Omnibus': pd.DataFrame(omnis),
            'PkQuart_PostHoc': pd.concat(posts, ignore_index=True) if posts else pd.DataFrame()}


def run_peak_dwell(grp, df: pd.DataFrame, plots_dir: str) -> dict:
    """Both peak-bin dwell controls of one comparison (grp.shade already set)."""
    if not INCLUDE_PEAK_DWELL_CONTROL or DWELL_COL not in df.columns:
        return {}
    print(f'\n-- Peak firing rate vs peak-bin dwell: {grp.title or grp.noun} --')
    tables = {}
    if grp.tests:
        tables.update(run_dwell_matched(grp, df, plots_dir))
    tables.update(run_dwell_quartiles(grp, df, plots_dir))
    return tables


# ── One comparison ──────────────────────────────────────────────────────────

def run_rate_comparison(grp, df: pd.DataFrame, plots_dir: str) -> dict:
    """Box plot + histogram + tests of the within-field rate across the groups of
    `grp`, and the peak-bin dwell controls of peak_fr (run_peak_dwell); df already
    restricted to the cells to compare. Returns {table: df}."""
    name = grp.title or grp.noun.capitalize()
    print(f'\n{"=" * 70}\n{name} -- {[asc._label(g) for g in grp.order]}\n{"=" * 70}')
    # Point shade: the cell's SIR rank among this comparison's place cells (as v21).
    grp = replace(grp, shade=asc.cell_shades(df))
    tables = {}
    has = df[df[asc.INFIELD_RATE_COL].notna()]
    print('Place-cell rows with a within-field rate per group:')
    print(has[grp.col].value_counts().reindex(grp.order).fillna(0).astype(int).to_string())
    if not len(has):
        print('No within-field rate; skipping its plots.')
    else:
        os.makedirs(plots_dir, exist_ok=True)
        desc, omni, post = asc.run_all_comparisons(df, METRICS, PLOT_PREFIX, grp, plots_dir)
        hist_dir = os.path.join(plots_dir, 'Histograms')
        os.makedirs(hist_dir, exist_ok=True)
        for col, label in METRICS.items():
            asc.plot_histogram_by_group(df, col, label,
                                        os.path.join(hist_dir, f'Hist_{PLOT_PREFIX}_{col}.png'), grp)
        if grp.tests:
            asc._print_significant(omni, name, 45, 16)
        tables.update({'Desc': desc, 'Omnibus': omni, 'PostHoc': post})
    tables.update(run_peak_dwell(grp, df, plots_dir))
    print(f'Plots saved to {plots_dir}')
    return tables


def run_animal_controlled(df: pd.DataFrame, out_dir: str) -> dict:
    """Level 3: each asc.ANIMAL_CONTROLLED_COMPARISONS entry, plots side by side."""
    all_tables = {}
    with tempfile.TemporaryDirectory() as tmp:
        # Same y-range for the two versions of every plot (asc.plu.shared_y_axes).
        with asc.plu.shared_y_axes([os.path.join(tmp, n) for n in asc.ANIMAL_CONTROLLED_COMPARISONS]):
            for name, (animals, arenas) in asc.ANIMAL_CONTROLLED_COMPARISONS.items():
                grp = asc.animal_controlled_grouping(animals, arenas)
                wanted = {a.lower() for a in animals}
                sel = df[df['animal'].astype(str).str.lower().isin(wanted)
                         & df['arena_type'].isin(grp.order)]
                print(f'\n{name}: place-cell rows per animal and arena:')
                print(pd.crosstab(sel['animal'], sel['arena_type'], margins=True).to_string())
                tables = run_rate_comparison(grp, sel, os.path.join(tmp, name))
                tag = 'AC' + ''.join(grp.order)   # e.g. 'ACCircleOpen'
                for tname, tbl in tables.items():
                    if len(tbl):
                        tbl.insert(0, 'animals', ', '.join(animals))
                    all_tables[f'{tag}_{tname}'] = tbl
        asc._combine_side_by_side([os.path.join(tmp, n) for n in asc.ANIMAL_CONTROLLED_COMPARISONS],
                                  out_dir)
    return all_tables


# ── Run snapshot ────────────────────────────────────────────────────────────

def _module_settings() -> dict:
    return {k: v for k, v in globals().items()
            if k.isupper() and not k.startswith('_')
            and isinstance(v, (str, int, float, bool, list, tuple, dict, type(None)))}


def save_run_snapshot() -> str:
    """This script + the local modules it uses, and RunMetadata.xlsx (run info +
    every setting of this script, v21 and PlaceCell_Main_v22), in
    OUTPUT_DIR\\RUN_SNAPSHOT_SUBDIR\\<timestamp>."""
    now = datetime.now()
    snap = os.path.join(OUTPUT_DIR, RUN_SNAPSHOT_SUBDIR, now.strftime('%Y%m%d_%H%M%S'))
    code = os.path.join(snap, 'code')
    os.makedirs(code, exist_ok=True)
    script = os.path.abspath(__file__)
    mods = [pc, asc, ccs, asc.plu]
    for p in [script] + [m.__file__ for m in mods]:
        shutil.copy2(p, code)
    run = [('run_timestamp', now.isoformat(timespec='seconds')), ('script', script),
           ('git_commit', asc._git('rev-parse', 'HEAD') or 'n/a'),
           ('git_uncommitted_changes', asc._git('status', '--porcelain', '--', script,
                                                *[m.__file__ for m in mods]) or 'none'),
           ('python', sys.version.replace('\n', ' ')), ('platform', platform.platform()),
           ('machine', platform.node())]
    for pkg in ('numpy', 'pandas', 'scipy', 'matplotlib', 'statsmodels'):
        try:
            run.append((f'{pkg}_version', importlib.metadata.version(pkg)))
        except importlib.metadata.PackageNotFoundError:
            pass
    params = ([{'module': __name__, 'parameter': k, 'value': str(v)}
               for k, v in _module_settings().items()]
              + asc._module_parameters(asc) + asc._module_parameters(pc))
    with pd.ExcelWriter(os.path.join(snap, 'RunMetadata.xlsx'), engine='openpyxl') as w:
        pd.DataFrame(run, columns=['item', 'value']).to_excel(w, sheet_name='Run', index=False)
        pd.DataFrame(params).to_excel(w, sheet_name='Parameters', index=False)
    print(f'Run snapshot saved to {snap}')
    return snap


# ── Main ────────────────────────────────────────────────────────────────────

def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    save_run_snapshot()
    asc.IFR_EXCLUDE_RATEMAP_MISMATCH = EXCLUDE_RATEMAP_MISMATCH   # read by asc.merge_infield_rate

    print(f'Loading {INPUT_EXCEL} ...')
    full   = pd.read_excel(INPUT_EXCEL, sheet_name='Full')
    fields = pd.read_excel(INPUT_EXCEL, sheet_name='PlaceFields')

    if RUN_INFIELD_RATE:
        per_cell, _ = asc.run_infield_rate(full, fields, RESULTS_XLSX,
                                           place_cell_folder=PLACE_CELL_FOLDER)
    else:
        print(f'Loading PerCell of {RESULTS_XLSX} ...')
        per_cell = pd.read_excel(RESULTS_XLSX, sheet_name='PerCell')

    # Place-cell rows of 'Full' (arena / session type / animal / cell_id / SIR for
    # the point shade), with the within-field rate.
    df = asc.merge_infield_rate(asc.build_full_metrics_df(full), per_cell)
    if INCLUDE_PEAK_DWELL_CONTROL:
        # peak_fr_bin_dwell_s (dwell in the raw-map bin behind peak_fr), matched by session + unit.
        df = asc.add_peak_dwell_flag(df, load_peak_dwell_table())
    print('\nPlace-cell rows with a within-field rate, by arena and session type:')
    has = df[df[asc.INFIELD_RATE_COL].notna()]
    print(pd.crosstab(has['arena_type'], has['session_type'].fillna('unrecognized'), margins=True))

    all_tables = {}
    # 1. Session types within each arena
    for arena in asc.ARENA_TYPES:
        grp = asc.session_grouping(arena)
        sub = df[(df['arena_type'] == arena) & df['session_type'].isin(grp.order)]
        for k, t in run_rate_comparison(grp, sub, os.path.join(OUTPUT_DIR, 'SessionType', arena)).items():
            if len(t) and 'arena_type' not in t.columns:
                t.insert(0, 'arena_type', arena)
            all_tables[f'Ses{arena}_{k}'] = t
    # 2. Arena types
    for k, t in run_rate_comparison(asc.ARENA_GROUPING, df,
                                    os.path.join(OUTPUT_DIR, 'ArenaType')).items():
        all_tables[f'Arena_{k}'] = t
    # 3. Animal-controlled arena types
    all_tables.update(run_animal_controlled(df, os.path.join(OUTPUT_DIR, asc.ANIMAL_CONTROLLED_DIR)))
    # 4. Animal IDs
    animal_grp = asc.animal_id_grouping(df)
    if asc.CONTINUOUS_TEST == 'LMM':
        print('NOTE: with the animal as the compared group, the LMM\'s animal random intercept '
              'is confounded with the group effect.')
    for k, t in run_rate_comparison(animal_grp, df, os.path.join(OUTPUT_DIR, asc.ANIMAL_ID_DIR)).items():
        all_tables[f'Animal_{k}'] = t
    # 5. All place cells pooled (no tests)
    for k, t in run_rate_comparison(asc.ALL_CELLS_GROUPING, df,
                                    os.path.join(OUTPUT_DIR, asc.ALL_CELLS_DIR)).items():
        if 'Omnibus' not in k and 'PostHoc' not in k:   # one group: nothing tested
            all_tables[f'All_{k}'] = t

    with pd.ExcelWriter(STATS_XLSX, engine='openpyxl') as w:
        for sheet, tbl in all_tables.items():
            tbl.to_excel(w, sheet_name=sheet[:31], index=False)
    parts = []
    for sheet, tbl in all_tables.items():
        if sheet.endswith('_Repeats'):    # one row per subsample: workbook only
            continue
        if tbl is not None and len(tbl):
            t = tbl.copy()
            t.insert(0, 'table', sheet)
            parts.append(t)
    if parts:
        pd.concat(parts, ignore_index=True).to_csv(STATS_CSV, index=False, encoding='utf-8-sig')
    print(f'\nStatistics saved to {STATS_XLSX} and {STATS_CSV}')
    print(f'Continuous-metric test: '
          f'{"Kruskal-Wallis + Mann-Whitney U (Holm), independence assumed" if asc.CONTINUOUS_TEST == "KW" else "nested LMM"}')
    print(f'Done. Plots under {OUTPUT_DIR}')


if __name__ == '__main__':
    main()
