"""
Theta-positive time bins from the ACG theta-continuity script -- shared by
ThetaVsSpeed_v10_Ferret_Mobility.py and ThetaVsAcc_v2.py.

The ACG script (Figc_ACG_ScalingCorrected_v<N>_*.py) is imported as a module
and its process_ncs_for_acg labels every acg.EPOCH_SEC (1 s) epoch of a .ncs
file theta (ED_min reference sinusoid inside acg.ACG_FREQ_RANGE) or non-theta
('skipped_outofband'). Its code is used, not copied, so later edits to the ACG
analysis apply here. Epochs the ACG rejects before that test (short records,
clipping, MAD artifacts, no speed) have no label; callers keep their bins.

Time bins are anchored to the ACG epoch grid (acg_grid_bins): each epoch holds
EPOCH_SEC / binsize whole bins and no bin straddles two epochs, so a bin is
theta unless its epoch is labelled non-theta (theta_bin_flags).
"""

import importlib
import re
from pathlib import Path

import numpy as np


def import_acg_module(name=None, folder=None):
    """Import the ACG script as a module: `name`, or with None the
    Figc_ACG_ScalingCorrected_v<N>_*.py in `folder` (default: this file's
    folder; OldVers is not searched) with the highest N."""
    if name is None:
        folder = Path(folder) if folder is not None else Path(__file__).resolve().parent
        found = []
        for p in folder.glob('Figc_ACG_ScalingCorrected_v*.py'):
            m = re.match(r'Figc_ACG_ScalingCorrected_v(\d+)', p.stem)
            if m:
                found.append((int(m.group(1)), p.stem))
        if not found:
            raise ImportError(f'No Figc_ACG_ScalingCorrected_v<N>_*.py in {folder}')
        top = max(v for v, _s in found)
        latest = sorted(s for v, s in found if v == top)
        if len(latest) > 1:
            print(f'  Several ACG scripts with version v{top}: {latest} -- using {latest[-1]}; '
                  f'set ACG_MODULE to choose')
        name = latest[-1]
    module = importlib.import_module(name)
    print(f'Theta labels from ACG module: {name}')
    return module


def in_intervals(t, t0, t1):
    """True where time `t` lies in any [t0[i], t1[i]) interval (`t0` sorted,
    intervals not overlapping)."""
    t = np.asarray(t, dtype=np.float64)
    out = np.zeros(len(t), dtype=bool)
    if len(t0) == 0:
        return out
    i = np.searchsorted(t0, t, side='right') - 1
    ok = i >= 0
    out[ok] = t[ok] < t1[i[ok]]
    return out


def acg_nontheta_epochs(acg, fpath):
    """Start/end times (UNIX s) of the epochs the ACG module `acg` labels
    non-theta in `fpath` (acg.process_ncs_for_acg, 'skipped_outofband'), plus a
    dict of per-file label counts. If the ACG finds no epoch to label (it
    raises a ValueError, e.g. every epoch rejected), nothing is labelled
    non-theta."""
    try:
        res = acg.process_ncs_for_acg(fpath)
    except ValueError as e:
        print(f'    ACG: no labelled epochs ({e}) -- no bin removed as non-theta')
        return np.empty(0), np.empty(0), {'acg_note': str(e), 'n_acg_epochs_labelled': 0,
                                          'n_acg_theta': 0, 'n_acg_nontheta': 0}
    labelled = res[~res['skipped'] | res['skipped_outofband']]
    non = res[res['skipped_outofband']].sort_values('epoch_start_us')
    t0 = non['epoch_start_us'].to_numpy(dtype=np.float64) / 1e6
    info = {'acg_note': '',
            'n_acg_epochs_labelled': len(labelled),
            'n_acg_theta': int((~labelled['skipped']).sum()),
            'n_acg_nontheta': len(non)}
    return t0, t0 + acg.EPOCH_SEC, info


def acg_grid_bins(acg, lfp_start_s, t_min, t_max, binsize):
    """Bin edges anchored to the ACG epoch grid (epochs start at the trace's
    first sample, lfp_start_s, every acg.EPOCH_SEC), covering [t_min, t_max]:
    each epoch holds EPOCH_SEC / binsize whole bins."""
    per_epoch = acg.EPOCH_SEC / binsize
    if abs(per_epoch - round(per_epoch)) > 1e-9:
        raise ValueError(f'The ACG epoch length EPOCH_SEC ({acg.EPOCH_SEC:g} s) must be a whole '
                         f'multiple of the time-bin size ({binsize:g} s)')
    k0 = np.ceil((t_min - lfp_start_s) / binsize - 1e-6)
    k1 = np.ceil((t_max - lfp_start_s) / binsize - 1e-6)
    return lfp_start_s + np.arange(k0, k1 + 1) * binsize


def theta_bin_flags(lfp_ts, nt_t0, nt_t1, bin_start, bin_stop, bin_centre):
    """Per time bin [bin_start, bin_stop] (inclusive edges, as bin_data):
    (NonThetaFrac = fraction of its `lfp_ts` samples inside a non-theta epoch
    [nt_t0, nt_t1); Theta = its centre is not in a non-theta epoch). On the
    ACG grid no bin straddles two epochs, so NonThetaFrac is 0 or 1 but for
    a shared edge sample -- a check on the alignment."""
    lfp_ts = np.asarray(lfp_ts, dtype=np.float64)
    sample_non = in_intervals(lfp_ts, nt_t0, nt_t1)
    cum = np.concatenate(([0], np.cumsum(sample_non, dtype=np.int64)))
    lo = np.searchsorted(lfp_ts, np.asarray(bin_start, dtype=np.float64), side='left')
    hi = np.searchsorted(lfp_ts, np.asarray(bin_stop, dtype=np.float64), side='right')
    frac = (cum[hi] - cum[lo]) / np.maximum(hi - lo, 1)
    theta = ~in_intervals(bin_centre, nt_t0, nt_t1)
    pct_time_nontheta = 100 * sample_non.mean() if len(lfp_ts) else np.nan
    return frac, theta, pct_time_nontheta
