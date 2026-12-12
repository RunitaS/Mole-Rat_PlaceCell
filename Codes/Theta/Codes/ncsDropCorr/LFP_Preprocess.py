"""
Basic preprocessing of the LFP (.ncs) files, done once and saved next to each
file, so the LFP analysis scripts of this folder do not repeat it on every run.

Run this script to preprocess the 219 files of NCS_FILE_LIST_CSV (copied .ncs
files left out, see Make_NcsFileList.py). The analysis scripts read the saved
copies with load_preprocessed(); a script that finds no copy, or an out-of-date
one, makes it itself and saves it, so this script only has to be run to do all
files in one go (e.g. after new recordings).

Steps, per .ncs file
--------------------
1. Missing samples (ncs_repair.repair_arrays): every valid sample of a
   512-sample record is placed on a uniform 32 kHz grid at
       round(record time x 32 kHz) + its position in the record,
   record time = the record's timestamp minus the file's first timestamp; only
   the record's valid samples are placed. Values are converted to uV
   (ADC count x ADBitVolts x 1e6, ADBitVolts from the file's own header). Empty
   grid positions are linearly interpolated. A file with a gap longer than
   MAX_GAP_S (1 s) is excluded: an "excluded" copy is saved with the reason,
   and the analysis scripts SKIP the file as before.
2. DC saturation: the clipping level is the header's -InputRange (1000 or
   1500 uV). A raw 32 kHz sample is clipped if
       |value| >= InputRange - 1.5 x (one ADC step = ADBitVolts),
   SATURATION_TOL_STEPS = 1.5. Every raw sample with |value| >= PEAK_KEEP_FRAC
   (90 %) of the int16 full scale is stored (index + value), so the clipped
   samples can be found again exactly, at 32 kHz, with any rule at or above that
   level: saturated_native() gives the clipping rule above (as in the ThetaVsSpeed,
   ThetaVsAcc and ACG scripts), native_indices_at_or_above() the spectrogram's
   99 %-of-int16 rule. near_clip is the 1 kHz mask of the clipped samples widened
   by SATURATION_MARGIN_S (0.2 s) on both sides. The trace itself is not cut, so
   its time grid stays intact: each script leaves out the time bins / epochs that
   touch these samples, as it did before.
3. Downsampling to FS_OUT (1 kHz): scipy.signal.resample_poly (polyphase,
   anti-aliasing FIR).
4. Line noise: zero-phase second-order IIR notch (scipy iirnotch + filtfilt) at
   LINE_HARMONICS (50, 100, 150, 200 Hz), quality factor NOTCH_Q = 30.
The PSD-level line-noise interpolation (+/-2 Hz around each harmonic replaced by
a straight line in log-log space) acts on a spectrum, not on the time series, so
it stays in the PSD / FOOOF scripts (APPLY_SPECTRAL_INTERP).

Saved file
----------
<.ncs name without .ncs>_LFPpre_<FS_OUT>Hz.npz, in the .ncs file's own folder.
It holds the 1 kHz notched trace (uV, float64), the stored raw samples, the
near_clip mask, the record timestamps / valid-sample counts, the header values
and a JSON 'meta' entry with the settings it was made with and the .ncs file's
size and modification time. load_preprocessed() remakes the file when any of
them differs (CACHE_VERSION too), so a change of setting or of the raw file is
never read from an old copy.

Results are identical to loading the .ncs directly: the same functions, with
the same settings, run in the same order as in the analysis scripts.
"""

import io
import json
import os
import re
import sys
import time
import datetime

import numpy as np
from scipy import signal

NCS_REPAIR_DIR = r'C:\Runita\NMR\Mole-Rat_PlaceCell\Codes\Theta\Codes\ncsDropCorr'
if NCS_REPAIR_DIR not in sys.path:
    sys.path.insert(0, NCS_REPAIR_DIR)
from ncs_repair import (open_ncs, repair_arrays, record_lengths, find_runs,
                        MAX_GAP_S, NATIVE_FS)


# %% ==================== Settings ================================================

# Bump when the saved content or its computation changes: every saved copy is remade.
CACHE_VERSION = 1

# Files to preprocess when this script is run (the analysis file list).
ROOT_DIR = r'X:\NMR_group_data\Runita\Analysis\Thesis\Corr_Data_SpkQltyFilt\SpikeQualityFilt\SpikeQualityFilt_v1_PlaceCellData\PC_True_SiSkaggsAdptBin_Final'
NCS_FILE_LIST_CSV = os.path.join(ROOT_DIR, 'NcsFileList', 'Ncs_files_to_analyse.csv')
# Per-file log of a run of this script (.xlsx)
LOG_DIR = os.path.join(ROOT_DIR, 'Results', 'LFP_Preprocess')
# True: remake every file even if its saved copy is up to date.
REBUILD = False

# Defaults of load_preprocessed (the analysis scripts pass their own values).
FS_OUT = 1000                                   # Hz, after downsampling
LINE_HARMONICS = [50.0, 100.0, 150.0, 200.0]    # Hz, notch frequencies (< FS_OUT / 2)
NOTCH_Q = 30.0                                  # notch quality factor

# Saturation
SATURATION_TOL_STEPS = 1.5   # ADC steps below +/-InputRange that still count as clipped
SATURATION_MARGIN_S = 0.2    # s, near_clip widening on both sides of each clipped run
PEAK_KEEP_FRAC = 0.9         # raw samples at or above this fraction of the int16 full
                             # scale are stored (every saturation rule must lie above)

# Only for files whose header has no -ADBitVolts (simulated files); as in the
# PSD / FOOOF / ACG scripts.
ADBITVOLTS_NO_HEADER = 0.000003051757812500000169

INT16_MAX = np.iinfo(np.int16).max


# %% ==================== Header ==================================================

def _header_text(fpath):
    with open(fpath, 'rb') as f:
        return f.read(16 * 1024).decode('latin-1')


def read_ncs_adbitvolts(fpath):
    """(V per ADC count from the header's -ADBitVolts, True), or
    (ADBITVOLTS_NO_HEADER, False) if the header has none."""
    m = re.search(r'-ADBitVolts\s+(\S+)', _header_text(fpath))
    return (float(m.group(1)), True) if m else (ADBITVOLTS_NO_HEADER, False)


def read_ncs_input_range(fpath):
    """Amplifier input range (uV) from the header's -InputRange (the clipping
    level); None if absent (simulated files)."""
    m = re.search(r'^-InputRange[ \t]+(\S+)', _header_text(fpath), flags=re.MULTILINE)
    return float(m.group(1)) if m else None


# %% ==================== Signal steps ============================================

def notch_filter(x, fs_hz, freqs, Q=NOTCH_Q):
    """Zero-phase IIR notch at each frequency in `freqs` (skips freqs >= Nyquist);
    the same function as in the analysis scripts."""
    y = np.asarray(x, dtype=np.float64)
    nyq = fs_hz / 2.0
    for f0 in freqs:
        if f0 <= 0 or f0 >= nyq:
            continue
        b, a = signal.iirnotch(f0, Q, fs_hz)
        y = signal.filtfilt(b, a, y)
    return y


def widen_to_mask(sat_native, n_out, fs_out, margin_s, fs_native=NATIVE_FS):
    """Native-rate clipped-sample mask -> mask of the first `n_out` samples of the
    fs_out trace (a sample is clipped if any native sample it covers is), each
    clipped run widened by `margin_s` on both sides (as near_clip_mask of the
    ThetaVsSpeed scripts)."""
    step = int(round(fs_native / fs_out))
    n_full = -(-len(sat_native) // step) * step
    padded = np.zeros(n_full, dtype=bool)
    padded[:len(sat_native)] = sat_native
    sat = padded.reshape(-1, step).any(axis=1)
    sat = np.pad(sat, (0, max(0, n_out - len(sat))))[:n_out]

    starts, lengths = find_runs(sat)
    margin = int(round(margin_s * fs_out))
    edges = np.zeros(n_out + 1, dtype=np.int64)
    np.add.at(edges, np.clip(starts - margin, 0, n_out), 1)
    np.add.at(edges, np.clip(starts + lengths + margin, 0, n_out), -1)
    return np.cumsum(edges[:-1]) > 0


# %% ==================== The preprocessed file ===================================

class PreprocessedLFP:
    """One .ncs file's preprocessed copy.

    Attributes
    ----------
    lfp            : ndarray float64  repaired, resampled (fs) and notched trace, uV;
                     sample i is at start_us + i * 1e6 / fs
    fs             : int      sampling rate of `lfp` (Hz)
    start_us       : int      UNIX timestamp (us) of the first sample (tracking clock)
    ad_bit_volts   : float    V per ADC count used (header, or ADBITVOLTS_NO_HEADER)
    adbitvolts_from_header : bool
    input_range_uv : float or None   clipping level from the header
    n_native       : int      length of the repaired 32 kHz trace
    peak_idx, peak_uv : ndarray  32 kHz index and value (uV) of every raw sample with
                     |value| >= peak_floor_uv (PEAK_KEEP_FRAC of the int16 full scale)
    near_clip      : ndarray bool  per `lfp` sample: clipped (SATURATION_TOL_STEPS rule)
                     or within SATURATION_MARGIN_S of a clipped sample
    rec_timestamp, rec_nvalid : ndarray  per .ncs record: timestamp (us) and valid
                     samples (ncs_repair.record_lengths)
    meta           : dict     settings, source file size / mtime, counts
    from_cache     : bool     True if read from the saved file, False if just made
    """

    def __init__(self, fpath, arrays, meta, from_cache):
        self.fpath = os.path.abspath(fpath)
        self.meta = meta
        self.from_cache = from_cache
        self.lfp = arrays['lfp']
        self.peak_idx = arrays['peak_idx']
        self.peak_uv = arrays['peak_uv']
        self.near_clip = arrays['near_clip']
        self.rec_timestamp = arrays['rec_timestamp']
        self.rec_nvalid = arrays['rec_nvalid']
        self.fs = int(meta['fs_out'])
        self.start_us = int(meta['start_us'])
        self.ad_bit_volts = float(meta['ad_bit_volts'])
        self.adbitvolts_from_header = bool(meta['adbitvolts_from_header'])
        self.input_range_uv = meta['input_range_uv']
        self.n_native = int(meta['n_native'])
        self.peak_floor_uv = float(meta['peak_floor_uv'])

    def native_indices_at_or_above(self, thresh_uv):
        """32 kHz indices of the raw samples with |value| >= thresh_uv (sorted),
        i.e. np.flatnonzero(np.abs(raw_uv) >= thresh_uv) of the repaired trace."""
        if thresh_uv < self.peak_floor_uv:
            raise ValueError(f'{thresh_uv:g} uV is below the stored level {self.peak_floor_uv:g} uV '
                             f'(PEAK_KEEP_FRAC); lower PEAK_KEEP_FRAC and remake the file')
        return self.peak_idx[np.abs(self.peak_uv) >= thresh_uv]

    def saturated_native(self, tol_steps=SATURATION_TOL_STEPS):
        """32 kHz clipped-sample mask: |value| >= InputRange - tol_steps ADC steps
        (= saturated_samples(raw_uv, ...) of the analysis scripts). All False if
        the header has no InputRange."""
        mask = np.zeros(self.n_native, dtype=bool)
        if self.input_range_uv is None:
            return mask
        rail_uv = self.input_range_uv - tol_steps * self.ad_bit_volts * 1e6
        mask[self.native_indices_at_or_above(rail_uv)] = True
        return mask

    def record_starts(self, fs_native=NATIVE_FS):
        """32 kHz index of each record's first sample, from its timestamp (as
        load_ncs of the ACG script)."""
        return np.round((self.rec_timestamp - self.start_us) * fs_native / 1e6).astype(np.int64)


def cache_path(fpath, fs_out=FS_OUT):
    """Path of the preprocessed copy of `fpath` (same folder)."""
    stem = os.path.splitext(os.path.abspath(fpath))[0]
    return f'{stem}_LFPpre_{int(fs_out)}Hz.npz'


def _settings(fs_out, line_harmonics, notch_q):
    return {'version': CACHE_VERSION, 'fs_out': int(fs_out),
            'line_harmonics': [float(h) for h in line_harmonics], 'notch_q': float(notch_q),
            'max_gap_s': float(MAX_GAP_S), 'peak_keep_frac': float(PEAK_KEEP_FRAC),
            'saturation_tol_steps': float(SATURATION_TOL_STEPS),
            'saturation_margin_s': float(SATURATION_MARGIN_S)}


def _source_stamp(fpath):
    st = os.stat(fpath)
    return {'source_size': int(st.st_size), 'source_mtime_ns': int(st.st_mtime_ns)}


def build(fpath, fs_out=FS_OUT, line_harmonics=LINE_HARMONICS, notch_q=NOTCH_Q):
    """Preprocess one .ncs file (steps 1-4 of the module header).

    Returns (arrays dict, meta dict). An excluded file (gap > MAX_GAP_S) gives
    empty arrays and meta['excluded'] = True with meta['reason']."""
    meta = {**_settings(fs_out, line_harmonics, notch_q), **_source_stamp(fpath),
            'source_file': os.path.abspath(fpath),
            'created': datetime.datetime.now().isoformat(timespec='seconds')}
    ad_bit_volts, from_header = read_ncs_adbitvolts(fpath)
    input_range_uv = read_ncs_input_range(fpath)
    meta.update(ad_bit_volts=ad_bit_volts, adbitvolts_from_header=from_header,
                input_range_uv=input_range_uv)

    # 1. missing samples: timestamp-anchored 32 kHz grid, gaps interpolated
    data = open_ncs(fpath)
    out = repair_arrays(data['timestamp'], data['n_valid'], data['samples'], max_gap_s=MAX_GAP_S)
    rec_timestamp = np.asarray(data['timestamp'], dtype=np.int64)
    rec_nvalid = record_lengths(data['n_valid'])
    meta.update(start_us=int(out['start_timestamp']), n_records=len(rec_timestamp),
                n_short_records=int((rec_nvalid < 512).sum()),
                n_interpolated_samples=int(out['interpolated'].sum()),
                n_gaps=int(len(out['gap_starts'])),
                longest_gap_s=float(out['gap_lengths'].max() / NATIVE_FS) if len(out['gap_lengths']) else 0.0)
    if out['unfilled'].any():
        meta.update(excluded=True, reason=f'gap longer than {MAX_GAP_S} s in the record timestamps.')
        empty = {'lfp': np.zeros(0), 'peak_idx': np.zeros(0, np.int64), 'peak_uv': np.zeros(0),
                 'near_clip': np.zeros(0, bool), 'rec_timestamp': rec_timestamp, 'rec_nvalid': rec_nvalid}
        return empty, meta
    raw_uv = out['lfp'] * ad_bit_volts * 1e6
    del out

    # 2. saturation: raw samples near the ADC limit, found before any filtering
    peak_floor_uv = PEAK_KEEP_FRAC * INT16_MAX * ad_bit_volts * 1e6
    peak_idx = np.flatnonzero(np.abs(raw_uv) >= peak_floor_uv)
    peak_uv = raw_uv[peak_idx]
    meta.update(n_native=len(raw_uv), peak_floor_uv=peak_floor_uv, n_peak_samples=len(peak_idx))

    # 3. downsampling, 4. notch
    lfp = signal.resample_poly(raw_uv, int(fs_out), int(NATIVE_FS))
    del raw_uv
    lfp = notch_filter(lfp, fs_out, line_harmonics, notch_q)

    arrays = {'lfp': lfp, 'peak_idx': peak_idx, 'peak_uv': peak_uv,
              'rec_timestamp': rec_timestamp, 'rec_nvalid': rec_nvalid,
              'near_clip': np.zeros(len(lfp), bool)}
    pre = PreprocessedLFP(fpath, arrays, {**meta, 'excluded': False}, from_cache=False)
    sat = pre.saturated_native()
    arrays['near_clip'] = widen_to_mask(sat, len(lfp), fs_out, SATURATION_MARGIN_S)
    starts, _lengths = find_runs(sat)
    meta.update(excluded=False, reason='',
                n_clipped_samples=int(sat.sum()), n_clipped_runs=int(len(starts)),
                pct_samples_clipped=100 * float(sat.mean()) if len(sat) else 0.0,
                pct_time_near_clip=100 * float(arrays['near_clip'].mean()) if len(lfp) else 0.0,
                duration_s=len(lfp) / fs_out)
    return arrays, meta


def save(path, arrays, meta):
    """Write the .npz atomically (temporary file, then rename)."""
    tmp = path + '.tmp'
    with open(tmp, 'wb') as f:
        np.savez(f, meta=np.array(json.dumps(meta)), **arrays)
    os.replace(tmp, path)


def _read(path):
    with np.load(path, allow_pickle=False) as z:
        meta = json.loads(str(z['meta']))
        arrays = {k: z[k] for k in z.files if k != 'meta'}
    return arrays, meta


def _is_current(meta, fpath, settings):
    return (all(meta.get(k) == v for k, v in settings.items())
            and all(meta.get(k) == v for k, v in _source_stamp(fpath).items()))


def load_preprocessed(fpath, fs_out=FS_OUT, line_harmonics=LINE_HARMONICS, notch_q=NOTCH_Q,
                      rebuild=False, save_copy=True, verbose=True):
    """The preprocessed copy of `fpath` (PreprocessedLFP), for the analysis scripts.

    Read from cache_path(fpath, fs_out) if it was made with these settings from
    the current .ncs file; otherwise made now (build) and saved there (unless
    save_copy is False; a folder that cannot be written only prints a warning).

    Raises ValueError for an excluded file (gap > MAX_GAP_S), as
    ncs_repair.load_repaired_uv does, so the scripts SKIP it as before."""
    path = cache_path(fpath, fs_out)
    settings = _settings(fs_out, line_harmonics, notch_q)
    arrays = meta = None
    from_cache = False
    if not rebuild and os.path.isfile(path):
        try:
            arrays, meta = _read(path)
            from_cache = _is_current(meta, fpath, settings)
        except Exception as e:   # unreadable / partial file: remake it
            if verbose:
                print(f'    preprocessed copy unreadable ({e}) -- remaking it')
    if not from_cache:
        if verbose:
            print(f'    preprocessing {os.path.basename(fpath)} -> {os.path.basename(path)}')
        arrays, meta = build(fpath, fs_out, line_harmonics, notch_q)
        if save_copy:
            try:
                save(path, arrays, meta)
            except OSError as e:
                print(f'    WARNING: could not save {path} ({e}); continuing without it')
    if meta['excluded']:
        raise ValueError(meta['reason'])
    return PreprocessedLFP(fpath, arrays, meta, from_cache)


# %% ==================== Run: preprocess every listed file ======================

if __name__ == '__main__':
    import pandas as pd
    from NcsFileList_Utils import listed_ncs_files

    ncs_files = listed_ncs_files(NCS_FILE_LIST_CSV, under=ROOT_DIR)
    print(f'Preprocessing {len(ncs_files)} files (REBUILD = {REBUILD})')
    rows = []
    t_all = time.time()
    for i, fpath in enumerate(ncs_files, start=1):
        rel = os.path.relpath(fpath, ROOT_DIR)
        t0 = time.time()
        row = {'file': rel, 'preprocessed_copy': os.path.basename(cache_path(fpath))}
        try:
            pre = load_preprocessed(fpath, rebuild=REBUILD, verbose=False)
            status = 'up to date' if pre.from_cache else 'made'
            meta = pre.meta
        except ValueError as e:
            status, meta = 'excluded', {}
            if os.path.isfile(cache_path(fpath)):
                meta = _read(cache_path(fpath))[1]
            row['reason'] = str(e)
        except Exception as e:
            status, meta = 'error', {}
            row['reason'] = f'{type(e).__name__}: {e}'
        row.update(status=status, seconds=round(time.time() - t0, 1))
        for k in ('duration_s', 'input_range_uv', 'ad_bit_volts', 'n_short_records', 'n_gaps',
                  'n_interpolated_samples', 'longest_gap_s', 'n_clipped_samples', 'n_clipped_runs',
                  'pct_samples_clipped', 'pct_time_near_clip', 'created'):
            row[k] = meta.get(k)
        rows.append(row)
        print(f'  [{i}/{len(ncs_files)}] {status:10s} {row["seconds"]:6.1f} s  {rel}'
              + (f'  -- {row["reason"]}' if row.get('reason') else ''))

    log = pd.DataFrame(rows)
    os.makedirs(LOG_DIR, exist_ok=True)
    log_path = os.path.join(LOG_DIR, 'LFP_Preprocess_log.xlsx')
    log.to_excel(log_path, index=False)
    print(f'\n{log["status"].value_counts().to_dict()} in {(time.time() - t_all) / 60:.1f} min'
          f' -> {log_path}')
