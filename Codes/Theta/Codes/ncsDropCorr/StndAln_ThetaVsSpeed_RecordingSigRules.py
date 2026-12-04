"""
STANDALONE (temporary -- fold into ThetaVsSpeed_v9_Ferret_Mobility.py later).

Redraws the speed-modulation proportion figures of
ThetaVsSpeed_v9_Ferret_Mobility.py under two stricter rules for calling a
recording (recording folder = one session, 1-3 analysed .ncs files) speed-modulated:

  * Majority  -- more than 50% of its fitted files significant
                 (1/1, 2/2, 2/3 or 3/3 files)
  * AllFiles  -- every fitted file significant

The full script uses 'any' (>= 1 fitted file significant). Everything else is
the same as in the full script:
  * the file test: per-file OLS slope (Dunn Fig. 3 fits) p < 0.05 / k,
    where k = the number of fitted files in the recording (Bonferroni as now)
  * the denominator of the rule is k: files that could not be fitted
    (< 3 speed bins) are ignored
  * the sign is the sign of the mean slope of the recording's fitted files
  * the % denominator is every analysed recording (not-fitted recordings included)
With k = 2, '> 50%' already means both files, so Majority and AllFiles differ
only for recordings with 3 fitted files (2 of 3 vs 3 of 3).

It also draws the same figures with the FILE as the unit instead of the
recording (folder PerFile, REC_SIG_RULE = 'file'): every analysed .ncs file is
counted on its own, significant if its slope p < 0.05 / k (the same Bonferroni
file test, k = fitted files of its recording), with the sign of its own slope.
Denominator = every analysed file (not-fitted files included); the chi-square
tests treat files as independent although files of one recording share the
running-speed trace.

Reads the per-time-bin rows saved by the last full run
(ThetaVsSpeed_Mobility_out.parquet), so no .ncs file is re-read. Output, one
folder per rule under OUTPUT_DIR/RecordingSigRule/<Majority|AllFiles>/:
  IndividualCorrel_PercentPositive.png     5 slope classes, all + by animal
  IndividualCorrel_BothSignificant.png/.xlsx
  IndividualCorrel_per_file.xlsx           per-recording / per-file rows, counts
  Comparisons/<level>/SpeedModulated_Proportion.png
                     /IndividualCorrel_PercentPositive.png
                     /IndividualCorrel_BothSignificant.png   (+ chi-square tests)
  Comparisons/ThetaVsSpeed_Comparison_PropStats.xlsx
the same in OUTPUT_DIR/RecordingSigRule/PerFile/ (counts of files; its
IndividualCorrel_per_file.xlsx has one row per file and measure),
and OUTPUT_DIR/RecordingSigRule/RecordingSigRule_Summary.xlsx: number of
significant recordings under all three rules ('any' included) and of
significant files, overall and by the number of fitted files of the recording.

All logic lives in ThetaVsSpeed_v9_Ferret_Mobility.py (imported; its pipeline
is behind __main__); this script only switches tvs.REC_SIG_RULE.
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

import ThetaVsSpeed_v9_Ferret_Mobility as tvs   # noqa: E402

# rule (tvs.REC_SIG_RULES key) -> output folder name
RULES = {'majority': 'Majority', 'all': 'AllFiles'}
FILE_UNIT_FOLDER = 'PerFile'      # unit = file (REC_SIG_RULE 'file')
# None: OUTPUT_DIR/RecordingSigRule; set a path to write elsewhere.
OUT_ROOT = None


def load_rows():
    parquet = Path(tvs.OUTPUT_PARQUET)
    if not parquet.is_file():
        raise FileNotFoundError(f'{parquet} not found -- run ThetaVsSpeed_v9_Ferret_Mobility.py in full first.')
    df = pd.read_parquet(parquet)
    needed = {"Session", "Recording", "Animal", "Mobile", "Speed",
              "Frequency", "Power", "PowerdB"}
    missing = needed - set(df.columns)
    if missing:
        raise ValueError(f'{parquet.name} lacks columns {sorted(missing)} -- '
                         f're-run ThetaVsSpeed_v9_Ferret_Mobility.py in full.')
    print(f'Loaded {len(df)} time bins, {df["Session"].nunique()} files, '
          f'{df["Recording"].nunique()} recordings from {parquet}')
    return df


def recordings_for_rule(per_file, rule):
    """classify_recordings of every INDIV_MEASURES measure under `rule`
    (one row per recording and measure, as individual_fit_classes' cls_long)."""
    return pd.concat([tvs.classify_recordings(per_file[col], rule).assign(Measure=col)
                      for col, _t, _y in tvs.INDIV_MEASURES], ignore_index=True)


def comparison_proportions(cls_long, meta, out_dir):
    """The proportion figures + tests of run_arena_session_comparisons
    (_cmp_modulation) at every comparison level, without the mixed-model and
    slope figures (those do not depend on the rule)."""
    recs = tvs.both_significant_table(cls_long).merge(
        meta[["Recording", "ArenaType", "SessionType"]].drop_duplicates("Recording"),
        on="Recording", how="left")
    tables = {}
    for level, level_dir, comps in tvs.build_comparison_levels(meta, out_dir):
        print(f'\n{level}: ' + ' | '.join(
            f'{c.title}: ' + ', '.join(f'{tvs._group_label(g)} ({len(c.sessions(g))} files)' for g in c.order)
            for c in comps))
        tvs._cmp_modulation(comps, recs, level_dir, tables)
    xlsx = Path(out_dir) / 'ThetaVsSpeed_Comparison_PropStats.xlsx'
    with pd.ExcelWriter(xlsx) as xw:
        for sheet, t in tables.items():
            t.to_excel(xw, sheet_name=sheet[:31], index=False)
    print(f'Comparison proportion statistics -> {xlsx}')


def save_file_level_tables(cls_f, out_path):
    """File-level rows (file_level_classes) and class counts -> `out_path`."""
    cats = [c for c, _ in tvs.CORREL_CATEGORIES]
    with pd.ExcelWriter(out_path) as xw:
        cls_f.to_excel(xw, sheet_name="per_file", index=False)
        for name, keys in (("counts_all_files", ["Measure"]), ("counts_by_animal", ["Measure", "Animal"])):
            t = (cls_f.groupby(keys)["Category"].value_counts().unstack(fill_value=0)
                      .reindex(columns=cats, fill_value=0))
            t["n_files"] = t[cats].sum(axis=1)
            t["pct_slope_positive"] = 100 * (t["Positive, significant"] + t["Positive, n.s."]) / t["n_files"]
            t["pct_sig_positive"] = 100 * t["Positive, significant"] / t["n_files"]
            t["pct_sig_negative"] = 100 * t["Negative, significant"] / t["n_files"]
            t.reset_index().to_excel(xw, sheet_name=name, index=False)
            if name == "counts_all_files":
                print(t.to_string())


def rule_summary(by_rule):
    """`by_rule`: {rule: cls_long}. Significant units (recordings; files for the
    'file' rule) per rule and measure, overall and by the number of fitted files
    of the recording; plus 'significant for both'."""
    rows, rows_k = [], []
    for rule, cls in by_rule.items():
        k_col = "k_files" if rule == 'file' else "n_files_fitted"
        for col, title, _y in tvs.INDIV_MEASURES:
            sub = cls[cls["Measure"] == col]
            for k, g in [('all', sub)] + list(sub.groupby(k_col)):
                c = g["Category"].value_counts()
                r = {'rule': rule, 'rule_text': tvs.rec_sig_text(rule), 'unit': tvs.unit_name(False, rule),
                     'measure': col, 'n_files_fitted_in_recording': k, 'n_units': len(g),
                     'n_significant': int(g["significant"].sum()),
                     'n_sig_positive': int(c.get("Positive, significant", 0)),
                     'n_sig_negative': int(c.get("Negative, significant", 0)),
                     'n_not_fitted': int(c.get("Not fitted", 0))}
                r['pct_significant'] = 100 * r['n_significant'] / r['n_units'] if len(g) else float('nan')
                (rows if k == 'all' else rows_k).append(r)
        both = tvs.both_significant_table(cls)
        rows.append({'rule': rule, 'rule_text': tvs.rec_sig_text(rule), 'unit': tvs.unit_name(False, rule),
                     'measure': 'Both', 'n_files_fitted_in_recording': 'all', 'n_units': len(both),
                     'n_significant': int(both["BothSignificant"].sum()),
                     'pct_significant': 100 * both["BothSignificant"].mean()})
    return pd.DataFrame(rows), pd.DataFrame(rows_k)


def main(out_root=OUT_ROOT):
    out_root = Path(out_root) if out_root is not None else Path(tvs.OUTPUT_DIR) / 'RecordingSigRule'
    out_root.mkdir(parents=True, exist_ok=True)
    df = load_rows()
    meta = tvs.session_table(df)

    # per-file fits and Bonferroni tests: the same for every rule, computed once
    _cls, files_long, per_file, *_ = tvs.individual_fit_classes(df)

    by_rule = {'any': recordings_for_rule(per_file, 'any')}
    default_rule = tvs.REC_SIG_RULE
    try:
        for rule, folder in RULES.items():
            tvs.REC_SIG_RULE = rule        # read by the figure texts
            out_dir = out_root / folder
            out_dir.mkdir(parents=True, exist_ok=True)
            print(f'\n{"=" * 70}\nRule {rule!r}: recording significant if '
                  f'{tvs.rec_sig_text(rule)} significant -> {out_dir}\n{"=" * 70}')
            cls_long = recordings_for_rule(per_file, rule)
            by_rule[rule] = cls_long
            tvs.plot_percent_positive(cls_long, out_dir / "IndividualCorrel_PercentPositive.png")
            tvs.save_both_significant(cls_long, out_dir)
            tvs.save_individual_correl_tables(cls_long, files_long, out_dir / "IndividualCorrel_per_file.xlsx")
            comparison_proportions(cls_long, meta, out_dir / 'Comparisons')

        # unit = file: each file its own row (Recording = file id, Folder = its recording)
        tvs.REC_SIG_RULE = 'file'
        out_dir = out_root / FILE_UNIT_FOLDER
        out_dir.mkdir(parents=True, exist_ok=True)
        print(f'\n{"=" * 70}\nUnit = file: {tvs.sig_definition()} -> {out_dir}\n{"=" * 70}')
        cls_f = tvs.file_level_classes(files_long)
        by_rule['file'] = cls_f
        tvs.plot_percent_positive(cls_f, out_dir / "IndividualCorrel_PercentPositive.png")
        tvs.save_both_significant(cls_f, out_dir)
        save_file_level_tables(cls_f, out_dir / "IndividualCorrel_per_file.xlsx")
        meta_f = meta.assign(Folder=meta["Recording"], Recording=meta["Session"])
        comparison_proportions(cls_f, meta_f, out_dir / 'Comparisons')
    finally:
        tvs.REC_SIG_RULE = default_rule

    summary, summary_k = rule_summary(by_rule)
    xlsx = out_root / 'RecordingSigRule_Summary.xlsx'
    with pd.ExcelWriter(xlsx) as xw:
        summary.to_excel(xw, sheet_name='summary', index=False)
        summary_k.to_excel(xw, sheet_name='by_n_files_fitted', index=False)
    print('\n' + summary.to_string(index=False))
    print(f'\nDone -> {out_root}')


if __name__ == "__main__":
    main()
