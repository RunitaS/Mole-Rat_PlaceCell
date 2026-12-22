"""Table of the cue conditions (session types) of each arena and the share of that
arena's sessions recorded in each, overall and per animal.

The sessions are the ones drawn by SessionSequence_Schematic_v1 (read from the
folder names in its DATA_ROOT; the sequence itself is not used). For the Linear
track an extra row gives the sessions recorded on zero-field days (second half at
zero field); these sessions are also counted in their angle row, so that row is not
part of the 100 %.

Outputs, in SessionSequence_Schematic_v1.OUTPUT_DIR:
    SessionCue_Percentages.csv
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import SessionSequence_Schematic_v1 as ss  # noqa: E402
v = ss.v

ZERO_ROW = 'Zero field (2nd half)'


def cue_table(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for arena in v.ARENA_TYPES:
        sub = df[df['arena'] == arena]
        if sub.empty:
            continue
        animals = [a for a in ss.ANIMAL_ORDER if (sub['animal'] == a).any()]
        n_arena = len(sub)
        cues = [(v._label(t), sub['session_type'] == t)
                for t in v.ARENA_SESSION_TYPES[arena] if (sub['session_type'] == t).any()]
        if arena in ss.ZERO_FIELD_ARENAS and sub['zero_day'].any():
            cues.append((ZERO_ROW, sub['zero_day'].astype(bool)))
        for cue, mask in cues:
            row = {'arena': ss.ARENA_TITLES[arena], 'cue': cue,
                   'n_sessions': int(mask.sum()), 'n_arena': n_arena,
                   'pct_of_arena': round(100 * mask.sum() / n_arena, 1),
                   'animals': ', '.join(animals)}
            for a in ss.ANIMAL_ORDER:
                n_a = int((sub['animal'] == a).sum())
                k = int((mask & (sub['animal'] == a)).sum())
                row[f'{a}_n'] = k if n_a else None
                row[f'{a}_pct'] = round(100 * k / n_a, 1) if n_a else None
            rows.append(row)
    return pd.DataFrame(rows)


def main():
    df = ss.collect_sessions(ss.DATA_ROOT)
    df = ss.add_zero_field(df, ss.DATA_ROOT)
    tab = cue_table(df)
    out = os.path.join(ss.OUTPUT_DIR, 'SessionCue_Percentages.csv')
    os.makedirs(ss.OUTPUT_DIR, exist_ok=True)
    tab.to_csv(out, index=False)
    with pd.option_context('display.width', 250, 'display.max_columns', None):
        print(tab.to_string(index=False))
    print(f'-> {out}')


if __name__ == '__main__':
    main()
