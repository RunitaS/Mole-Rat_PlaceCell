"""Linear-track session sequence with the zero-field days marked (standalone).

Draws only the Linear-track plot of SessionSequence_Schematic_v1, with its
zero-field marking: if any session of a recording day has a 'zero' event in its
Events.nev, every session of that day gets its second half in the Open-field Zero
grey. All logic (folder parsing, .nev reading, drawing) is imported from
SessionSequence_Schematic_v1; only the Linear-track folders are read.

Outputs, in SessionSequence_Schematic_v1.OUTPUT_DIR, beside SessionSequence_Linear.png:
    SessionSequence_Linear_ZeroField.png / .pdf
    SessionSequence_Linear_ZeroField.csv   sessions drawn, with zero_event / zero_day
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import SessionSequence_Schematic_v1 as ss  # noqa: E402

ARENA    = 'Linear'
OUT_NAME = 'SessionSequence_Linear_ZeroField'


def main():
    os.makedirs(ss.OUTPUT_DIR, exist_ok=True)
    print(f'Reading session folders in {ss.DATA_ROOT}')
    df = ss.collect_sessions(ss.DATA_ROOT)
    df = df[df['arena'] == ARENA]
    if df.empty:
        raise RuntimeError(f'No {ARENA} sessions in {ss.DATA_ROOT}')
    df = ss.add_zero_field(df, ss.DATA_ROOT)
    ss.report_zero_days(df)

    out = os.path.join(ss.OUTPUT_DIR, OUT_NAME)
    df.to_csv(out + '.csv', index=False)
    fig = ss.plot_arena(df, ARENA)
    fig.savefig(out + '.pdf', bbox_inches='tight')
    ss.v._save(fig, out + '.png')
    n_zero = df.loc[df['zero_day'], ['animal', 'day']].drop_duplicates().shape[0]
    n_days = df[['animal', 'day']].drop_duplicates().shape[0]
    print(f'{ARENA}: {len(df)} sessions, {n_zero}/{n_days} days with zero field '
          f'-> {out}.png / .pdf')


if __name__ == '__main__':
    main()
