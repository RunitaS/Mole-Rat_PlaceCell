"""
StndAln_NFieldsCounts.py

How many place cells have 1, 2, 3, ... place fields, per group, for every
comparison level of ArenaSessionType_StatsComparison_v21 (the run that wrote
PC_Char\\v4). v21 plots these distributions (Fields_n_fields.png,
Histograms\\Hist_Fields_n_fields.png) but saves only mean/median/quartiles,
not the count of cells at each number of fields.

The per-cell table is v21's own build_field_metrics_df (INPUT_EXCEL 'Full' +
'PlaceFields'), and the groups are v21's, so every count matches the bars of
the histograms. As in the plots, one row = one place cell in one session
(a cell recorded in two sessions counts twice); 'n_cells' gives the number
of distinct cells as well.

Output: OUTPUT_DIR\\NFields_Counts.xlsx, one sheet per level
    SesCircle / SesLinear / SesOpen   session types within each arena
    Arena                             arena types, all animals
    ACCircleOpen / ACLinearOpen       animal-controlled arena comparisons
    Animal                            per animal
    All                               all cells pooled
Columns: level, animals, group, n (rows), n_cells (distinct cells),
'<k> field(s)' = count for k = 0..max, then '% <k> field(s)' = count / n * 100.
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ArenaSessionType_StatsComparison_v21 as v   # noqa: E402

OUT_XLSX = os.path.join(v.OUTPUT_DIR, 'NFields_Counts.xlsx')


def count_table(df: pd.DataFrame, col: str, order: list, level: str,
                k_values: list, animals: str = '') -> pd.DataFrame:
    """One row per group of `order`: counts and % of rows at each n_fields."""
    rows = []
    for g in order:
        sub = df[df[col] == g]
        nf = sub['n_fields'].round().astype(int)
        row = {'level': level, 'animals': animals, 'group': g,
               'n': len(sub), 'n_cells': sub['cell_id'].nunique()}
        for k in k_values:
            row[f'{k} field(s)'] = int((nf == k).sum())
        for k in k_values:
            row[f'% {k} field(s)'] = 100.0 * row[f'{k} field(s)'] / len(sub) if len(sub) else float('nan')
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    print(f'Loading {v.INPUT_EXCEL} ...')
    full   = pd.read_excel(v.INPUT_EXCEL, sheet_name='Full')
    fields = pd.read_excel(v.INPUT_EXCEL, sheet_name='PlaceFields')
    field_df = v.build_field_metrics_df(full, fields)

    nf = field_df['n_fields'].round().astype(int)
    k_values = list(range(int(nf.min()), int(nf.max()) + 1))
    sheets = {}

    # 1. Session types within each arena
    for arena in v.ARENA_TYPES:
        grp = v.session_grouping(arena)
        d = field_df[(field_df['arena_type'] == arena) & field_df['session_type'].isin(grp.order)]
        sheets[f'Ses{arena}'] = count_table(d, 'session_type', grp.order,
                                            f'Session type ({arena})', k_values)

    # 2. Arena types, all animals
    sheets['Arena'] = count_table(field_df, 'arena_type', v.ARENA_TYPES, 'Arena type', k_values)

    # 3. Animal-controlled arena comparisons
    for name, (animals, arenas) in v.ANIMAL_CONTROLLED_COMPARISONS.items():
        grp = v.animal_controlled_grouping(animals, arenas)
        wanted = {a.lower() for a in animals}
        d = field_df[field_df['animal'].astype(str).str.lower().isin(wanted)
                     & field_df['arena_type'].isin(grp.order)]
        sheet = 'AC' + ''.join(grp.order)               # e.g. ACCircleOpen, as in v21
        sheets[sheet] = count_table(d, 'arena_type', grp.order, f'Animal-controlled {name}',
                                    k_values, animals=', '.join(animals))

    # 4. Per animal
    grp = v.animal_id_grouping(field_df)
    sheets['Animal'] = count_table(field_df, 'animal_id', grp.order, 'Animal', k_values)

    # 5. All cells pooled
    sheets['All'] = count_table(field_df, 'all_cells', [v.ALL_CELLS_LABEL], 'All cells', k_values)

    with pd.ExcelWriter(OUT_XLSX) as xw:
        for name, tbl in sheets.items():
            tbl.to_excel(xw, sheet_name=name, index=False)
    print(f'\nSaved {OUT_XLSX}')

    pd.set_option('display.width', 250)
    pd.set_option('display.max_columns', 40)
    for name, tbl in sheets.items():
        print(f'\n{name}')
        print(tbl[['animals', 'group', 'n', 'n_cells'] + [f'{k} field(s)' for k in k_values]]
              .to_string(index=False))


if __name__ == '__main__':
    main()
