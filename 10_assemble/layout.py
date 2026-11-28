"""Workbook layout step applied after the producer cells are written.

Producers emit computed cells on a sparse row/col grid. This step
(1) places each sheet's rows at their published positions,
(2) removes rows left empty inside GEO_statistics sections,
(3) writes sheet titles, column headers and explanatory notes that the
    producers do not emit (layout_labels.csv). A label is only written into
    an empty cell; an occupied target cell is an error, and
(4) harmonizes spelling to US English in all text cells.
"""
from pathlib import Path
import csv
import re

HERE = Path(__file__).resolve().parent

# Producer rows are 1-based; these sheets are emitted one row lower than their
# published position. Each rule is (first producer row, row offset).
ROW_RULES = {s: [(1, -1)] for s in [
    'TableS2', 'Fig2a_3_SourceData', 'Fig2b_LN_IC50', 'AUC_sensitivity', 'GLDS',
    'Dual_GDSC2_screens', 'Dual_GDSC2_screens_cross', 'CTRP_panel',
    'CollecTRI_sensitivity', 'Regulons', 'TF_activity_statistics',
    'SourceData_RELA_dependency', 'RPPA_pS536', 'Positive_controls',
    'Replication_summary', 'RPPA_pancancer', 'Assay_conditions',
    'GLDS_definitions', 'Phenotype_agreement']}
ROW_RULES['Replication_platforms'] = [(1, -1), (51, 0)]

# Empty rows removed (published coordinates, after ROW_RULES).
DELETE_ROWS = {'GEO_statistics': [41, 42, 43, 44, 45, 46, 51, 52, 53, 54, 57, 58, 59, 60,
                                  63, 64, 65, 66, 69, 70, 71, 72, 75, 76, 77, 78,
                                  81, 82, 83, 84, 91, 92, 93, 96, 97, 98]}


SPELLING = [(r'Tumour', 'Tumor'), (r'tumour', 'tumor'), (r'\bresidualised\b', 'residualized'),
            (r'\bmodelled\b', 'modeled'), (r'\blabelled\b', 'labeled'), (r'\bfavour\b', 'favor'),
            (r'nalysed', 'nalyzed')]
# Header cells that remain without data after layout (removed).
DROP_CELLS = {('GeneSet_overlap', 1, 14)}


def _read(name):
    with open(HERE / name, newline='', encoding='utf-8') as fh:
        return list(csv.DictReader(fh))


def _grid(ws):
    return {(c.row, c.column): c.value for row in ws.iter_rows() for c in row if c.value is not None}


def _rewrite(ws, cells):
    if ws.max_row:
        ws.delete_rows(1, ws.max_row)
    for (r, c), v in sorted(cells.items()):
        ws.cell(r, c, v)


def apply_layout(wb):
    for name, rules in ROW_RULES.items():
        ws = wb[name]
        cells = _grid(ws)
        moved = {}
        for (r, c), v in cells.items():
            off = [d for start, d in rules if start <= r][-1]
            key = (r + off, c)
            if key[0] < 1 or key in moved:
                raise ValueError(f'row rule collision in {name} at {key}')
            moved[key] = v
        _rewrite(ws, moved)
    for name, rows in DELETE_ROWS.items():
        ws = wb[name]
        cells = _grid(ws)
        drop = set(rows)
        if any(r in drop for r, _ in cells):
            raise ValueError(f'non-empty row scheduled for deletion in {name}')
        moved = {(r - sum(1 for d in drop if d < r), c): v for (r, c), v in cells.items()}
        _rewrite(ws, moved)
    for lab in _read('layout_labels.csv'):
        ws = wb[lab['sheet']]
        cell = ws.cell(int(lab['row']), int(lab['col']))
        if cell.value is not None:
            raise ValueError(f"label target occupied {lab['sheet']}!R{lab['row']}C{lab['col']}")
        cell.value = lab['text']
    for (name, r, c) in DROP_CELLS:
        wb[name].cell(r, c).value = None
    for ws in wb.worksheets:
        for row in ws.iter_rows():
            for cell in row:
                if isinstance(cell.value, str):
                    v = cell.value
                    for a, b in SPELLING:
                        v = re.sub(a, b, v)
                    cell.value = v
    return wb
