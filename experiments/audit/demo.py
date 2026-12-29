# SPDX-License-Identifier: MIT
"""Run with python3 -S -m experiments.audit.demo. Only the standard library is needed."""

from bisect import bisect_right
import hashlib
from importlib.resources import files
import json
import math

from . import worked

# Keys are (task, source, case) in the known ledger. No external grid or workbook is needed.
FIGURE = 'MESA Figure 2', 'McClelland 2015 Figure 2'
EXAMPLES = (
    ('MESA-CHD', *FIGURE), ('MESA-CHD-CAC', *FIGURE),
    ('Reynolds-Men', 'paper', '16'), ('Reynolds-Women', 'paper', '7'), ('Reynolds-Women', 'paper', '9'),
)
DIABETES = (('paper', '2'), ('graphical abstract', '3'), ('Appendix 2 recalculated', 'figure:3'))
CASES = frozenset((*EXAMPLES, *(('SCORE2-Diabetes', *key) for key in DIABETES)))
CHARTS = (('SCORE2', '1857'), ('SCORE2-OP', '113'), ('SCORE2-OP', '892'))


def _read(folder):
    receipt = json.loads((folder / 'manifest.json').read_bytes())
    if receipt['phase'] != 'develop':
        raise ValueError('the demonstration requires development evidence')

    def checked(name):
        data = (folder / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != receipt['files'][name]:
            raise ValueError(f'{name}: changed since the development build')
        return data

    checked('SCORE2-Diabetes.md')
    return json.loads(checked('reviewer-cases.json'))


def _display(row, score):
    shown = row['expected_pp']
    verdict, gap = worked.interval(score, shown, row['precision'])
    if verdict != row['outcome']:
        raise ValueError(f"{row['task']} {row['case']}: display verdict differs")
    detail = f'; {gap:.5f} pp outside interval' if gap else ''
    return f'{shown:.1f}% ({verdict}{detail})'


def describe(data):
    """Recalculate before reporting. Never present an archived answer as a new calculation."""
    rows = {(r['task'], r['source'], r['case']): r for r in data['examples']}
    charts = {(r['task'], r['case']): r for r in data['charts']}
    if (rows.keys() != CASES or len(rows) != len(data['examples']) or
            charts.keys() != set(CHARTS) or len(charts) != len(data['charts'])):
        raise ValueError('missing, duplicate or unexpected demonstration case')
    tol = data['tolerance_pp']
    lines = ['Exploratory development examples only. Not for patient care.',
             f'Full-precision tolerance: {tol:.6f} percentage points (pp). Displays use half an increment.',
             '', '1. Recalculated equations vs published examples']
    for key in EXAMPLES:
        t, source, case = key
        row = rows[key]
        if source == 'MESA Figure 2':
            score = worked.mesa(t, row['inputs'])
            calcium = row['inputs'].get('cac')
            label = 'MESA Figure 2, ' + ('without calcium' if calcium is None else f'measured calcium = {calcium}')
        else:
            score = worked.reynolds(row['inputs'])[0]
            label = f'{t}, case {case}'
        if not math.isclose(score, row['actual_pp'], abs_tol=tol, rel_tol=0):
            raise ValueError(f'{label}: equation differs from the recorded implementation')
        lines.append(f'{label}: {score:.5f}% vs {_display(row, score)}')

    prose, graphic, book = (rows['SCORE2-Diabetes', *key] for key in DIABETES)
    score = book['actual_pp']
    for r in (prose, graphic):
        if (r['inputs'] != book['inputs'] or r['units'] != book['units'] or
                not math.isclose(r['actual_pp'], score, abs_tol=tol, rel_tol=0)):
            raise ValueError('SCORE2-Diabetes: the input, units or implementation differ')
    if not math.isclose(score, book['expected_pp'], abs_tol=tol, rel_tol=0) or book['outcome'] != 'agree':
        raise ValueError('SCORE2-Diabetes: workbook agreement not reproduced')
    lines.extend(['', '2. SCORE2-Diabetes: one input, three recorded answers (no workbook execution)',
                  f"Implementation {score:.8f}% vs Appendix 2 figure:3 {book['expected_pp']:.8f}% (agree)",
                  f'Prose 2: {_display(prose, score)}', f'Graphic 3: {_display(graphic, score)}',
                  'SCORE2-Diabetes Working Group, 2023. Noncommercial verification only.',
                  'https://doi.org/10.1093/eurheartj/ehad260 | CC BY-NC 4.0: https://creativecommons.org/licenses/by-nc/4.0/',
                  'Recalculated B13 with substituted inputs. Full notice: experiments/audit/development/SCORE2-Diabetes.md',
                  '', '3. Band changes from recorded scores and integer chart labels',
                  'Scores: printed parameters to translated source parameters. Labels: article to guideline.'])
    direction = {-1: 'down', 0: 'same', 1: 'up'}
    for key in CHARTS:
        r = charts[key]
        a, b = r['printed_pp'], r['source_pp']
        x, y = r['article_percent'], r['guideline_percent']
        cuts = r['cuts']
        delta = bisect_right(cuts, b) - bisect_right(cuts, a)
        labels = bisect_right(cuts, y) - bisect_right(cuts, x)
        if (delta, labels) != (r['source_minus_printed_bands'], r['guideline_minus_article_bands']):
            raise ValueError(f'{key}: recorded band changes differ')
        thresholds = ', '.join(f'{v:g}%' for v in cuts)
        lines.append(f'{key[0]} cell {key[1]} (cutoffs {thresholds})')
        lines.append(f'  Scores {a:.6f}% -> {b:.6f}% ({direction[delta]}); labels {x}% -> {y}% ({direction[labels]})')
    lines.extend(['', 'Reproduced the selected checks, including disagreements. No live queries or training.'])
    return '\n'.join(lines)


def main():
    try:
        print(describe(_read(files(worked) / 'development')))
    except (OSError, KeyError, ValueError, TypeError) as exc:
        raise SystemExit(f'Cannot verify the reviewer examples: {exc}') from exc


if __name__ == '__main__':
    main()
