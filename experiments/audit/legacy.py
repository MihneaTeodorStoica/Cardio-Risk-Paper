# SPDX-License-Identifier: MIT
"""Read only the historical, aggregate-only publication trees."""

from experiments.public_synthetic.report import verify
from .registry import ROOT, read_csv


def supplement():
    verify(ROOT)
    tables = ROOT / 'paper/tables'
    lines = ['# Legacy supplement — not audit results', '',
             'These panels measured errors against the original calculator implementation, not the current port. '
             'Signed errors cannot be recovered from the ledger. All error columns are absolute, in percentage points (pp). '
             'The original neural versus CatBoost comparison does not isolate weight sharing. Counts are synthetic profiles.', '',
             'Under the historical 32-task interface, exact scoring was faster (120.06 vs 151.21 ms) and smaller '
             '(93.11 vs 973.32 MiB installed). These measurements do not transfer to the redesigned interface.', '',
             '| Panel | Task | n | Shortfall | MAE | P95 | P99 | Max | ≥1 pp | ≥5 pp | ≥10 pp |',
             '|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    for r in read_csv(tables / 'historical-ledger.csv'):
        cells = [r[k] for k in ('panel', 'task', 'n', 'shortfall')]
        cells += [f'{float(r[k]):.3f}' for k in ('mae_pp', 'p95_pp', 'p99_pp', 'max_pp')]
        cells += [r[f'count_ge_{i}pp'] for i in (1, 5, 10)]
        lines.append('| ' + ' | '.join(cells) + ' |')
    lines += ['', '## Later three-task benchmark — separate software and samples', '',
              'PREVENT-ASCVD, shared seed 0. Broad means any band change. Enriched rows refer only to their '
              'assigned cutoff; these are neither broad estimates nor patient rates. Do not combine experiments.', '',
              '| Panel | Up | Down | Changed / n |', '|---|---:|---:|---:|']
    for r in read_csv(tables / 'public-synthetic/thresholds.csv'):
        if r['arm'] == 'shared' and r['seed'] == '0':
            name = 'Broad' if r['scope'] == 'broad' else 'Near ' + r['cut_percent'] + '%'
            lines.append(f"| {name} | {r['up']} | {r['down']} | {r['disagree']}/{r['n']} |")
    lines += ['', 'On the later mixed batch of 1,024 requests, independent was fastest (2.98 ms), '
              'then shared (3.08 ms), then exact (3.96 ms). The three-task study used unequal updates and input widths.',
              '', '[ClinRisk notice for QRISK3](../../../docs/third-party.md#qrisk3-clinrisk-disclaimer)', '']
    return '\n'.join(lines)
