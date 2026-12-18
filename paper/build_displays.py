# SPDX-License-Identifier: MIT
"""Build the archival paper displays from vetted aggregate tables only."""

import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path


COLORS = ('#202020', '#00577f', '#9d3e12')
ROLES = ('exact', 'representative', 'matched_independent')
ROLE_LABELS = ('Exact', 'Shared', 'Independent')
MARKS = ('o', 's', '^')
LABELS = {'clinical-v2': 'Original broad panel', 'clinical-v3': 'Follow-on broad panel'}


def rows(path):
    with path.open(newline='', encoding='utf-8') as stream:
        return list(csv.DictReader(stream))


def save(fig, path):
    date = datetime(1970, 1, 1, tzinfo=timezone.utc)
    fig.savefig(path.with_suffix('.pdf'), metadata={'Creator': 'Cardio Risk Research', 'CreationDate': date})
    fig.savefig(path.with_suffix('.svg'), metadata={'Creator': 'Cardio Risk Research', 'Date': date.isoformat()})
    fig.savefig(path.with_suffix('.png'), dpi=400, metadata={'Software': 'Cardio Risk Research'})


def tails(plt, tables, out):
    data = rows(tables / 'historical-ledger.csv')
    tasks = sorted({row['task'] for row in data})
    panels = {p: {r['task']: r for r in data if r['panel'] == p} for p in LABELS}
    if len(tasks) != 32 or any(set(panel) != set(tasks) for panel in panels.values()):
        raise ValueError('Historical tails require both complete task catalogues')
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 5.85), sharey=True, layout='constrained')
    yy = list(range(len(tasks)))
    for ax, (panel, scoped) in zip(axes, panels.items(), strict=True):
        q = [float(scoped[t]['p99_pp']) for t in tasks]
        mx = [float(scoped[t]['max_pp']) for t in tasks]
        for task in ('QRISK3', 'SMART2'):
            y = tasks.index(task)
            ax.axhspan(y-.47, y+.47, color='0.93', zorder=0)
        ax.hlines(yy, q, mx, color='0.62', linewidth=.6, zorder=1)
        ax.scatter(q, yy, marker='o', facecolor='white', edgecolors=COLORS[1], linewidths=.9, s=12,
                   label='P99', zorder=2)
        ax.scatter(mx, yy, marker='x', color=COLORS[2], linewidths=.9, s=14, label='Observed max', zorder=3)
        ax.set(xlim=(0, 40), xticks=range(0, 41, 10), yticks=yy, yticklabels=tasks,
               title=LABELS[panel], xlabel='Absolute error (percentage points)')
        ax.grid(axis='x', linewidth=.4, color='0.86')
        ax.tick_params(axis='y', labelsize=6.9, length=0)
    axes[0].invert_yaxis()
    axes[1].legend(loc='upper right', fontsize=7, frameon=False)
    for label in axes[0].get_yticklabels():
        if label.get_text() in ('QRISK3', 'SMART2'):
            label.set_fontweight('bold')
    save(fig, out / 'historical-tails')
    plt.close(fig)


def engineering(plt, out):
    timing = [r for r in rows(out / 'benchmark.csv') if r['boundary'] == 'warm_full_route']
    sizes = {r['role']: r for r in rows(out / 'installed-bytes.csv')}
    scopes = (('named', 1), ('named', 32), ('named', 1024), ('mixed', 32), ('mixed', 1024))
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.1, 2.45), layout='constrained', width_ratios=(1.45, 1))
    for i, (role, label, color, marker) in enumerate(zip(ROLES, ROLE_LABELS, COLORS, MARKS, strict=True)):
        lookup = {(r['workload'], int(r['batch'])): float(r['p95_ms']) for r in timing if r['role'] == role}
        left.scatter([lookup[scope] for scope in scopes], [j + (i-1)*.19 for j in range(len(scopes))],
                     marker=marker, color=color, s=21, label=label, zorder=2)
        right.barh(i, int(sizes[role]['total_bytes']) / 2**20, height=.54, color='white', edgecolor=color,
                   hatch=('', '///', '..')[i])
    left.set(yticks=range(len(scopes)), yticklabels=[f'{w.title()} {n:,}' for w, n in scopes],
             xlabel='Warm full-route P95 (ms; log scale)', title='Latency by workload', xscale='log')
    left.legend(loc='upper right', fontsize=7, borderpad=.25, handletextpad=.1)
    right.set(yticks=range(len(ROLES)), yticklabels=ROLE_LABELS, xlabel='Total installed size (MiB)', title='Deployment footprint')
    for ax in (left, right):
        ax.invert_yaxis()
        ax.grid(axis='x', color='0.87', linewidth=.5, zorder=0)
        ax.set_axisbelow(True)
    save(fig, out / 'historical-engineering')
    plt.close(fig)


def public_summary(folder):
    manifest = json.loads((folder / 'run_manifest.json').read_text(encoding='utf-8'))
    if manifest['phase'] != 'run':
        raise ValueError('Smoke results cannot be rendered as publication evidence')
    primary = manifest['primary']
    fidelity = [row for row in rows(folder / 'fidelity.csv') if row['seed'] == '0']
    threshold = {row['arm']: row for row in rows(folder / 'thresholds.csv') if row['seed'] == '0' and row['scope'] == 'broad'}
    timing = {(row['workload'], row['batch'], row['route']): float(row['p95_ms']) for row in rows(folder / 'timing.csv')}
    size = {row['route']: int(row['total_bytes']) for row in rows(folder / 'sizes.csv')}
    lines = [
        f"At fixed seed 0, the equal-task mean MAE difference (shared minus independent) was {primary['estimate_pp']:.3f} pp "
        f"(paired synthetic-row 95% CI {primary['ci95_low_pp']:.3f} to {primary['ci95_high_pp']:.3f}). "
        "That interval is conditional on the fitted models and synthetic design. Neither this contrast nor the threshold frequencies estimates population performance.",
        '', '| Task | Shared MAE / P99 | Independent MAE / P99 | Shared / independent ≥5 pp, count |',
        '|:--|--:|--:|--:|',
    ]
    arms = ('shared', 'independent')
    for task in ('PREVENT-ASCVD', 'QRISK3', 'SMART2'):
        table = {row['arm']: row for row in fidelity if row['task'] == task}
        errors = ' | '.join(f"{float(table[a]['mae_pp']):.3f} / {float(table[a]['p99_pp']):.3f}" for a in arms)
        counts = ' / '.join(f"{int(table[a]['count_ge_5pp']):,}" for a in arms)
        lines.append(f'| {task} | {errors} | {counts} |')
    lines.extend(['', 'For each task and arm, the denominator was 10,000; MAE and P99 are in percentage points.', ''])
    disagreement = ' and '.join(f"{int(threshold[a]['disagree']):,}/{int(threshold[a]['n']):,} ({a})" for a in arms)
    near = [row for row in rows(folder / 'thresholds.csv') if row['seed']=='0' and row['scope']=='near' and row['arm']=='shared']
    near_cuts = ', '.join(f"{row['disagree']}/{int(row['n']):,} at {row['cut_percent']}%" for row in near)
    lines.extend([f'Broad PREVENT band disagreements were {disagreement}. In the separate enriched near-cut panel, the shared model crossed the named cut in {near_cuts}. The two sampling schemes are not pooled.', ''])
    routes = ('exact', *arms)
    mixed = '/'.join(f'{timing["mixed", "1024", r]:.2f}' for r in routes)
    named = '/'.join(f'{timing["named", "1024", r]:.2f}' for r in routes)
    sizes = '/'.join(f'{size[r]/2**20:.2f}' for r in routes)
    lines.extend([f'Warm P95 for 1,024 mixed requests was {mixed} ms (exact/shared/independent); for 1,024 named PREVENT-ASCVD requests it was {named} ms. Installed sizes were {sizes} MiB in that order. Unlike the historical learned routes, these learned routes never called the reference at inference. The shared route was faster for four workloads, not all five. Both learned routes were smaller in this restricted environment, but the gains do not establish numerical equivalence or generalize to the historical contract.', ''])
    (folder / 'summary.md').write_text('\n'.join(lines), encoding='utf-8')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    tables = args.root / 'paper' / 'tables'
    with matplotlib.rc_context({'font.size': 8.5, 'pdf.fonttype': 42, 'svg.hashsalt': 'cardio-risk-research',
                                'axes.spines.top': False, 'axes.spines.right': False}):
        tails(plt, tables, tables / 'clinical-v3')
        engineering(plt, tables / 'clinical-v3')
    synthetic = tables / 'public-synthetic'
    if (synthetic / 'run_manifest.json').is_file():
        public_summary(synthetic)


if __name__ == '__main__':
    main()
