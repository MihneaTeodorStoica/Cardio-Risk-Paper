# SPDX-License-Identifier: MIT
"""Draw the explanatory figure from recorded development results, never from smoke or study data."""

from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path

from paper.bind_tables import bind_namespace, digest
from paper.build_displays import rows, save

ROOT = Path(__file__).resolve().parents[1]
INK, TEAL, ACCENT = '#172f46', '#006662', '#9d3e12'
WIDTH, HEIGHT = 468, 226  # points


def data(dev):
    manifest = json.loads((dev / 'manifest.json').read_bytes())

    def printed(name):
        path = dev / name
        if manifest['phase'] != 'develop' or digest(path) != manifest['files'][name]:
            raise ValueError(f'not a verified development table: {name}')
        return [r for r in rows(path) if r['parameters'] == 'printed']

    case, = printed('esc-color-cases.csv')
    bands = printed('esc-cell-bands.csv')
    scope, = [r for r in bands if r['task'] == case['task'] and case['case'] in r['number_color_conflicts'].split(';')]
    cut = float(scope['lower_cut'])
    middle = int(case['sbp'])
    scores = [float(case[key]) for key in ('minus_one_mmhg_pp', 'first_pp', 'plus_one_mmhg_pp')]
    tenths = [float(Decimal(str(v)).quantize(Decimal('.1'), rounding=ROUND_HALF_UP)) for v in scores]
    if not scores[0] < scores[1] < cut <= scores[2] or not tenths[0] < cut <= tenths[1] <= tenths[2]:
        raise ValueError('example no longer illustrates one earlier crossing')
    example = dict(task=case['task'], cell=int(case['case']), sex=case['sex'], age=int(case['age']),
                   smoker=bool(int(case['smoker'])), region=case['region'], hdl_mmol_l=float(case['hdl_mmol_l']),
                   non_hdl_mmol_l=float(case['non_hdl_mmol_l']), cutoff_percent=cut,
                   systolic_mmhg=[middle-1, middle, middle+1], unrounded_percent=scores, tenths_percent=tenths)

    steps = printed('esc-pressure-steps.csv')
    def scopes(group):
        return sorted((r['task'], r['scope'], r['cells']) for r in group)
    if scopes(steps) != scopes(bands):
        raise ValueError('pressure steps and cell counts cover different scopes')
    def total(key):
        return sum(int(r[key]) for r in steps)
    raw, rounded, same, moved = map(total, ('raw', 'tenth', 'retained', 'shifted_lines'))
    if raw-same != total('hidden') or rounded-same != total('created') or min(raw, rounded) < same+moved:
        raise ValueError('unpaired counts do not reconcile')
    grid = dict(equations=sorted({r['task'] for r in steps}), parameters='printed', step_mmhg=1,
                within_cells=total('cells'), pressure_pairs=total('pairs'), unrounded=raw, tenths=rounded,
                same_step=same, moved_earlier=moved, unrounded_only=raw-same-moved, tenths_only=rounded-same-moved)
    return dict(example=example, crossings=grid)


def _paint(ax, example, crossings):
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

    ax.set(xlim=(0, WIDTH), ylim=(HEIGHT, 0))
    ax.set_axis_off()

    def text(x, y, value, *, size=9.6, align='center', color=INK, bold=False):
        ax.text(x, y, value, ha=align, va='center', fontsize=size, color=color,
                weight='bold' if bold else 'normal')

    def title(letter, y, message):
        text(3, y, letter, size=12, color=TEAL, align='left', bold=True)
        text(23, y, message, size=11, align='left', bold=True)

    def arrow(start, end, y):
        ax.add_patch(FancyArrowPatch((start, y), (end, y), arrowstyle='-|>', shrinkA=0, shrinkB=0,
                                     color=ACCENT, lw=1.8, mutation_scale=11))

    cut = example['cutoff_percent']
    title('A', 10, f'Rounding brings the {cut:g}% crossing forward by 1 mmHg')
    xs = (145, 277, 409)
    text(3, 32, 'Systolic pressure', size=9, align='left')
    for x, pressure in zip(xs, example['systolic_mmhg'], strict=True):
        text(x, 32, f'{pressure} mmHg', size=9.5, bold=True)
    labels = ('Unrounded', 'One decimal')
    for y, label, key, digits in zip((54, 80), labels, ('unrounded_percent', 'tenths_percent'), (3, 1), strict=True):
        text(3, y, label, align='left', bold=True)
        values = example[key]
        for j, (x, v) in enumerate(zip(xs, values, strict=True)):
            above = v >= cut
            if j and values[j-1] < cut <= v:
                arrow(xs[j-1]+43, x-43, y)
            ax.add_patch(FancyBboxPatch((x-37, y-10), 74, 20, boxstyle='round,pad=0,rounding_size=2',
                                       linewidth=1, edgecolor=TEAL if above else INK,
                                       facecolor=TEAL if above else 'white'))
            text(x, y, f'{v:.{digits}f}%', size=10, color='white' if above else INK, bold=True)
    for x, fill, legend in ((45, 'white', f'Below {cut:g}%'), (168, TEAL, f'At or above {cut:g}%')):
        ax.add_patch(Rectangle((x, 102), 10, 7, edgecolor=INK if fill == 'white' else TEAL, facecolor=fill))
        text(x+16, 105.5, legend, size=9, align='left')
    arrow(315, 335, 105.5)
    text(342, 105.5, 'Crossing step', size=9, align='left')
    ax.axhline(120, lw=.7, color='#afbcc3')

    raw, rounded = crossings['unrounded'], crossings['tenths']
    same, moved = crossings['same_step'], crossings['moved_earlier']
    title('B', 136, f'{moved:,} crossings moved earlier, but the total fell by only {raw-rounded:,}')
    # Equal count scale and zero baseline. A displaced crossing belongs to both bars.
    start, unit = 100, 235/max(raw, rounded)
    for x, label in ((start+same*unit/2, 'Same step'), (start+(same+moved/2)*unit, 'Moved earlier'),
                     (369, 'One rule only'), (439, 'Total')):
        text(x, 157, label, bold=True, size=8.7)
    for y, label, n, only in zip((178, 205), labels, (raw, rounded),
                                  (crossings['unrounded_only'], crossings['tenths_only']), strict=True):
        text(3, y, label, align='left', bold=True)
        x = start
        for count, fill, ink in ((same, INK, 'white'), (moved, '#a7ded7', INK), (only, ACCENT, None)):
            width = count*unit
            ax.add_patch(Rectangle((x, y-10), width, 20, facecolor=fill, linewidth=0))
            if ink:
                text(x+width/2, y, f'{count:,}', color=ink, bold=True)
            x += width
        ax.plot([x+2, 353], [y, y], color=ACCENT, lw=.8)
        text(369, y, f'{only:,}', bold=True, color=ACCENT)
        text(439, y, f'{n:,}', bold=True, size=10.4)


def draw(root=ROOT):
    import matplotlib as mpl
    from matplotlib.figure import Figure

    values = data(root / 'experiments/audit/development')
    folder = root / 'paper/tables/audit-development'
    folder.mkdir(parents=True, exist_ok=True)
    with mpl.rc_context({'svg.hashsalt': 'cardio-rounding', 'font.family': 'DejaVu Sans',
                         'pdf.fonttype': 42, 'figure.facecolor': 'white', 'savefig.transparent': False}):
        fig = Figure(figsize=(WIDTH/72, HEIGHT/72))
        _paint(fig.add_axes([0, 0, 1, 1]), **values)
        save(fig, folder / 'threshold')
    (folder / 'threshold.json').write_text(json.dumps(values, indent=2)+'\n', encoding='utf-8')
    bind_namespace(root, 'audit-development')


if __name__ == '__main__':
    draw()
