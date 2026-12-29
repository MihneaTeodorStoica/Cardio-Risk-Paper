# SPDX-License-Identifier: MIT
"""Draw only precomputed cells. Never modify the archival displays."""

import argparse
from pathlib import Path

from paper.build_displays import rows, save


def draw(folder: Path) -> None:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np

    data = rows(folder / 'figure.csv')
    styles = [('implementation', 'Implementation', 'o', '0.5', '--'), ('rounded', 'Rounded', 'D', '0.05', '-'),
              ('independent', 'Independent', 's', '0.45', '--'), ('shared_update', 'Shared', '^', '0.05', '-')]
    if len(data) != 80:
        raise ValueError('expected two panels, four routes and ten distance bins')
    plt.rcParams.update({'svg.hashsalt': 'cardio-audit-v1', 'font.family': 'DejaVu Sans', 'font.size': 8,
                         'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': .6})
    fig, axes = plt.subplots(2, 2, sharex=True, sharey='row', figsize=(7.1, 4.65), layout='constrained',
                             height_ratios=(1, 1.65))
    for col, panel in enumerate(('broad', 'near')):
        axes[0, col].set_title(('Broad profiles', 'Enriched profiles')[col], weight='bold', loc='left')
        for j, (arm, label, mark, color, line) in enumerate(styles):
            ax = axes[j//2, col]
            cells = [r for r in data if r['panel'] == panel and r['arm'] == arm]
            centers = np.array([float(r['center_pp']) for r in cells])
            if len(cells) != 10 or not np.allclose(centers, np.arange(-.225, .25, .05)):
                raise ValueError('missing or unordered distance bin')
            points = np.asarray([[float(r[key]) if int(r['n']) > 0 else np.nan for key in ('p10', 'median', 'p90')]
                                 for r in cells])
            x = centers + (-.004 if j % 2 == 0 else .004)
            ax.vlines(x, points[:, 0], points[:, 2], colors=color, linewidth=.85)
            ax.plot(x, points[:, 1], linestyle=line, color=color, marker=mark, ms=3.7, lw=1.1,
                    markerfacecolor='white' if j % 2 == 0 else color, label=label)
        for row in range(2):
            ax = axes[row, col]
            ax.axhline(0, color='.6', lw=.6, zorder=-1)
            ax.axvline(0, color='.55', lw=.65, linestyle=':', zorder=-1)
            ax.set(xlim=(-.25, .25), xticks=[-.25, -.15, 0, .15, .25])
            ax.tick_params(length=2.5)
            if col == 0:
                ax.set_ylabel('Signed error (pp)')
            ax.legend(loc='lower center', bbox_to_anchor=(.5, 1.01 if row else -.26), ncols=2,
                      frameon=False, handlelength=2, borderpad=0, fontsize=7.5)
        axes[1, col].set_xlabel('Score minus nearest cut (pp)')
    axes[0, 0].set_ylim(-.058, .058)
    save(fig, folder / 'distance')
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    draw(parser.parse_args().folder)
