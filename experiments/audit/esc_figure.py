# SPDX-License-Identifier: MIT
"""Read the original SCORE2 figures, without storing charts or querying a calculator."""

import argparse
from bisect import bisect_right
from hashlib import sha256
from itertools import batched
from pathlib import Path
import re
import subprocess

import numpy as np

from . import bundle, sources
from .comparisons import cuts_for
from .registry import HERE, read_json

RECORD = HERE / 'fixtures/esc-colors.json'
# Crop-box pixels at 144 dpi. Each artboard has four regional panels. For each:
# centers of the first column in each sex/smoking block, then the first row,
# column step, age-block step and pressure-row step. No scores or classes here.
PANELS = {
    'SCORE2': (
        ((184.6, 280.5, 414.6, 510.5), 260.4, 22.17, 49.46, 12),
        ((677.3, 773.2, 907.4, 1003.3), 262.8, 22.17, 49.46, 12),
        ((185.3, 281.2, 415.3, 511.2), 744, 22.17, 49.46, 12),
        ((674.9, 771.1, 904.9, 1001.1), 747.1, 22.17, 49.46, 12)),
    'SCORE2-OP': (
        ((187.3, 285.8, 411.8, 510.6), 255.3, 22.96, 46.8, 11.36),
        ((683.9, 782.7, 908.7, 1007.2), 255, 22.96, 46.8, 11.36),
        ((188.9, 290.5, 420.3, 522.2), 598.5, 23.68, 48.2, 11.78),
        ((683.5, 782, 908.2, 1006.8), 597.7, 23.08, 48.1, 11.72)),
}


def _record():
    record = read_json(RECORD)
    for key, digest in record['sources'].items():
        if sources.PINS['originals'][key]['sha256'] != digest:
            raise ValueError(f'{key}: chart source changed')
    return record


def _check(record, task, field, values):
    if len(values) != record[task]['cells'] or sha256(bytes(values)).hexdigest() != record[task][field]:
        raise ValueError(f'{task}: Figure 3 {field} differ')


def observed(task, grid, article):
    """Recover the measured colors from the article labels, not the guideline labels.

    This is a compact encoding, not an independent reading. Both direct color
    readings must have the same digest, even where the printed numbers differ.
    """
    record = _record()
    colors = [bisect_right(cuts_for(task, p['age']), article[i]) for i, p, _, _ in grid]
    _check(record, task, 'colors', colors)
    _check(record, task, 'guideline_numbers', [label for _, _, label, _ in grid])
    return colors


def _raster(path, page):
    data = subprocess.check_output(['pdftoppm', '-singlefile', '-cropbox', '-r', '144',
                                    '-f', str(page), '-l', str(page), path], timeout=30)
    header = re.match(rb'P6\s+(\d+)\s+(\d+)\s+255\s', data)
    if not header:
        raise ValueError('expected an RGB page from Poppler')
    width, height = map(int, header.groups())
    return np.frombuffer(data, np.uint8, offset=header.end()).reshape(height, width, 3)


def _fills(image, palette, centers):
    # Count saturated background pixels, not white/black glyphs or outlines.
    xy = np.rint(centers).astype(int)
    y, x = xy.T
    pixels = image[y[:, None, None]+np.arange(-4, 5)[:, None], x[:, None, None]+np.arange(-6, 7)].astype(np.int16)
    counts = np.stack([(np.abs(pixels-color) <= 32).all(axis=3).sum(axis=(1, 2))
                       for color in palette], axis=1)
    if np.any((counts >= 25).sum(axis=1) != 1):
        raise ValueError('unclear Figure 3 cell color')
    return counts.argmax(axis=1).tolist()


def _article(path, task):
    older = task == 'SCORE2-OP'
    image = _raster(path, 8 if older else 7)
    legend = image[[176, 188, 198], 412]
    centers = [(top+age*dy+row*step, left+col*dx)
               for xs, top, dx, dy, step in PANELS[task] for age in range(4 if older else 6)
               for row in range(4) for left in xs for col in range(4)]
    return _fills(image, legend, centers)


def _guideline(path, page):
    image = _raster(path, page)
    # Use each page's own legend, from low to high. Center the sampling
    # window on the text box independently of the number printed there.
    x, y, step = (358, 77.56, 6.65) if page == 20 else (363.23 if page == 22 else 367.77, 79.07, 7.22)
    legend = image[[round(2*(y+i*step)) for i in range(3)], round(2*x)]
    raw = subprocess.check_output(['pdftotext', '-cropbox', '-bbox', '-f', str(page), '-l', str(page),
                                   path, '-'], timeout=30)
    # The caption on page 20 includes a non-XML control character.
    pattern = rb'<word xMin="([.\d]+)" yMin="([.\d]+)" xMax="([.\d]+)" yMax="([.\d]+)">(\d{1,2})</word>'
    points = []
    for x0, y0, x1, y1, label in re.findall(pattern, raw):
        a, b, c, d = map(float, (x0, y0, x1, y1))
        if 6.4 < d-b < 7.4 and 145 < b < 700:
            points.append((b+d, a+c, int(label)))
    if len(points) != 640:
        raise ValueError(f'incomplete guideline page {page}')
    ordered = []
    for line in batched(sorted(points), 16, strict=True):
        if line[-1][0]-line[0][0] > 1:
            raise ValueError(f'misaligned guideline page {page}')
        ordered.extend(sorted(line, key=lambda p: p[1]))
    colors = _fills(image, legend, [(y, x) for y, x, _ in ordered])
    return [v for _, _, v in ordered], colors


def verify(guideline, score2, op):
    record = _record()
    for key, path in (('epdf9', guideline), ('score2_figure3', score2), ('op_figure3', op)):
        if bundle.digest(path) != record['sources'][key]:
            raise ValueError(f'{key}: PDF digest mismatch')
    pages = [_guideline(guideline, page) for page in range(20, 24)]
    for task, path, segment in (('SCORE2', score2, slice(256, None)), ('SCORE2-OP', op, slice(256))):
        labels = [v for numbers, _ in pages for v in numbers[segment]]
        colors = [v for _, observed_colors in pages for v in observed_colors[segment]]
        _check(record, task, 'guideline_numbers', labels)
        _check(record, task, 'colors', colors)
        _check(record, task, 'colors', _article(path, task))
        print(f'{task}: verified {len(labels)} guideline integers and both independent color readings.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('guideline', 'score2', 'op'):
        parser.add_argument('--'+name, type=Path, required=True)
    args = parser.parse_args()
    verify(args.guideline, args.score2, args.op)
