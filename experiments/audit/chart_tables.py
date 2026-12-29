# SPDX-License-Identifier: MIT
"""Read only the pinned publications. Never turn a plot coordinate into a reference score."""

from bisect import bisect_right
import re
import subprocess
import zlib

from .registry import unique

REGIONS = ('low', 'moderate', 'high', 'very_high')
# Appendix 1, pp. 2–5. The existing inputs have whole-number ages, pressure,
# HbA1c and eGFR, and no more than one decimal place in the two lipids.
LOWER = {
    'age_at_diabetes_diagnosis': (30, 35, 40, 45, 50, 55, 60, 65),
    'smoker': (0, 1),
    'sbp': (100, 120, 140, 160),
    'total_chol': (3, 4, 5, 6, 7),
    'hdl_chol': (.5, 1, 1.5),
    'hba1c': (30, 40, 50, 60, 70),
    'egfr': (30, 45, 60, 90),
}


def _pages(path):
    raw = subprocess.check_output(['pdftotext', '-layout', path, '-'], timeout=30)
    return raw.decode().rstrip('\f').split('\f')[1:]  # cover


def diabetes(path):
    """The three rightmost numbers in each points row correspond to age columns."""
    charts = {}
    for i, page in enumerate(_pages(path)):
        sex = 'female' if i >= 2 else 'male'
        start = 55 if i % 2 else 40
        first, fourth = page.split('STEP 4:')
        title = 'Women' if sex == 'female' else 'Men'
        if (f'{title} with diabetes and current age between {start} and {start+14}' not in ' '.join(first.split())
                or 'Estimates may differ by up to 4% points.' not in ' '.join(fourth.split())):
            raise ValueError('unexpected Appendix 1 chart heading or interpretation')
        rows = [line.split()[-3:] for line in first.splitlines() if re.search(r'(?:\s+(?:-?\d+|-)){3}\s*$', line)]
        # The younger pages omit the last three diagnosis-age bins. A dash
        # means impossible, not zero. Some negative totals touch in the PDF.
        expected = sum(map(len, LOWER.values())) - (3 if start == 40 else 0)
        if len(rows) != expected:
            raise ValueError('incomplete Appendix 1 points table')
        totals, *risks = [list(map(int, re.findall(r'-?\d+', line))) for line in fourth.splitlines()
                          if len(line.split()) > 32]
        if totals != list(range(totals[0], totals[-1]+1)) or len(risks) != 4:
            raise ValueError('incomplete Appendix 1 risk table')
        lookup = {name: dict(zip(totals, scores, strict=True)) for name, scores in zip(REGIONS, risks, strict=True)}
        for col, values in enumerate(zip(*rows, strict=True)):
            points, pos = {}, 0
            for key, edges in LOWER.items():
                size = 5 if start == 40 and key == 'age_at_diabetes_diagnosis' else len(edges)
                points[key] = values[pos:pos+size]
                pos += size
            charts[sex, start+5*col] = i+2, points, lookup
    if len(charts) != 12:
        raise ValueError('expected four three-column diabetes charts')
    return charts


def points(charts, p):
    age = p['age']
    if p['age_at_diabetes_diagnosis'] > age or not 40 <= age < 70:
        raise ValueError('age outside Appendix 1')
    page, columns, risks = charts[p['sex'], age//5*5]
    total = 0
    for key, edges in LOWER.items():
        i = bisect_right(edges, p[key])-1
        if i < 0 or i >= len(columns[key]) or columns[key][i] == '-':
            raise ValueError(f'no Appendix 1 category for {key}')
        total += int(columns[key][i])
    return page, total, risks[p['region']][total]


def who_cells(path, regions, lab):
    """Preserve page, age, pressure, diabetes, sex, smoking and horizontal cell order."""
    widths = (42, 44) if lab else (21, 22)
    for region, page in zip(regions, _pages(path), strict=True):
        title = ' '.join(page.strip().splitlines()[0].lower().split())
        header = re.sub('[^a-z]', '', title.replace(' and ', ' '))
        if not header.startswith(region.replace('_', '')):
            raise ValueError(f'WHO regional heading differs: {region}')
        rows = [parts for line in page.splitlines() if len(parts := line.split()) in widths]
        if len(rows) != 35:
            raise ValueError(f'WHO grid incomplete: {region}')
        for i, parts in enumerate(rows):
            age = 70-5*(i//5)
            if i % 5 == 2 and parts[0] != f'{age}-{age+4}':
                raise ValueError('wrong WHO age band')
            values = [int(x) for x in parts if x.isdigit() and int(x) < 100]
            if len(values) != (40 if lab else 20):
                raise ValueError('wrong WHO row width')
            yield from values


def who_figure(path):
    """Figure 2, e1337. Read the six line segments directly; SVG conversion can drop collinear vertices."""
    # Object 41 of this exact PDF only. The three horizontal axes are at
    # the following y origins; the 10 pp divisions are 13.2 points apart.
    marker = b'\r41 0 obj\r<</Length 11437/Filter/FlateDecode>>stream\r\n'
    data = zlib.decompress(path.read_bytes().split(marker, 1)[1][:11437])
    strokes = re.findall(rb'q\s+1 0 0 1 (.*?)S\s+Q', data, re.S)
    axes = (487.6712952, 323.1712952, 156.0153046)
    # The eight legend samples follow the axes. Their order is men then
    # women, no diabetes then diabetes, non-smoker then smoker.
    colors = unique((s.splitlines()[1], i) for i, s in enumerate(strokes[-8:]))
    curves = [s for s in strokes if s.count(b' l') == 6]
    if len(curves) != 21*8:
        raise ValueError('incomplete WHO Figure 2')
    for i, stroke in enumerate(curves):
        origin, color, width, *vertices = stroke.splitlines()
        x, y = map(float, origin.split()[:2])
        if colors[color] != i % 8 or not width.startswith(b'0.5 w') or len(vertices) != 7:
            raise ValueError('unexpected WHO legend or path')
        for j, vertex in enumerate(vertices):
            dx, dy = map(float, vertex.split()[:2])
            tick = 58.611 + 72.834*(i//8 % 7) + 9.273*j
            if abs(x+dx-tick) > 1:
                raise ValueError('WHO vertex not at the expected age tick')
            yield (y+dy-axes[i//56])/1.32
