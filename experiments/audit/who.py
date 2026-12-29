# SPDX-License-Identifier: MIT
"""WHO 2019 development checks. Translate the pinned source; do not claim a Stata run."""

from collections import Counter, defaultdict
import hashlib
from importlib.metadata import distribution
import math
import re
import struct
import subprocess
from xml.etree import ElementTree

from . import adapters, bundle, gates, sources
from .comparisons import TOL, cuts_for
from .recalculate import Bindings
from .registry import PROTOCOL, SPECS, decode, read_csv, unique

SEX = {1: 'male', 2: 'female'}
MODEL = {'lab': '1', 'nonlab': '2'}
ENDPOINT = {'chd': 'mi', 'crbv': 'stroke'}
FLOAT = struct.Struct('<f')
# Only the hash-checked little-endian release 117 ten-year DTA, not a general reader.
RECORD = struct.Struct('<16s48shb48shh32fb')


def _equations(root):
    from cvd_risk.who2019 import coefficients as port

    script = (root / 'whocvdrisk_erfc_score_v03.ado').read_text().replace('///\n', '')
    predictors = re.findall(r'replace lp_m([12])_(chd|crbv)\s*=\s*(.*?)\s+if sex==([12])', script)
    survival = re.findall(r'replace erfc_(?:chdr|strr)_m([12])\s*=\s*1-([.0-9]+)\^exp\(lp_m\d_(chd|crbv)\) if sex==([12])', script)
    baseline = unique(((m, e, SEX[int(s)]), float(value)) for m, value, e, s in survival)
    equations = {}
    for model, endpoint, expr, code in predictors:
        sex = SEX[int(code)]
        key = model, endpoint, sex
        values = tuple(map(float, re.findall(r'[+-]?\d+\.\d+', expr)))
        # The source puts diabetes before smoking and age interactions last.
        names = ['chol', 'sbp', 'diabetes', 'smoker'] if model == '1' else ['bmi', 'sbp', 'smoker']
        terms = ['age', *names, *(name + '_age' for name in names)]
        expected = dict(zip(terms, values, strict=True), s0=baseline[key])
        table = port.LAB if model == '1' else port.NONLAB
        if expected != table[ENDPOINT[endpoint]][sex]:
            raise ValueError(f'WHO slope or survival mismatch: {key}')
        equations[key] = values, baseline[key]
    if len(equations) != 8 or equations.keys() != baseline.keys():
        raise ValueError('incomplete WHO component equations')
    return equations


def _text(raw):
    # Fixed-width Stata strings can contain nonzero bytes after the terminator.
    return raw.partition(b'\0')[0].decode('ascii')


def _parameters(row, start):
    # The DTA groups by endpoint first; the port groups by lab/nonlab first.
    return tuple(row[start+i] for i in (0, 1, 4, 5, 2, 3, 6, 7))


def _calibration(root):
    data = (root / 'whocvdrisk_t10_calparms_gbd_sens0.dta').read_bytes()
    section = memoryview(data)[data.index(b'<data>')+6:data.index(b'</data>')]
    regions, countries, tables = {}, {}, {}
    for r in RECORD.iter_unpack(section):
        # Exclude seven super-regions. Read labels from the regional records,
        # not the broader gbdreg description or the port's category order.
        if r[5] <= 21 and len(_text(r[0])) > 3:
            name = _text(r[1]).lower().replace(' and ', ' ').replace('high-', 'high ')
            region = name.replace('-', '').replace(' ', '_')
            if regions.setdefault(r[5], region) != region:
                raise ValueError('inconsistent WHO region name')
            tables['region', region, SEX[r[3]], r[2]] = _parameters(r, 23)
    missing = Counter()
    for r in RECORD.iter_unpack(section):
        code = _text(r[0])
        if len(code) != 3:
            continue
        region, sex, year = regions[r[5]], SEX[r[3]], r[2]
        if (countries.setdefault(code, region) != region or
                _parameters(r, 23) != tables['region', region, sex, year]):
            raise ValueError(f'inconsistent country to region calibration: {code}')
        country = _parameters(r, 7)
        if all(x == 2**127 for x in country):  # Stata float missing, not a zero slope
            missing[code] += 1
        else:
            tables['country', code, sex, year] = country
    path = distribution('cvd-risk').locate_file('cvd_risk/who2019')
    if countries != unique((r['iso3'], r['region']) for r in read_csv(path / 'countries.csv')):
        raise ValueError('WHO country mapping differs')
    columns = [f'{model}_{endpoint}_{term}' for model in MODEL for endpoint in ('chd', 'stroke')
               for term in ('cons', 'slope')]
    unmatched = set(tables)
    for r in read_csv(path / 'recalibration.csv'):
        key = r['level'], r['code'], r['sex'], int(r['year'])
        if key not in unmatched or tuple(float(r[k]) for k in columns) != tables[key]:
            raise ValueError(f'WHO recalibration differs: {key}')
        unmatched.remove(key)
    if unmatched or len(regions) != 21:
        raise ValueError('incomplete WHO recalibration')
    print(f'WHO: 64 slopes, 8 survivals, {len(countries)} country mappings, {len(tables)} rows, '
          f'{len(tables)*len(columns)} calibration values; absent country rows: {dict(sorted(missing.items()))}')
    return {(name, sex): values for (level, name, sex, year), values in tables.items()
            if level == 'region' and year == 2017}


def _float32(x):
    return FLOAT.unpack(FLOAT.pack(x))[0]


def _score(p, model, equations, calibration, store=float):
    # whocvdrisk.ado, webversion 2: cal2_who_cvdx, NOT cvdr or cvdd.
    # The storage sensitivity rounds assigned variables only, not expression arithmetic.
    age, sbp = store(p['age'] - 60), store(p['sbp'] - 120)
    if model == '1':
        factors = (store(p['total_chol'] - 6), sbp, p['diabetes'], p['smoker'])
        offset = 0
    else:
        factors = (store(p['bmi'] - 25), sbp, p['smoker'])
        offset = 4
    terms = (age, *factors, *(age*x for x in factors))
    cal = calibration[p['region'], p['sex']]
    survival = 1.
    for endpoint in ENDPOINT:
        slopes, baseline = equations[model, endpoint, p['sex']]
        lp = 0.
        for b, x in zip(slopes, terms, strict=True):
            lp += b*x
        initial = store(1 - baseline**math.exp(store(lp)))
        loglog = store(math.log(-math.log(1-initial)))
        risk = store(1 - math.exp(-math.exp(cal[offset] + cal[offset+1]*loglog)))
        survival *= 1-risk
        offset += 2
    return 100 * store(1-survival)


def _pages(pdf):
    # On this exact Appendix 2 layout Poppler reports points; rasterize at 2 px/pt.
    boxes = subprocess.check_output(['pdftotext', '-bbox', pdf, '-'], timeout=30)
    pages = ElementTree.fromstring(boxes).findall('.//{*}page')
    for number in (*range(3, 24), *range(25, 46)):
        raw = subprocess.check_output(['pdftoppm', '-r', '144', '-singlefile', '-f', str(number),
                                       '-l', str(number), pdf], timeout=30)
        header, size, maximum, pixels = raw.split(b'\n', 3)
        width, height = map(int, size.split())
        if header != b'P6' or maximum != b'255' or len(pixels) != 3*width*height:
            raise ValueError('invalid WHO chart raster')
        legend, body = {}, []
        for word in pages[number-1].findall('{*}word'):
            if not word.text or not word.text.isdigit() or int(word.text) >= 100:
                continue
            x, y, right, bottom = (float(word.attrib[k]) for k in ('xMin', 'yMin', 'xMax', 'yMax'))
            pos = 3 * (round(y+bottom)*width + round(x+right))
            # Sample 9 pixels either side, outside the digits but inside the border.
            left, right = pixels[pos-27:pos-24], pixels[pos+27:pos+30]
            if y < 65 and x < 380:
                legend[left] = int(word.text)
            elif 85 <= y < 520:
                if left != right:
                    raise ValueError(f'ambiguous WHO cell fill on PDF page {number}')
                body.append((round(y), x, int(word.text), left))
        if (sorted(legend.values()) != [0, *PROTOCOL['bands']['who']['cuts']] or
                len(body) != (1400 if number < 24 else 700)):
            raise ValueError(f'WHO legend or grid changed on PDF page {number}')
        for _, _, displayed, color in sorted(body):
            yield displayed, legend[color]


class _Summary:
    def __init__(self):
        self.observed = hashlib.sha256()
        self.regions = set()
        self.up, self.down = Counter(), Counter()
        self.n = self.misses = self.float_over = self.float_crossings = 0
        self.max_diff = self.max_storage = 0.
        self.rounded_misses = self.color_misses = self.float_cells = 0
        self.nearest = None

    def add(self, row, p, score, stored, cell):
        self.n += 1
        self.regions.add(p['region'])
        self.observed.update(gates.encoded([row['case'], score, stored, cell]))
        diff, storage = abs(score-row['actual_pp']), abs(score-stored)
        self.max_diff, self.max_storage = max(self.max_diff, diff), max(self.max_storage, storage)
        self.misses += diff > TOL
        self.float_over += storage > TOL
        cuts = cuts_for(row['task'], p['age'])
        self.float_crossings += any((score >= c) != (stored >= c) for c in cuts)
        if cell is None:
            return
        value, band = cell
        if value != row['expected_pp']:
            raise ValueError(f"WHO grid transcription differs at cell {row['case']}")
        self.rounded_misses += math.floor(score+.5) != value
        self.float_cells += math.floor(stored+.5) != value
        self.color_misses += any((band >= c) != (value >= c) for c in cuts)
        for cut in cuts:
            if (band >= cut) != (score >= cut):
                (self.up if band >= cut else self.down)[cut] += 1
                candidate = abs(score-cut), row['case'], cut
                if self.nearest is None or candidate < self.nearest:
                    self.nearest = candidate

    def result(self, pairs, key):
        if self.n != pairs.counts[key] or len(self.regions) != 21:
            raise ValueError(f'{key}: incomplete WHO replay')
        chart = key[1] == 'chart'
        return pairs.receipt(key) | dict(observed_sha256=self.observed.hexdigest(), regions=len(self.regions),
            port_misses=self.misses, max_abs_port_pp=self.max_diff, float_over_tolerance=self.float_over,
            max_abs_float_pp=self.max_storage, float_band_changes=self.float_crossings,
            rounded_misses=self.rounded_misses if chart else '', float_cell_misses=self.float_cells if chart else '',
            color_vs_label_misses=self.color_misses if chart else '',
            **{f'{name}_{c}': counts[c] if chart else '' for c in PROTOCOL['bands']['who']['cuts']
               for name, counts in (('up', self.up), ('down', self.down))},
            closest_crossing=f'{self.nearest[1]}@{self.nearest[2]}' if self.nearest else '')


def run(root, out, rows):
    sources.who(root)
    equations, calibration = _equations(root), _calibration(root)
    cells = enumerate(_pages(root / 'mmc2.pdf'))
    pairs, groups = Bindings('who'), defaultdict(_Summary)
    for row in rows:
        key = pairs.add(row)
        if key is None:
            continue
        opts = SPECS[row['task']]['options']
        if opts['year'] != 2017 or opts['recalibration'] != 'region':
            raise ValueError('wrong WHO recalibration target')
        p = decode(row['inputs'])
        if 'total_chol' in p:
            unit = decode(row['units'])['total_chol']
            p['total_chol'] = adapters.convert('total_chol', p['total_chol'], unit, 'mmol/L')
        args = p, MODEL[opts['version']], equations, calibration
        cell = None
        if key[1] == 'chart':
            i, cell = next(cells, (None, None))
            if i != int(row['case']):
                raise ValueError('WHO chart case order differs')
        groups[key].add(row, p, _score(*args), _score(*args, store=_float32), cell)
    if next(cells, None) is not None:
        raise ValueError('unpaired WHO chart cells')
    bundle.write_csv(out / 'who.csv', (groups[k].result(pairs, k) for k in sorted(groups)))
