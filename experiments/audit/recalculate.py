# SPDX-License-Identifier: MIT
"""Repeat development cases in external engines, without counting them a second time."""

from collections import defaultdict
import hashlib
from io import BytesIO
from math import isfinite
from xml.etree import ElementTree
import zipfile

from . import adapters, bundle, engines, gates, known, readiness, sources, versions, workbook
from .comparisons import TOL, compare, cuts_for
from .registry import SPECS, TASKS, decode, read_csv, unique

RECEIPT = known.FIXTURES / 'source-replay.csv'
S12 = {'base': 17, 'uacr': 18, 'hba1c': 19, 'sdi': 20, 'full': 21}
INPUTS = ('age', 'total_chol', 'hdl_chol', 'sbp', 'diabetes', 'smoker', 'bmi', 'egfr',
          'bp_treated', 'statin', 'uacr', 'hba1c', 'sdi')
COLUMNS = {'total_cvd': 'EF', 'ascvd': 'GH', 'heart_failure': 'IJ'}


def control_scope(task, case):
    if task.startswith('Framingham-') and case.partition(':')[2] in (
            'interior', 'smoker:flip', 'diabetes:flip', 'bp_treated:flip'):
        return 'flag controls'
    if task.startswith('PREVENT-') and ':addon:' in case:
        return 'measured controls'
    return None


def _source_hash(task, engine=None):
    if engine == 'preventr':
        return gates.fingerprint(sources.PINS['preventr']['files'])
    if engine == 'who':
        return gates.fingerprint([sources.PINS['who']['files'], sources.PINS['originals']['whosupp']['sha256']])
    if task == 'PCE-2013':
        return sources.PINS['originals']['omnibus']['sha256']
    if task in TASKS[:4]:
        return engines.source_hash(task)
    return sources.PINS['originals']['nihprevent']['sha256']


def _scope(row, engine=None):
    t, src, case = row['task'], row['source'], row['case']
    if row['origin'] == 'prospective':
        return None
    if engine == 'preventr':
        return row['wrapper'] if t.startswith('PREVENT-') else None
    if engine == 'who':
        if not t.startswith('WHO-'):
            return None
        if src == 'WHO chart':
            return 'chart'
        return 'controls' if row['wrapper'] == 'accepted' else None
    if t == 'PCE-2013' and src == 'paper':
        return 'Omnibus vs Appendix 7'
    if src == 'Globorisk R 1.0.2':
        age = decode(row['inputs'])['age']
        return '40 to <75' if age < 75 else ('75 to 80' if age <= 80 else '>80 warning')
    if src == 'boundary':
        return control_scope(t, case)
    if t.startswith('Framingham-') and src in ('paper', 'FHS cached'):
        return src
    if t.startswith('PREVENT-') and src == 'S12 old labels':
        return 'worked example'
    return None


class Bindings:
    """Bind the actual IDs, inputs, units and scores before bulk redaction."""

    def __init__(self, engine=None):
        self.engine = engine
        self.hashes = defaultdict(hashlib.sha256)
        self.counts = defaultdict(int)

    def add(self, row):
        scope = _scope(row, self.engine)
        if scope is None:
            return None
        key = row['task'], scope
        self.hashes[key].update(gates.encoded([row[k] for k in (
            'source', 'case', 'inputs', 'units', 'actual_pp', 'expected_pp', 'precision', 'same_version')]))
        self.counts[key] += 1
        return key

    def receipt(self, key):
        return dict(task=key[0], scope=key[1], n=self.counts[key],
                    source_sha256=_source_hash(key[0], self.engine), paired_sha256=self.hashes[key].hexdigest())

    def verify(self, path=None):
        if path is None:
            path = known.FIXTURES / f'{self.engine}.csv' if self.engine else RECEIPT
        recorded = unique(((r['task'], r['scope']), (int(r['n']), r['source_sha256'], r['paired_sha256']))
                          for r in read_csv(path))
        actual = {k: (self.counts[k], _source_hash(k[0], self.engine), digest.hexdigest()) for k, digest in self.hashes.items()}
        if actual != recorded:
            changed = sorted(k for k in actual.keys() | recorded.keys() if actual.get(k) != recorded.get(k))
            raise ValueError(f'{path.name}: external replay cases changed for {changed}; repeat source calculations')
        return bundle.digest(path)


def _sheet(n):
    return f'xl/worksheets/sheet{n}.xml'


def _prevent(root, path, cases):
    # Sex and outcome select formula columns, not inputs. Pack independent
    # worksheets in one copy until each of its distinct inputs is exhausted.
    copies = defaultdict(dict)
    outputs = defaultdict(list)
    for model, sheet in S12.items():
        groups = defaultdict(list)
        for row, p in cases[model]:
            values = tuple(p[k] for k in INPUTS if k in p)
            if None in values:
                raise ValueError('the historical S12 worked calculator needs measured add-ons')
            outcome = SPECS[row['task']]['options']['outcome']
            column = COLUMNS[outcome][int(p['sex'] == 'male')]
            groups[values].append((row, sheet, column + '6'))
        for i, (values, targets) in enumerate(groups.items()):
            if sorted(a for _, _, a in targets) != ['E6', 'F6', 'G6', 'H6', 'I6', 'J6']:
                raise ValueError(f'{model}: incomplete or duplicate S12 sex/outcome columns')
            copies[i][_sheet(sheet)] = {f'C{j}': x for j, x in enumerate(values, 4)}
            outputs[i].extend(targets)
    with zipfile.ZipFile(BytesIO(workbook.pinned(path, 'nihprevent'))) as book:
        for i, sheets in copies.items():
            target = root / f's12-{i}.xlsx'
            workbook.prepare(book, target, sheets)
            yield target, outputs[i]


def _omnibus(root, path, cases):
    """Open the original locally, one disposable copy per published input."""
    original = root / 'omnibus.xls'
    original.write_bytes(workbook.pinned(path, 'omnibus'))
    work = root / 'omnibus'
    imported = work / 'imported'
    workbook.convert(work, [original], imported, excel_refs=True)
    jobs = {}
    with zipfile.ZipFile(imported / 'omnibus.xlsx') as book:
        for i, (row, p) in enumerate(cases):
            gender = {'male': 'M', 'female': 'F'}[p['sex']]
            race = {'white': 'WH', 'african_american': 'AA'}[p['race']]
            flags = ['Y' if p[k] else 'N' for k in ('bp_treated', 'diabetes', 'smoker')]
            values = [gender, p['age'], race, p['total_chol'], p['hdl_chol'], p['sbp'], *flags]
            target = work / f'case-{i}.xlsx'
            workbook.prepare(book, target, {_sheet(1): {f'C{n}': v for n, v in enumerate(values, 3)},
                                            _sheet(2): {}, _sheet(3): {}})
            jobs[target] = row
    dest = work / 'recalculated'
    workbook.convert(work, jobs, dest, excel_refs=True)
    for target, row in jobs.items():
        with zipfile.ZipFile(dest / target.name) as book:
            percent = workbook.number(ElementTree.fromstring(book.read(_sheet(1))), 'B13')
            fraction = workbook.number(ElementTree.fromstring(book.read(_sheet(3))), 'G29')
        if abs(percent-100*fraction) > TOL:
            raise ValueError('Omnibus percentage differs from its unrounded fraction')
        yield row, fraction


def _books(root, args, cases, session):
    if args.framingham:
        for task in engines.FHS:
            model = SPECS[task]['options']['model']
            yield from session.framingham(task, cases[model])
    if args.pce:
        yield from _omnibus(root, args.pce, cases['PCE-2013'])
    if not args.prevent:
        return
    jobs = dict(_prevent(root, args.prevent, cases))
    dest = root / 'recalculated'
    workbook.convert(root, jobs, dest)
    for path, targets in jobs.items():
        with zipfile.ZipFile(dest / path.name) as book:
            sheets = {n: ElementTree.fromstring(book.read(_sheet(n))) for n in {n for _, n, _ in targets}}
            for row, n, address in targets:
                yield row, workbook.number(sheets[n], address)


class Summary:
    def __init__(self, task, scope):
        self.task, self.scope = task, scope
        self.historical = task.startswith('PREVENT-') and SPECS[task]['options']['model'] in ('hba1c', 'full')
        self.digest = hashlib.sha256()
        self.n = self.scored = self.both = self.one = self.prior = self.prior_misses = 0
        self.current_misses = self.matched_misses = 0
        self.current_max = self.matched_max = 0.
        self.up, self.down = [], []

    def add(self, row, fraction):
        observed = None if fraction is None else 100 * fraction
        current = row['actual_pp']
        if observed is not None and not 0 <= observed <= 100:
            raise ValueError(f"{self.task}/{row['case']}: invalid reference fraction")
        self.n += 1
        self.digest.update(gates.encoded([row['case'], observed]))
        if row['source'] != 'boundary':
            self.prior += 1
            status, _ = compare(observed, row['expected_pp'], row['precision'])
            self.prior_misses += status not in ('agree', 'compatible', 'both rejected')
        if observed is None or current is None:
            self.both += observed is current
            self.one += observed is not current
            return
        self.scored += 1
        matched = current
        if self.historical:
            p = decode(row['inputs'])
            norm = adapters.normalize(self.task, adapters.entered(self.task, p, decode(row['units'])))
            matched = float(versions.old_prevent(self.task, [norm], [current])[0])
        elif self.task == 'PCE-2013':
            p = decode(row['inputs'])
            matched = versions.omnibus_precision(p, versions.acc_precision(p, current))
        if not isfinite(matched):
            raise ValueError(f"{self.task}/{row['case']}: invalid version-matched score")
        delta, residual = abs(current - observed), abs(matched - observed)
        self.current_max = max(self.current_max, delta)
        self.matched_max = max(self.matched_max, residual)
        self.current_misses += delta > TOL
        self.matched_misses += residual > TOL
        if SPECS[self.task]['bands']:
            for cut in cuts_for(self.task, decode(row['inputs'])['age']):
                if (observed >= cut) != (current >= cut):
                    direction = self.up if current >= cut else self.down
                    direction.append(f"{row['case']}@{cut}")

    def result(self, bindings):
        key = self.task, self.scope
        if self.n != bindings.counts[key]:
            raise ValueError(f'{key}: missing source calculations')
        return dict(task=self.task, scope=self.scope, n=self.n, scored=self.scored,
                    both_rejected=self.both, one_sided=self.one, prior_checked=self.prior,
                    prior_misses=self.prior_misses, current_misses=self.current_misses,
                    max_abs_current_pp=self.current_max if self.scored else '',
                    matched_basis=('Omnibus precision' if self.task == 'PCE-2013' else
                                   'reconstructed old labels' if self.historical else 'current'),
                    matched_misses=self.matched_misses, max_abs_matched_pp=self.matched_max if self.scored else '',
                    up_to_current=';'.join(self.up), down_to_current=';'.join(self.down),
                    source_sha256=_source_hash(self.task),
                    paired_sha256=bindings.hashes[key].hexdigest(), observed_sha256=self.digest.hexdigest())


def run(root, out, args, rows):
    bindings = Bindings()
    replay = args.framingham or args.globorisk or args.prevent or args.pce
    tasks = (engines.FHS if args.framingham else ()) + (engines.GLOBO if args.globorisk else ())
    if args.score2_diabetes:
        tasks += (engines.DIABETES,)
    session = engines.Engines(root, tasks, framingham=args.framingham,
                              score2_diabetes=args.score2_diabetes)
    if tasks:
        bundle.write_csv(out / readiness.RECEIPT.name, readiness.recalculate(session))
    if args.framingham:
        from . import interaction_probes
        bundle.write_csv(out / interaction_probes.BOOKS.name, interaction_probes.replay(session))
    if not replay:
        return
    patients = root / 'reference/globorisk/fixtures/patients.csv'
    r_scores = session.globorisk(patients, engines.GLOBO) if args.globorisk else {}
    cases = defaultdict(list)
    summaries = {}
    for row in rows:
        key = bindings.add(row)
        if key is None:
            continue
        if key not in summaries:
            summaries[key] = Summary(*key)
        t = row['task']
        if t in r_scores:
            value = r_scores[t].pop(row['case'])
            summaries[key].add(row, value)
        elif t == 'PCE-2013':
            cases[t].append((row, decode(row['inputs'])))
        else:
            cases[SPECS[t]['options']['model']].append((row, decode(row['inputs'])))
    if any(r_scores.values()):
        raise ValueError('unpaired Globorisk answers')
    for row, value in _books(root, args, cases, session):
        summaries[row['task'], _scope(row)].add(row, value)
    bundle.write_csv(out / RECEIPT.name, (summaries[k].result(bindings) for k in sorted(summaries)))
