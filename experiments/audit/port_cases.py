# SPDX-License-Identifier: MIT
"""Build local adapter requests from the archived development bank. No scoring imports."""

from dataclasses import dataclass

from . import check_data, population_check, rectangles

SCOPE = ('Synthetic development checks only. The wrapper tests the study input contract, not clinical '
         'eligibility. A difference from a port is not proof of a defect. Not for patient care.')
NOTICE = {'QRISK3': 'ClinRisk.md', 'SCORE2-Diabetes': 'SCORE2-Diabetes.md'}
REFUSED = 'refused'


def bank():
    controls = check_data.load('port-controls.json')
    if controls['version'] != 1 or controls['source_sha256'] != check_data.manifest()['files']['comparisons.csv']:
        raise ValueError('control bank and development evidence differ')
    return controls


def _intake(entry, facts):
    """Change one fact at a time; missing facts are not negative measurements."""
    defaults = dict(egfr=90, ldl_chol=120, diabetes_type='type2', clinical_stability=1)
    base = {k: facts[k] if k in facts else defaults.get(k, 0) for k in entry['fields']}
    yield 'complete', base
    yield 'unknown', {}
    for key, field in entry['fields'].items():
        yield f'{key}:null', base | {key: None}
        yield f'{key}:omitted', {k: v for k, v in base.items() if k != key}
        if field['kind'] == 'label':
            options = field['values']
        elif field['kind'] == 'flag':
            options = [1 - base[key]]
        else:
            options = sorted({value + offset for rule in entry['rules'].values()
                              for name, _, value in rule['any_of'] if name == key
                              for offset in (-1, 0, 1)})
        for value in options:
            if value != base[key]:
                changed = base | {key: value}
                if key == 'diabetes' and value == 0:
                    changed.pop('diabetes_type', None)
                yield f'{key}:{value}', changed
    if 'egfr' in base and 'uacr' in base:
        for egfr in (59, 60):
            for uacr in (29, 30, 300):
                yield f'egfr:{egfr}:uacr:{uacr}', base | dict(egfr=egfr, uacr=uacr)


@dataclass(frozen=True)
class Check:
    kind: str
    ids: tuple
    detail: dict


class Suite:
    def __init__(self, data, task, *, intake=False, only=None):
        if task not in data['tasks']:
            raise ValueError(f'unknown task: {task}; omit the task ID to list variants')
        entry = data['tasks'][task]
        if 'unavailable' in entry:
            raise ValueError(f"{task}: {entry['unavailable']}; no score checks")
        self.task = task
        self.tolerance = data['tolerance_pp']
        self.meta = {k: v for k, v in entry.items() if k not in ('controls', 'base')}
        self.meta.update(scope=SCOPE, conversions=data['conversions'], tolerance_pp=self.tolerance,
                         development_sha256=data['source_sha256'])
        if task in NOTICE:
            self.meta['notice'] = check_data.checked_bytes(NOTICE[task]).decode('utf-8').strip()
        if task.startswith('Framingham-'):
            self.meta['notice'] = 'Framingham Heart Study, 2008 general CVD. No endorsement. ' + entry['source_url']
        self.requests, self.expected, self.checks = {}, {}, {}
        self._index = {}
        self._units = {k: f['unit'] for k, f in entry['fields'].items()}
        self._base = entry['base']
        self._scores(entry['controls'])
        self._interactions()
        self._validation()
        spec = check_data.load('population-spec.json')
        self.meta['population'] = pop = spec['tasks'][task]
        self.meta['population_scope'] = spec['scope']
        self.meta['population_format'] = spec['format']
        if intake or (only and only.startswith('intake/')):
            for name, facts in _intake(pop, self._base):
                result = population_check.evaluate(spec, task, facts)
                units = {k: pop['fields'][k].get('unit', 'label') for k in facts}
                rid = f'{task}/intake:{name}'
                self.requests[rid] = dict(kind='intake', inputs=facts, units=units)
                self.expected[rid] = result['status']
                self._check('intake', name, rid, rules=result['rules'], missing=result['missing'])
        if only is not None:
            if only not in self.checks:
                raise ValueError(f'unknown check for {task}: {only}')
            target = self.checks[only]
            self.checks = {only: target}
            self.requests = {k: self.requests[k] for k in target.ids}
            self.expected = {k: self.expected[k] for k in target.ids}
        del self._index

    def batch(self):
        return dict(format='portcheck-v1', task=self.task, version=self.meta['version'], scope=SCOPE,
                    notice=self.meta.get('notice', ''), requests=self.requests)

    def _check(self, kind, label, *ids, **detail):
        key = f'{kind}/{label}'
        if key in self.checks:
            raise ValueError(f'duplicate check: {key}')
        self.checks[key] = Check(kind, ids, detail)

    @staticmethod
    def _key(p, u):
        # True and 1 compare equal in Python, but flags require integers on the wire.
        return tuple(sorted((k, type(v), v) for k, v in p.items())), tuple(sorted(u.items()))

    def _add(self, name, p, units, expected, *, group='validation'):
        key = self._key(p, units)
        if key in self._index:
            rid = self._index[key]
            earlier = self.expected[rid]
            if earlier != expected and (REFUSED in (earlier, expected) or abs(earlier-expected) > self.tolerance):
                raise ValueError(f'conflicting development answers: {rid} and {name}')
            return rid
        rid = f'{self.task}/{name}'
        if rid in self.requests:
            raise ValueError(f'duplicate request: {rid}')
        self._index[key] = rid
        self.requests[rid] = dict(kind='score', inputs=p, units=units)
        self.expected[rid] = expected
        self._check(group, name, rid)
        if expected != REFUSED:
            self._check('numeric', name, rid)
            # The type-1 equation is defined, but the selected NICE use excludes it.
            if self.task == 'QRISK3' and p['diabetes'] == 'type1':
                return rid
            for rule in self.meta['bands']:
                if rule['ages'][0] <= p['age'] <= rule['ages'][1]:
                    self._check('bands', name, rid, cuts=rule['cuts'])
        return rid

    def _scores(self, controls):
        pairs = []
        # Prefer the interior ID when different historical probes used identical inputs.
        for name in sorted(controls, key=lambda k: (not k.endswith(':interior'), k)):
            changes, other_units, value = controls[name]
            p = self._base | changes
            missing = name.endswith((':missing', ':required', ':diabetic_missing')) or ':absent:' in name
            rid = self._add(name, p, self._units | other_units, value,
                            group='missing' if missing else 'validation')
            if other_units:
                if len(other_units) != 1:
                    raise ValueError(f'{rid}: expected one changed unit')
                pairs.append((name, rid, next(iter(other_units))))
        for name, rid, field in pairs:
            base = f"{self.task}/{name.split(':')[0]}:interior"
            self._check('units', name, base, rid, field=field)
        if self.task == 'Reynolds-Women':
            # The ordinary center is nondiabetic and has no HbA1c to convert.
            source = self.task + '/0:diabetes:flip'
            p = self.requests[source]['inputs']
            slope, offset = self.meta['conversions']['ifcc_to_ngsp']
            other = p | {'hba1c': (p['hba1c'] - offset) / slope}
            rid = self._add('diabetic:equivalent:hba1c', other, self._units | {'hba1c': 'mmol/mol'},
                            self.expected[source])
            self._check('units', 'diabetic:equivalent:hba1c', source, rid, field='hba1c')
        if self.task.startswith('Framingham-'):
            panel, answers = check_data.load(rectangles.PANEL), check_data.load(rectangles.EXAMPLE)
            ids = {k: self._add(k, r['inputs'], r['units'], answers[k])
                   for k, r in panel['requests'].items() if r['task'] == self.task}
            for name, test in panel['rectangles'].items():
                if test['task'] == self.task:
                    self._check('interaction', name, *(ids[k] for k in test['corners']),
                                method='Framingham log cumulative hazard', product=test['product'])

    def _interactions(self):
        """Use actual four-corner controls. A two-field change alone is not an interaction test."""
        base = self._base
        first = self._index[self._key(base, self._units)]
        for rid, r in self.requests.items():
            p = r['inputs']
            if r['units'] != self._units or self.expected[rid] == REFUSED:
                continue
            changes = [k for k in p if p[k] != base[k]]
            if len(changes) != 2 or (self.task.startswith('Framingham-') and 'sex' not in changes):
                continue
            # Retain exact endpoints, not their immediately adjacent floats.
            if rid.endswith((':+1', ':-1')):
                continue
            singles = [self._index.get(self._key(base | {k: p[k]}, self._units)) for k in changes]
            if all(self.expected.get(k, REFUSED) != REFUSED for k in singles):
                self._check('interaction', rid.split('/', 1)[1], first, *singles, rid,
                            method='difference of differences (pp)', fields=changes)

    def _validation(self):
        p, u = self._base, self._units
        for k, field in self.meta['fields'].items():
            null = p | {k: None}
            expected = REFUSED
            if k in self.meta['optional']:
                expected = self.expected[self._index[self._key(null, u)]]
            self._add(f'null:{k}', null, u, expected, group='missing')
            self._add(f'omitted:{k}', {j: v for j, v in p.items() if j != k},
                      {j: v for j, v in u.items() if j != k}, expected, group='missing')
            self._add(f'no-unit:{k}', p, {j: v for j, v in u.items() if j != k}, REFUSED, group='units')
            self._add(f'bad-unit:{k}', p, u | {k: 'unsupported'}, REFUSED, group='units')
            invalid = {'category': 'unlisted', 'flag': True, 'integer': '42', 'continuous': '1.0'}[field['kind']]
            self._add(f'bad-type:{k}', p | {k: invalid}, u, REFUSED)
            if field['kind'] == 'integer':
                self._add(f'fractional:{k}', p | {k: p[k] + .5}, u, REFUSED)
        for k, value in self.meta['fixed'].items():
            opposite = ('male' if value == 'female' else 'female') if k == 'sex' else 1 - value
            self._add(f'fixed:{k}', p | {k: opposite}, u, REFUSED)
        self._add('no-units', p, {}, REFUSED, group='units')
        self._add('extra-field', p | {'unexpected': 1}, u | {'unexpected': '0/1'}, REFUSED)
        if self.task == 'Reynolds-Women':
            self._add('nondiabetic:measured:hba1c', p | {'hba1c': 7.}, u, REFUSED, group='missing')
            self._add('diabetic:omitted:hba1c', {k: v for k, v in (p | {'diabetes': 1}).items() if k != 'hba1c'},
                      {k: v for k, v in u.items() if k != 'hba1c'}, REFUSED, group='missing')
