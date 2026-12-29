# SPDX-License-Identifier: MIT
"""Project existing synthetic development controls into a portable regression test bank."""

from . import bundle, controls
from .comparisons import TOL
from .registry import FIELDS, INVENTORY, PROTOCOL, SPECS, TASKS, decode


def _entry(task):
    info, spec = INVENTORY[task], SPECS[task]
    meta = {k: info[k] for k in ('version', 'correction', 'doi', 'limitations', 'source_url')}
    if not spec['implementation']:
        return meta | dict(unavailable=info['implementation'])
    units = controls.units(task)
    fields = {k: dict(f, unit=units[k]) for k, f in FIELDS[task].items()}
    fixed = {k: fields[k]['labels'][v] if 'labels' in fields[k] else v for k, v in spec['fixed'].items()}
    return meta | dict(fields=fields, fixed=fixed, optional=spec['optional'], rules={k: PROTOCOL['rules'][k] for k in spec['rules']},
                       options=spec['options'], endpoint=spec['endpoint'], horizon_years=spec['horizon_years'],
                       bands=[PROTOCOL['bands'][name] for name in spec['bands']],
                       comparator=('ClinRisk 2017 C (shared coefficients; no eligibility validator)'
                                   if task == 'QRISK3' else 'cvd-risk 2.1.2 (port, not developer evidence)'),
                       controls={})


class Recorder:
    """Use the wrapper decision, never the raw port's score on an excluded input."""

    def __init__(self):
        self.tasks = {t: _entry(t) for t in TASKS}

    def add(self, row):
        task, key = row['task'], row['case']
        entry = self.tasks[task]
        if 'unavailable' in entry:
            return
        x, units = decode(row['inputs']), decode(row['units'])
        if key.endswith(':interior') and 'base' not in entry:
            entry['base'] = x
        if row['wrapper'] == 'rejected':
            value = 'refused'
        else:
            value = row['expected_pp'] if task == 'QRISK3' else row['actual_pp']
            if (task == 'QRISK3' and row['source'] != 'ClinRisk 2017 C') or value is None or not 0 <= value <= 100:
                raise ValueError(f'{task}/{key}: missing development comparator')
        # The base and standard units are identical across most calls. Keep the
        # original case ID, including on the two sides of a floating-point edge.
        changed = {k: v for k, v in x.items() if v != entry['base'][k]}
        other = {k: v for k, v in units.items() if v != entry['fields'][k]['unit']}
        entry['controls'][key] = [changed, other, value]

    def write(self, out):
        bundle.write_json(out / 'port-controls.json', dict(
            version=1, tolerance_pp=TOL, conversions=PROTOCOL['units'], tasks=self.tasks,
            source='Synthetic controls in comparisons.csv; no published examples, service answers or new scores.',
            source_sha256=bundle.digest(out / 'comparisons.csv')))
