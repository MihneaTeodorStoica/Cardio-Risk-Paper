# SPDX-License-Identifier: MIT
"""Machine-readable companion to the population register, not part of routing or sampling."""

from . import adapters, bundle
from .registry import FIELDS, INVENTORY, TASKS

# Avoid treating a broad disease history as interchangeable across sources.
HISTORY = {'Globorisk': 'prior_heart_attack_or_stroke', 'MESA': 'prior_clinically_apparent_cvd',
           'PREVENT': 'prior_ascvd_or_heart_failure'}


def _conditions(t, r):
    k = r.key
    if k == 'manifest_disease':
        return []  # No original SMART implementation or verified age bounds.
    if k in ('age_min', 'age_max'):
        return [('age', '>=' if k == 'age_min' else '<=', r.inside[0]['age'])]
    if k in ('sex', 'diabetes'):
        return [(k, '=', r.inside[0][k])]
    if k == 'race':
        return [('race', 'in', [p['race'] for p in r.inside])]
    if k == 'disease':
        return [(name, '=', 1) for name in adapters.DISEASE]
    if k == 'history':
        return [(HISTORY.get(INVENTORY[t]['family'], r.missing), '=', 0)]
    if k == 'ldl':
        return [('ldl_chol', '<', 190)]
    if k == 'type1':
        return [('diabetes', '!=', 'type1')]
    if k == 'type2':
        return [('diabetes_type', '=', 'type2')]
    if k == 'egfr':
        return [('egfr', '>=', 60 if t == 'QRISK3' else 45)]
    if k == 'albuminuria' and t == 'SCORE2-Diabetes':
        # Complement of 45 <= eGFR < 60 AND 30 <= UACR <= 300. Two other
        # rules independently exclude eGFR below 45 and UACR above 300.
        return [('egfr', '<', 45), ('egfr', '>=', 60), ('uacr', '<', 30), ('uacr', '>', 300)]
    if k == 'proteinuria':
        return [('uacr', '<=', 300)]
    if k == 'microvascular':
        return [('microvascular_sites', '<', 3)]
    if k in ('statin', 'albuminuria', 'inherited_lipid', 'cancer', 'ckd', 'rare_lipid', 'rare_bp', 'stable'):
        return [(r.missing, '=', int(k == 'stable'))]
    raise ValueError(f'{t}: no population predicate for {k}')


def _field(t, name):
    native = name in FIELDS[t]
    field = dict(origin='calculator' if native else 'additional')
    if name == 'diabetes_type':
        return field | dict(kind='label', values=['type1', 'type2', 'other'])
    if native and 'labels' in FIELDS[t][name]:
        labels = list(FIELDS[t][name]['labels'])
        if name == 'race':
            labels.append('other')
        return field | dict(kind='label', values=labels)
    if name in ('age', 'microvascular_sites'):
        return field | dict(kind='integer', unit='completed years' if name == 'age' else 'affected sites')
    units = {'egfr': 'mL/min/1.73 m²', 'uacr': 'mg/g', 'ldl_chol': 'mg/dL'}
    if name in units:
        return field | dict(kind='number', unit=units[name])
    return field | dict(kind='flag', unit='0=no/1=yes')


def build(register):
    spec = dict(scope='Selected source conditions only. Synthetic software checks, not for patient care. '
                      'Eligible does not imply a valid score, clinical suitability or study admission.',
                format='All rules must pass. Within each rule at least one [field, operator, value] must hold. '
                       'Use nonnegative numbers in the listed units, integer flags and exact labels. '
                       'Omitted or null is unknown. A known violation takes precedence. An unavailable rule '
                       'has no clauses and is unknown. Enter population facts only, not a calculator request.',
                tasks={})
    for t in TASKS:
        fields, rules = {}, {}
        for k, r in register[t].items():
            if r.scope != 'population':
                continue
            clauses = _conditions(t, r)
            for name, _, _ in clauses:
                if name not in fields:
                    fields[name] = _field(t, name)
            basis, source, locator = r.source
            rules[k] = dict(basis=basis, source=source, locator=locator, requirement=r.requirement, any_of=clauses)
        spec['tasks'][t] = dict(implementation='available' if FIELDS[t] else 'unavailable', fields=fields, rules=rules)
    return spec


def _inventory(spec):
    for t, entry in spec['tasks'].items():
        fields = entry['fields']
        native = [k for k, v in fields.items() if v['origin'] == 'calculator']
        extra = [k for k in fields if k not in native]
        linked = [k for k, r in entry['rules'].items() if any(name in extra for name, _, _ in r['any_of'])]
        yield dict(task=t, implementation=entry['implementation'], population_rules=len(entry['rules']),
                   native_fields=';'.join(native), needs_extra=';'.join(linked), extra_count=len(extra),
                   extra_fields=';'.join(extra))


def write(out, register):
    spec = build(register)
    bundle.write_json(out / 'population-spec.json', spec)
    bundle.write_csv(out / 'population-fields.csv', _inventory(spec))
