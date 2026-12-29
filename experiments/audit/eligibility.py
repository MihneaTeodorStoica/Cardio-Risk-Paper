# SPDX-License-Identifier: MIT
"""Development audit of population boundaries, not qualification for the study."""

from collections import defaultdict
from dataclasses import dataclass
import math

from . import adapters, bundle, controls, gates
from .registry import FIELDS, INVENTORY, SPECS, TASKS, unique

ESC21 = ('guideline', 'https://doi.org/10.1093/eurheartj/ehab484', '3.2.3; risk estimation recommendations')
ESC23 = ('guideline', 'https://doi.org/10.1093/eurheartj/ehad192', '4.1; Figure 3 and severe target-organ damage definition')
NICE = ('guideline', 'https://www.nice.org.uk/guidance/NG238/chapter/recommendations', 'NG238 1.1.7–1.1.9')
ACC = ('tool', 'https://tools.acc.org/ascvd-risk-estimator/default.aspx', '10-year estimator: inputs and intended use')
MESA = ('tool', 'https://mesa-nhlbi.org/researchers/tools/mesa-score-risk-calculator', 'Most appropriate age and groups')
STUDY = ('study', 'experiments/audit/protocol.json', 'tasks; limits chosen for development, not population exclusions')
S12 = ('workbook', 'https://doi.org/10.1161/CIRCULATIONAHA.123.067626',
       'Historical NIH Supplemental Tables S12.A–E, column B; see sources.json')


@dataclass(frozen=True)
class Rule:
    key: str
    source: tuple
    requirement: str
    inside: tuple = ()
    outside: tuple = ()
    missing: str = ''
    scope: str = 'population'
    interface: str = 'vector'


def _values(key, *values):
    return tuple({key: v} for v in values)


def _ages(source, lo, hi=None):
    yield Rule('age_min', source, f'Age ≥{lo} years', ({'age': lo},), ({'age': lo-1},))
    if hi is not None:
        yield Rule('age_max', source, f'Age ≤{hi} completed years', ({'age': hi},), ({'age': hi+1},))


def _ceiling(source, age, description):
    return Rule('age_ceiling', source, description, ({'age': age},), ({'age': age+1},), scope='context')


def _limits(t, source):
    # Source values, not the validator's narrower sampling bounds. Exercise
    # the stated edges and easily distinguished outliers, not float noise.
    limits = {
        'sbp': ('90–200 mmHg', (90, 200), (89, 201)),
        'total_chol': ('130–320 mg/dL', (130, 320), (129, 321)),
        'hdl_chol': ('20–100 mg/dL', (20, 100), (19, 101)),
        'bmi': ('18.5 to <40 kg/m²', (18.5, 39.9, 39.99), (18.4, 40)),
        'egfr': ('15–150 mL/min/1.73 m²', (15, 150), (14, 151)),
        'uacr': ('0.1–25000 mg/g', (0.1, 25000), (0, 25001)),
        'hba1c': ('3–15%', (3, 15), (2.9, 15.1)),
        'sdi': ('integer decile 1–10', (1, 10), (0, 5.5, 11)),
    }
    required = []
    for key, (description, inside, outside) in limits.items():
        if key not in FIELDS[t]:
            continue
        if key in SPECS[t]['optional']:
            inside += (None,)
            description += ' or missing in this equation'
        else:
            required.append({key: None})
        yield Rule(key, source, f'{key}: {description}', _values(key, *inside), _values(key, *outside), scope='input')
    yield Rule('required_measurements', source,
               'Required numeric measurements present, one missing vector element at a time',
               ({},), tuple(required), scope='input')


def _rules(t):
    info = INVENTORY[t]
    family = info['family']
    doi = 'https://doi.org/' + info['doi']
    target = ('target', doi, 'Abstract and Methods: population')
    cohort = ('cohort', doi, 'Methods: study population')
    prior = 'No previous cardiovascular disease'
    history = 'prior_cvd'
    if family == 'Framingham':
        target = ('target', info['source_url'], '2008 general CVD: population of interest')
        yield from _ages(target, 30, 74)
    elif family == 'Globorisk':
        yield from _ages(('target', doi, 'Methods: risk charts'), 40, 74)
        target = ('target', 'https://hsph.harvard.edu/research/globorisk-lab/', 'Globorisk: opening definition')
        prior = 'No previous heart attack or stroke'
        data = ('calibration', info['source_url'], 'R 1.0.2; 2015 hazards and means; sources.json and engine-controls.csv')
        yield Rule('calibration', data, 'Country has both ten-year hazards and means', ({},),
                   _values('country', 'AND', 'DMA', 'MHL', 'PSE', 'TWN', 'SSD'), scope='input')
    elif family == 'MESA':
        yield from _ages(cohort, 45, 84)
        target, prior = cohort, 'No clinically apparent CVD at baseline (Methods: study participants)'
        yield Rule('race', cohort, 'One of the four represented groups (test submitted label only)',
                   _values('race', 'white', 'african_american', 'hispanic', 'chinese'), ({'race': 'other'},))
        yield Rule('tool_age', MESA, 'Tool also describes age 85 as appropriate; not a developer response',
                   ({'age': 85},), scope='context')
        if t == 'MESA-CHD-CAC':
            model = ('equation', doi, 'Table 2: with versus without measured coronary calcium')
            yield Rule('cac', model, 'Measured calcium ≥0; missing vector element is not measured zero',
                       _values('cac', 0, 10), _values('cac', -1, None), scope='input')
            for path in ('omitted', 'null'):
                yield Rule('cac_' + path, model, 'Measured-CAC request; scalar omission or None selects the other equation',
                           ({'cac': 0},), ({'cac': None},), scope='input', interface=path)
    elif family == 'PCE':
        yield from _ages(target, 40, 79)
        prior, history = 'No clinical ASCVD', 'prior_ascvd'
        yield Rule('ldl', ACC, 'Estimator intended for LDL cholesterol <190 mg/dL; total and HDL are insufficient',
                   missing='ldl_chol')
        yield Rule('other_race', ('guideline', doi, 'Pooled Cohort Equations, recommendations 1 and 2'),
                   'Other groups: White equation may be considered; extrapolation, not a third fitted stratum',
                   _values('race', 'white', 'african_american', 'other'), scope='context')
        yield from _limits(t, ACC)
    elif family == 'PREVENT':
        yield from _ages(target, 30, 79)
        prior = 'No known ASCVD or heart failure at baseline, including for the subtype equations'
        yield from _limits(t, S12)
    elif family == 'QRISK3':
        yield from _ages(cohort, 25, 84)
        yield Rule('townsend', cohort, 'Townsend score supplied; a number cannot establish postcode linkage',
                   ({'townsend': 0.},), ({'townsend': None},), scope='input')
        yield Rule('townsend_omitted', cohort, 'Native omission supplies the default zero, not a measured value',
                   ({'townsend': 0.},), ({'townsend': None},), scope='input', interface='omitted')
        yield Rule('statin', cohort, 'No statin prescription at cohort entry', missing='statin')
        yield Rule('type1', NICE, 'No type 1 diabetes for this use; the fitted equation includes it',
                   _values('diabetes', 'none', 'type2'), ({'diabetes': 'type1'},))
        yield Rule('egfr', NICE, 'Exclude eGFR <60 mL/min/1.73 m²; a CKD flag is not an eGFR measurement', missing='egfr')
        yield Rule('albuminuria', NICE, 'No albuminuria; the CKD flag cannot establish this', missing='albuminuria')
        yield Rule('inherited_lipid', NICE, 'No familial hypercholesterolaemia or other inherited lipid disorder',
                   missing='inherited_lipid_disorder')
    elif family == 'Reynolds':
        male = t == 'Reynolds-Men'
        yield from _ages(cohort, 50 if male else 45, 79 if male else None)
        if not male:
            yield _ceiling(STUDY, 79, 'Study stops at 79, not a published upper age limit')
        yield Rule('cancer', cohort, 'Free of cancer at study entry; cohort description, not a clinical ban',
                   missing='cancer_at_entry')
        sex, other = ('male', 'female') if male else ('female', 'male')
        yield Rule('sex', target, f'Named {sex} equation; the shared function can select the other equation',
                   ({'sex': sex},), ({'sex': other},))
        if male:
            yield Rule('diabetes', target, 'Men without diabetes', ({'diabetes': 0},), ({'diabetes': 1},))
        else:
            yield Rule('hba1c', ('equation', doi, 'Model B: HbA1c term conditional on diabetes'),
                       'Women with diabetes need HbA1c; it may be absent without diabetes',
                       ({'diabetes': 1, 'hba1c': 7.}, {'diabetes': 0, 'hba1c': None}),
                       ({'diabetes': 1, 'hba1c': None},), scope='input')
    elif family == 'SCORE2':
        if t == 'SCORE2-Diabetes':
            yield from _ages(ESC23, 40)
            yield _ceiling(STUDY, 69, 'Study and port stop at 69; not a universal ESC upper exclusion')
            yield Rule('diabetes', target, 'Diabetes present (necessary, not sufficient)',
                       ({'diabetes': 1},), ({'diabetes': 0},))
            yield Rule('type2', target, 'Type 2 specifically; diabetes is only a binary flag', missing='diabetes_type')
            yield Rule('egfr', ESC23, 'Exclude eGFR <45 regardless of albuminuria; test this branch alone',
                       _values('egfr', 45, 59, 60), ({'egfr': 44},))
            yield Rule('albuminuria', ESC23, 'Exclude eGFR 45–59 with UACR 30–300 mg/g', missing='uacr')
            yield Rule('proteinuria', ESC23, 'Exclude UACR >300 mg/g regardless of eGFR', missing='uacr')
            yield Rule('microvascular', ESC23, 'Exclude microvascular disease at three or more sites',
                       missing='microvascular_sites')
            yield Rule('diagnosis_age', STUDY, 'Diagnosis cannot follow current age',
                       ({'age': 60, 'age_at_diabetes_diagnosis': 60},),
                       ({'age': 60, 'age_at_diabetes_diagnosis': 61},), scope='context')
        else:
            if t == 'SCORE2':
                yield from _ages(target, 40, 69)
            else:
                yield from _ages(target, 70)
                yield _ceiling(STUDY, 89, 'Study and port stop at 89; the publication describes ages 70 and above')
            yield Rule('diabetes', ESC21, 'No diabetes for the apparently healthy pathway; not a missing coefficient',
                       ({'diabetes': 0},), ({'diabetes': 1},))
            yield Rule('ckd', ESC21, 'No chronic kidney disease for this pathway', missing='ckd')
            yield Rule('rare_lipid', ESC21, 'No genetic or rare lipid disorder', missing='genetic_lipid_disorder')
            yield Rule('rare_bp', ESC21, 'No genetic or rare blood pressure disorder', missing='genetic_bp_disorder')
    elif t == 'SMART':
        yield Rule('manifest_disease', target, 'Stable manifest arterial disease; no original scoring route or verified age bounds')
        return
    elif t == 'SMART2':
        yield from _ages(target, 40, 80)
        absent = dict.fromkeys(adapters.DISEASE, 0)
        yield Rule('disease', target, 'At least one of CAD, cerebrovascular disease, PAD or abdominal aortic aneurysm',
                   tuple(absent | {k: 1} for k in adapters.DISEASE), (absent,))
        yield Rule('stable', target, 'Established ASCVD must be stable; duration does not establish stability',
                   missing='clinical_stability')
        return
    elif family == 'WHO':
        yield from _ages(cohort, 40, 80)
        yield _ceiling(('chart', info['source_url'], '2019 regional charts: age bands'), 74,
                       'Chart coverage ends at 70–74; separate from derivation ages')
    else:
        raise ValueError(f'no population review for {t}')
    yield Rule('history', target, prior, missing=history)


def _text(record):
    return gates.encoded(record).decode().strip()


def _request(task, sex, changes, interface):
    codes = controls.control(task, sex)
    labelled = adapters.labelled(task, tuple(codes[k] for k in FIELDS[task]))
    for k, v in changes.items():
        if interface == 'omitted' and v is None:
            del labelled[k], codes[k]
            continue
        labels = FIELDS[task][k].get('labels', ())
        codes[k] = labels.index(v) if v in labels else v
        labelled[k] = v
    wrapper = 'accepted' if adapters.normalize(task, codes) is not None else 'rejected'
    return labelled, wrapper


def _scalar(task, p):
    # Omitted keywords can select another equation or a default, unlike
    # a missing element of a vector.
    call = p | {k: p[k]*adapters.FACTOR for k in adapters.LIPIDS if k in p}
    value = float(adapters.implementation(task)(**call))
    if math.isnan(value):
        return 'rejected'
    if not 0 <= value <= 1:
        raise ValueError(f'{task}: invalid scalar response')
    if task == 'MESA-CHD-CAC' and call.get('cac') is None:
        call.pop('cac', None)
        if value != float(adapters.implementation('MESA-CHD')(**call)):
            raise ValueError('scalar MESA response differs from the no-CAC equation')
    if task == 'QRISK3' and 'townsend' not in call:
        if value != float(adapters.implementation(task)(**call, townsend=0.)):
            raise ValueError('omitted Townsend field did not select zero')
    return 'accepted'


def _classification(n, raw, wrapper):
    if not n:
        return 'allowed contrast'
    if raw == n:
        return 'implementation'
    if not raw and wrapper == n:
        return 'wrapper only'
    if not raw and not wrapper:
        return 'neither'
    return 'mixed'


class Audit:
    def __init__(self):
        self.rules = {t: unique((r.key, r) for r in _rules(t)) for t in TASKS}
        self.calls = {t: {} for t in TASKS}
        self.cases = defaultdict(list)
        for t, rules in self.rules.items():
            fixed = SPECS[t]['fixed'].get('sex')
            for key, rule in rules.items():
                if rule.missing in FIELDS[t] or (rule.missing and (rule.inside or rule.outside)):
                    raise ValueError(f'{t}/{key}: recheck input availability')
                if not rule.inside and not rule.missing and FIELDS[t]:
                    raise ValueError(f'{t}/{key}: missing positive control')
                for sex in ((fixed,) if fixed is not None else (0, 1)):
                    for side, changes in (('inside', rule.inside), ('outside', rule.outside)):
                        for delta in changes:
                            p, wrapper = _request(t, sex, delta, rule.interface)
                            token = rule.interface, _text(p)
                            call = self.calls[t].setdefault(token, dict(inputs=p, wrapper=wrapper))
                            self.cases[t, key].append((sex, side, _text(delta), call))

    def add(self, r):
        # Only standard-unit constructed probes. Never infer a port refusal
        # from a wrapper verdict or a missing developer response.
        if r['source'] not in ('boundary', 'ClinRisk 2017 C'):
            return
        call = self.calls[r['task']].get(('vector', r['inputs']))
        if call is not None and 'implementation' not in call:
            if r['wrapper'] != call['wrapper'] or r['units'] != _text(controls.units(r['task'])):
                raise ValueError('eligibility input differs from ledger')
            call.update(implementation=r['implementation'], ledger_source=r['source'], ledger_case=r['case'])

    def _complete(self, t):
        extra = []
        for (interface, _), call in self.calls[t].items():
            if 'implementation' not in call:
                if interface == 'vector':
                    extra.append(call)
                else:
                    call['implementation'] = _scalar(t, call['inputs'])
        if extra:
            scores = adapters.probe(t, [c['inputs'] for c in extra], controls.units(t))
            for call, score in zip(extra, scores, strict=True):
                call['implementation'] = 'accepted' if score is not None else 'rejected'

    def write(self, out):
        rules, probes, summary = [], [], []
        for t in TASKS:
            self._complete(t)
            groups = defaultdict(list)
            for key, r in self.rules[t].items():
                counts = {side + suffix: 0 for side in ('inside', 'outside') for suffix in
                          ('_n', '_implementation_rejected', '_wrapper_rejected')}
                for sex, side, delta, call in self.cases[t, key]:
                    counts[side + '_n'] += 1
                    for layer in ('implementation', 'wrapper'):
                        counts[side + '_' + layer + '_rejected'] += call[layer] == 'rejected'
                    probes.append(dict(task=t, rule=key, base_sex=sex, side=side, changes=delta, interface=r.interface,
                                       ledger_source=call.get('ledger_source', ''), ledger_case=call.get('ledger_case', ''),
                                       implementation=call['implementation'], wrapper=call['wrapper']))
                result = 'unavailable' if not FIELDS[t] else 'not observable' if r.missing else _classification(
                    counts['outside_n'], counts['outside_implementation_rejected'], counts['outside_wrapper_rejected'])
                basis, source, locator = r.source
                rules.append(dict(task=t, rule=key, scope=r.scope, basis=basis, requirement=r.requirement,
                                  classification=result, missing_information=r.missing, **counts, source=source, locator=locator))
                if r.scope == 'population':
                    groups[result].append(key)
                    for layer in ('implementation', 'wrapper'):
                        if counts['inside_' + layer + '_rejected']:
                            groups[layer + ' inside refusals'].append(key)
            columns = ('implementation', 'wrapper only', 'neither', 'mixed', 'not observable', 'unavailable',
                       'implementation inside refusals', 'wrapper inside refusals')
            summary.append(dict(task=t, family=INVENTORY[t]['family'],
                                **{k.replace(' ', '_'): ';'.join(groups[k]) for k in columns}))
        bundle.write_csv(out / 'eligibility-rules.csv', rules)
        bundle.write_csv(out / 'eligibility-probes.csv', probes)
        bundle.write_csv(out / 'eligibility-summary.csv', summary)
