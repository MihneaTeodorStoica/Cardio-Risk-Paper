# SPDX-License-Identifier: MIT
"""Read upstream evidence as known cases, never as newly collected observations."""

from dataclasses import dataclass
from math import isfinite
import re

from . import gates, sources, worked
from .controls import units
from .registry import FIELDS, HERE, SPECS, TASKS, decode, read_csv, read_json, unique

FIXTURES = HERE / 'fixtures'
REQUIRED = read_json(FIXTURES / 'counts.json')
EXAMPLES = read_json(FIXTURES / 'score2-examples.json')


@dataclass
class Batch:
    task: str
    source: str
    authority: str
    precision: str
    cases: list  # (case ID, typed source input, expected percent or None for rejection)
    same_version: bool = True
    mmol: bool = False
    note: str = ''
    years: list | None = None

    @property
    def units(self):
        return units(self.task, self.mmol)


def _index(records):
    return unique((p['id'], p) for p in records)


def joined(patients, results):
    left, right = _index(patients), _index(results)
    if left.keys() != right.keys():
        raise ValueError('unpaired reference IDs')
    for key, p in left.items():
        yield key, p, right[key]


def _json_pairs(folder, prefix):
    data = read_json(folder / (prefix + '_patients.json'))
    lines = (folder / (prefix + '_results.jsonl')).read_text().splitlines()
    if 'fields' not in decode(lines.pop(0)):
        raise ValueError('missing source metadata')
    return joined(data, (decode(s) for s in lines if s.strip()))


def _source(t, data):
    values = {}
    for k, f in FIELDS[t].items():
        x = data[k + '_mgdl'] if k + '_mgdl' in data else data[k]
        if 'labels' in f:
            if x not in f['labels'] and not (k == 'country' and x == 'SSD'):
                raise ValueError(f'{t}: unexpected category {k}={x}')
            values[k] = x
        elif x in ('', None):
            if k not in SPECS[t]['optional']:
                raise ValueError(f'{t}: incomplete source case')
            values[k] = None
        else:
            v = float(x)
            if not isfinite(v) or (f['kind'] == 'flag' and v not in (0, 1)):
                raise ValueError(f'{t}: invalid source value {k}={x}')
            values[k] = int(v) if v.is_integer() else v
    return values


def _charts(path, task):
    esc = task.startswith('SCORE2')
    spec = SPECS[task]
    for i, r in enumerate(read_csv(path)):
        if esc:
            if r['variant'] != spec['implementation']:
                continue
            hdl = 1.4 if r['sex'] == 'female' else 1.2
            x = float(r['nonhdl_band'].split('-')[0]) + .5
            p = dict(hdl_chol=hdl, total_chol=x+hdl, diabetes=0)
        else:
            if r['version'] != spec['options']['version']:
                continue
            if r['version'] == 'lab':
                b = ['<4', '4-4.9', '5-5.9', '6-6.9', '>=7'].index(r['x_band'])
                p = dict(total_chol=3.5+b, diabetes=int(r['diabetes']))
            else:
                b = ['<20', '20-24', '25-29', '30-35', '>=35'].index(r['x_band'])
                p = dict(bmi=17.5+5*b)
        sb = {'<120': 110, '>=180': 190}.get(r['sbp_band'])
        p.update(sbp=sb or int(r['sbp_band'].split('-')[0])+10,
                 age=int(r['age_band'].split('-')[0])+2.5, sex=r['sex'],
                 smoker=int(r['smoker']), region=r['region'])
        yield i, _source(task, p), int(r['risk_pct'])


def diabetes(root):
    t = 'SCORE2-Diabetes'
    graphic = EXAMPLES[t]
    figure = []
    for group in graphic['profiles']:
        for region, pair in zip(graphic['regions'], group['percent'], strict=True):
            for sex, value in zip(('male', 'female'), pair, strict=True):
                p = dict(graphic['common'], **group['factors'], region=region, sex=sex)
                figure.append((len(figure), _source(t, p), value))
    cached = [(i, _source(t, p), p['expected'])
              for i, p in enumerate(read_json(FIXTURES / 'examples.json')['Appendix2'])]
    form = []
    for i, p, a in _json_pairs(root / 'reference/score2/fixtures', 'uprevent_diabetes'):
        value = a['risk10']
        if value is None and (p['age'] >= 55 or 'higher or equal to 55' not in a['notes']):
            raise ValueError(f'{i}: uncharacterized U-Prevent rejection')
        form.append((i, _source(t, dict(p, diabetes=1)), None if value is None else float(value.removesuffix('%'))))
    return (Batch(t, 'graphical abstract', 'paper', '0.1', figure, mmol=True, note=graphic['locator']),
            Batch(t, 'Appendix 2 cached', 'workbook', 'full', cached, mmol=True, note='cached B13, not a recalculation'),
            Batch(t, 'U-Prevent Diabetes', 'display', '0.1', form, mmol=True, note='captured form ages 55–90'))


def workbook_cases(batches):
    observed = unique((r['case'], r) for r in read_csv(FIXTURES / 'diabetes-workbook.csv'))
    cases = []
    for prefix, batch in zip(('figure', 'cached', 'form'), batches, strict=True):
        for i, p, expected in batch.cases:
            if expected is None:
                continue
            key = f'{prefix}:{i}'
            row = observed.pop(key)
            if row['inputs_sha256'] != gates.fingerprint(p):
                raise ValueError(f'{key}: workbook inputs differ')
            cases.append((key, p, float(row['percent'])))
    if observed or len(cases) != REQUIRED['SCORE2-Diabetes']['Appendix 2 recalculated']:
        raise ValueError('incomplete Appendix 2 pairing')
    return cases


def published():
    examples = read_json(FIXTURES / 'examples.json')
    for task, events in examples.items():
        if task == 'Appendix2':
            continue
        cases = [(i, _source(task, p), p['expected']) for i, p in enumerate(events)]
        yield Batch(task, 'paper', 'paper', '0.1', cases, mmol=task == 'SCORE2-Diabetes',
                    note='Results prose' if task == 'SCORE2-Diabetes' else 'published example; printed constants')


def framingham(ref):
    for t in TASKS[:2]:
        cases = [(i, _source(t, p), 100*float(p['risk'])) for i, p in enumerate(read_csv(
            ref / 'framingham/fixtures/spreadsheet_examples.csv')) if p['model'] == SPECS[t]['options']['model']]
        yield Batch(t, 'FHS cached', 'workbook', 'full', cases, note='cached fraction ×100')


def globorisk(ref):
    for t in TASKS[2:4]:
        folder = ref / 'globorisk/fixtures'
        if 'package_version: 1.0.2' not in (folder / 'VERSION').read_text():
            raise ValueError('Globorisk version differs')
        cases, years = [], []
        for i, p, result in joined(read_csv(folder / 'patients.csv'), read_csv(folder / 'reference.csv')):
            if int(p['horizon']) != 10:
                continue
            value = result[SPECS[t]['options']['version']]
            if (value == '') != (p['country'] == 'SSD'):
                raise ValueError('unexpected missing Globorisk reference')
            cases.append((i, _source(t, p), 100*float(value) if value else None))
            years.append(int(p['year']))
        yield Batch(t, 'Globorisk R 1.0.2', 'developer code', 'full', cases, mmol=True, years=years,
                    note='matched country/year; extended ages stress only; SSD missing means')


def _mesa_displays(path):
    """Read the fixed, literal test vectors only. Do not execute R or call the service."""
    text = path.read_text(encoding='utf-8').split('ref <- data.frame(', 1)[1].split('\n)', 1)[0]
    vectors = unique((name, decode('[' + items + ']'))
                     for name, items in re.findall(r'(\w+) = c\(([^()]*)\)', text))
    fields = ('sex', 'age', 'race', 'dm', 'smk', 'fh', 'tc', 'hdl', 'sbp', 'lip', 'htn', 'cac',
              'with_cac', 'without_cac')
    races = {1: 'white', 2: 'chinese', 3: 'african_american', 4: 'hispanic'}
    for i, row in enumerate(zip(*(vectors[k] for k in fields), strict=True), 1):
        sex, age, race, dm, smk, fh, tc, hdl, sbp, lip, htn, cac, with_cac, without_cac = row
        p = dict(sex={'m': 'male', 'f': 'female'}[sex], age=age, race=races[race], diabetes=dm,
                 smoker=smk, family_history=fh, total_chol=tc, hdl_chol=hdl, sbp=sbp, lipid_meds=lip,
                 bp_meds=htn, cac=cac)
        yield i, p, {'cac_riskscore': with_cac, 'nocac_riskscore': without_cac}


def mesa(root):
    ref = root / 'reference'
    archive = list(_mesa_displays(root / sources.MESA_DISPLAYS))
    figure = read_json(FIXTURES / 'mesa.json')
    manual = read_json(ref / 'mesa/fixtures/manual_entry_mesa_nhlbi.json')
    if manual['results'] or any(manual['entered'].values()):
        raise ValueError('MESA input-only source changed')
    patients = _index(manual['patients'])
    for task, key in (('MESA-CHD', 'nocac_riskscore'), ('MESA-CHD-CAC', 'cac_riskscore')):
        # Project onto the task fields: no CAC column vs a measured zero.
        case, profile = figure['case'], _source(task, figure['inputs'])
        yield Batch(task, 'MESA Figure 2', 'paper', '0.1', [(case, profile, figure['figure_percent'][key])],
                    note='published screenshot; hidden precision unknown')
        later = [(r['case'], _source(task, r['inputs']), r['figure_percent'][key]) for r in figure['figure6']]
        yield Batch(task, 'MESA Figure 6', 'paper', '0.1', later, False,
                    note='Blaha 2016 Figure 6; calculator build unspecified')
        yield Batch(task, 'MESA archived displays', 'display', '0.1',
                    [(i, _source(task, p), values[key]) for i, p, values in archive], False,
                    note='secondary Coronary Age service displays; unknown build, not a new query')
        checks = [(case, profile, worked.mesa(task, profile))]
        checks.extend((i, p, worked.mesa(task, p)) for i, p, _ in later)
        outside = []
        for i, patient in patients.items():
            p = _source(task, dict(patient, family_history=patient['family_history_heart_attack']))
            if 45 <= p['age'] <= 84:
                checks.append((i, p, worked.mesa(task, p)))
            else:
                outside.append((i, p, None))
        yield Batch(task, 'MESA Table 2', 'independent port', 'full', checks,
                    note='independent arithmetic at printed precision; not a developer score')
        yield Batch(task, 'MESA age stress', 'none', 'none', outside, False,
                    note='outside 45–84; no calculator result in manual file')


def prevent_examples(ref):
    folder = ref / 'prevent/fixtures'
    worked = unique((r['model'], r) for r in read_csv(folder / 'worked_examples.csv') if r['years'] == '10')
    for t in TASKS[7:22]:
        opts = SPECS[t]['options']
        model = opts['model']
        row = worked[model]
        cases = [(sex, _source(t, dict(row, sex=sex)), 100*float(row[opts['outcome'] + '_' + sex]))
                 for sex in ('female', 'male')]
        yield Batch(t, 'S12 old labels', 'workbook', 'full', cases, model not in ('hba1c', 'full'),
                    note='historical terms; fraction ×100')


def prevent(ref):
    aha = list(_json_pairs(ref / 'prevent/fixtures', 'aha'))
    for example in prevent_examples(ref):
        yield example
        t = example.task
        opts = SPECS[t]['options']
        model = opts['model']
        cases = []
        for i, p, result in aha:
            used = {'base equations': 'base', 'equations that included UACR': 'uacr',
                    'equations that included HbA1C': 'hba1c', 'full equations': 'full'}[result['other']['equations']]
            if used == model:
                key = {'ascvd': 'ascvd10', 'total_cvd': 'cvd10', 'heart_failure': 'hf10'}[opts['outcome']]
                cases.append((i, _source(t, dict(p, sdi=None)), float(result[key].removesuffix('%'))))
        if cases:
            yield Batch(t, 'AHA ZIP blank', 'display', '0.1', cases, note='known display; no measured SDI')


def batches(root, smart_cases):
    ref = root / 'reference'
    yield from published()
    yield from framingham(ref)
    yield from globorisk(ref)
    yield from mesa(root)
    folder = ref / 'pce/fixtures'
    cases = [(i, _source('PCE-2013', p), 100*float(result['risk'])) for i, p, result in joined(
        read_csv(folder / 'patients.csv'), read_csv(folder / 'acc_reference.csv'))]
    yield Batch('PCE-2013', 'ACC constants', 'developer code', 'full', cases, False,
                note='ACC precision versus printed constants')
    yield from prevent(ref)
    for t in TASKS[23:25]:
        male = t == 'Reynolds-Men'
        paper, sas = [], []
        for i, r in enumerate(read_csv(ref / 'reynolds/fixtures/cook_sas_worked_examples.csv')):
            if (r['sex'] == 'male') != male:
                continue
            p = _source(t, dict(r, age=65 if male else 50, smoker=int(not male), diabetes=0,
                                sbp=130 if male else 155, total_chol=205 if male else 240,
                                hdl_chol=45 if male else 35, hba1c=None))
            _, cook, hybrid = worked.reynolds(p)
            if (worked.interval(cook, float(r['sas']), .0001)[0] != 'compatible' or
                    (not male and worked.interval(hybrid, float(r['sas_printed_s0']), .0001)[0] != 'compatible')):
                raise ValueError(f'{t} case {i}: cached Cook arithmetic differs')
            paper.append((i, p, float(r['printed'])))
            sas.append((i, p, float(r['sas'])))
        yield Batch(t, 'paper', 'paper', '0.1', paper, note='printed coefficient precision')
        yield Batch(t, 'Cook SAS', 'independent port', '0.0001', sas, male,
                    note='cached arithmetic from Cook statements, not SAS execution' +
                         ('' if male else '; different baseline and coefficient precision'))
    folder = ref / 'score2/fixtures'
    for t in ('SCORE2', 'SCORE2-OP'):
        publication = EXAMPLES[t]
        cases = [(i, _source(t, dict(publication['common'], sex=sex, region=region)), value)
                 for i, (sex, region, value) in enumerate(publication['cases'])]
        op = t == 'SCORE2-OP'
        yield Batch(t, 'Methods Table 3' if op else 'paper', 'paper', '0.01' if op else '0.1',
                    cases, not op, mmol=True, note=publication['locator'])
        yield Batch(t, 'ESC chart', 'chart', 'chart', list(_charts(folder / 'esc2021_charts.csv', t)),
                    mmol=True, note='inferred midpoints and sex-specific HDL; compare integer cells only')
    dm = diabetes(root)
    yield from dm
    yield Batch('SCORE2-Diabetes', 'Appendix 2 recalculated', 'workbook', 'full', workbook_cases(dm),
                mmol=True, note='B13 after clearing formula caches and recalculating in LibreOffice; known inputs only')
    for rnd in (1, 2):
        cases = [(i, p, val) for r, i, _, p, val in smart_cases if r == rnd]
        yield Batch('SMART2', f'U-Prevent {rnd}', 'display', '0.1', cases,
                    note='known European display; informed extra centering')
    yield from who(ref)


def who(ref):
    for t in TASKS[-2:]:
        yield Batch(t, 'WHO chart', 'chart', 'chart', list(_charts(ref / 'who2019/fixtures/charts.csv', t)),
                    mmol=True, note='inferred midpoints; integer cells only')
