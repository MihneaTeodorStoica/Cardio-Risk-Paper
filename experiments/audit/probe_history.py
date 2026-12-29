# SPDX-License-Identifier: MIT
"""Bind the closed search and the translations before replaying either revision."""

import argparse
import hashlib
from pathlib import Path
import tempfile

from . import adapters, bundle, gates, probe_banks, probe_native, probe_plan, sources
from .registry import HERE, read_json

FIX = HERE / 'fixtures'
PINS = FIX / 'probe-sources.json'
SCREEN = FIX / 'probe-screen.json'
TRANSLATION = FIX / 'probe-translation.json'
SELECTION = FIX / 'probe-new-selection.json'
OBSERVED = FIX / 'probe-new.json'
LAB = 'Framingham-CVD-labs'
NUMERIC = ('order', 'edge', 'large', 'negative', 'zero', 'fraction')


def sources_reviewed():
    screen, pins = read_json(SCREEN), read_json(PINS)
    exclusions = read_json(FIX / 'probe-exclusions.json')
    before = read_json(probe_plan.BEFORE)
    if (bundle.digest(probe_plan.BEFORE) != screen['before_sha256'] or before['files'] != probe_plan.dependencies()
            or screen['design_recorded'] >= screen['queries'][0]['utc']
            or screen['closed'] < max(r['utc'] for r in screen['queries'] + screen['histories'])):
        raise ValueError('pre-search design or chronology differs')
    reviewed = screen['candidates']
    accepted = {k for k, v in reviewed.items() if v['decision'].startswith('Eligible:')}
    if (set(screen['commits']['reviewed']) != reviewed.keys() or accepted != {p['fixed'] for p in pins.values()}
            or len(pins) != len({p['repository'].lower() for p in pins.values()}) or len(screen['queries']) > 60):
        raise ValueError('new repair screen does not match the retained repositories')
    for spec in pins.values():
        repo = spec['repository']
        repo_id = hashlib.sha256(repo.lower().encode()).hexdigest()
        lead = reviewed[spec['fixed']]
        if (repo_id in exclusions['repository_sha256'] or repo_id not in screen['repository_sha256']
                or set(exclusions['commits']).intersection((spec['parent'], spec['fixed']))
                or spec['repository_snapshot']['fork'] or spec['repository_snapshot']['mirror']
                or lead['repository'] != repo or lead['first_parent'] != spec['parent']
                or spec['parent'] == spec['fixed'] or spec['scope'] != lead['decision']):
            raise ValueError(f'{repo}: previous, duplicate or unreviewed revision')
    return pins


def panels(pins):
    def panel(patch, task, native, stress=(), allowed=None, role='repair'):
        return dict(cohort='new', repository=pins[patch]['repository'], patch=patch, kind=pins[patch]['kind'],
                    role=role, field='score', native=native,
                    interface=dict(task=task, allowed=allowed or {}, omitted=(), stress=stress))

    for task in ('SCORE2', 'SCORE2-OP'):
        yield task+' access', panel('score-access', task, 'assess', NUMERIC+('null',))
        yield task+' underlying', panel('score-access', task, 'exact', role='control')
    yield 'Framingham default', panel('general-model', LAB, 'percent', NUMERIC)
    yield 'Framingham table', panel('hdl-table', LAB, 'table', NUMERIC)
    yield 'SCORE2 products', panel('age-products', 'SCORE2', 'formula', allowed={'region': ('low',)})


def arguments(panel, p, stage):
    """The same projections apply to each parent and fix, including all controls."""
    native = panel['native']
    if native in ('frs-class', 'score-class'):
        return p
    age, sex, sbp, smoker = p['age'], p['sex'], p['sbp'], p['smoker']
    tc, hdl = p['total_chol'], p['hdl_chol']
    if native in ('assess', 'exact'):
        row = dict(region=p['region'].replace('_', '-'), age=age, sex=sex, sbp=sbp,
                   totalChol=tc, hdl=hdl, smoker=bool(smoker))
        if native == 'exact':
            return row | dict(model=panel['interface']['task'])
        return row | dict(scoreMode='calc')
    if native == 'formula':
        if not float(sbp).is_integer() or p['region'] != 'low' or not 40 <= age <= 69:
            raise ValueError('unsupported SCORE2 formula request')
        return dict(gender=sex, smoker=str(smoker), sbp=str(int(sbp)), age=str(age),
                    cht=str(tc*adapters.FACTOR), hdl=str(hdl*adapters.FACTOR))
    if native == 'table':
        common = dict(age=age, systolic_bp=sbp, diabetes=bool(p['diabetes']))
        return common | dict(gender=sex.upper(), total_cholesterol=tc*adapters.FACTOR, hdl_cholesterol=hdl*adapters.FACTOR,
                             bp_treatment=bool(p['bp_treated']), smoking=bool(smoker))
    if native not in ('percent', 'points'):
        raise ValueError(f'unknown native entry point: {native}')
    return dict(age=age, systolic_bp=sbp, sex=sex, total_cholesterol=tc, hdl_cholesterol=hdl,
                smoker=bool(smoker), bp_treated=bool(p['bp_treated']), diabetic=bool(p['diabetes']))


def diagnostics(data):
    example = dict(age=61, sex='female', total_chol=230, hdl_chol=47, smoker=0, diabetes=0, sbp=124, bp_treated=0)
    center = dict(age=60, sex='female', total_chol=6/adapters.FACTOR, hdl_chol=1.3/adapters.FACTOR,
                  smoker=0, diabetes=0, sbp=120, region='low')
    items = {}

    def add(name, panel, p, *, native=None, extra=None, role='witness'):
        api = data['panels'][panel]
        entry = native or api['native']
        args = arguments(api | dict(native=entry), p, 'parent') | (extra or {})
        task = None if entry in ('frs-class', 'score-class') else api['interface']['task']
        items[name] = dict(panel=panel, task=task, role=role, native=entry, inputs=p, arguments=args)

    for task, age in [('SCORE2', 55), ('SCORE2-OP', 75)]:
        p = center | dict(age=age, sbp=185, total_chol=215, hdl_chol=52)
        add(task+' marked', task+' access', p, extra={'severeRiskFactor': True})
        add(task+' direct', task+' underlying', p, role='control')
    add('published points', 'Framingham default', example, native='points')
    add('published HDL', 'Framingham table', example)
    add('outside HDL bands', 'Framingham table', example | dict(age=40, sex='male', total_chol=180, hdl_chol=55, sbp=130), role='control')
    add('upper category cut', 'Framingham default', {'risk': 20}, native='frs-class', role='control')
    add('zero age products', 'SCORE2 products', center)
    add('unchanged category', 'SCORE2 products', {'risk': 10, 'age': 60}, native='score-class', role='control')
    return items


def certificate(data):
    stamp = probe_banks.certificate(data, arguments)
    paths = (PINS, SCREEN, TRANSLATION, HERE / 'probe_history.py', HERE / 'probe_native.py', probe_plan.BEFORE)
    return stamp | dict(files={p.name: bundle.digest(p) for p in paths}, diagnostics=diagnostics(data))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--replay', type=Path, help='verify the input-only certificate, then fetch the reviewed revisions')
    args = parser.parse_args()
    sources.environment()
    pins = sources_reviewed()
    data = probe_banks.build(panels(pins))
    stamp = certificate(data)
    with bundle.stage(args.output) as out:
        if args.replay is None:
            bundle.write_json(out / SELECTION.name, stamp)
            return
        if read_json(args.replay) != stamp:
            raise ValueError('new-repair selection or native arguments differ')
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            probe_banks.fetch(root, pins)
            results = probe_native.replay(root, pins, data, arguments, stamp['diagnostics'])
        bundle.write_json(out / OBSERVED.name, dict(selection_sha256=gates.fingerprint(stamp), **results))


if __name__ == '__main__':
    main()
