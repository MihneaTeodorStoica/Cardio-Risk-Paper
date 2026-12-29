# SPDX-License-Identifier: MIT
"""Generate synthetic software probes without reading either target revision."""

import argparse
from collections import Counter
from itertools import combinations
import math
from pathlib import Path

from . import adapters, bundle, controls, eligibility, gates, population_spec, probe_factory, rank_sets, sampling, smart, sources, versions
from .probe_factory import PCE
from .registry import FIELDS, HERE, SPECS, TASKS

SIZE = 16
BUDGETS = (4, 5)
DESIGN = HERE / 'fixtures/probe-design.json'
BEFORE = HERE / 'fixtures/probe-before.json'
WIRE = ('conflict', 'order', 'edge', 'large', 'negative', 'zero', 'fraction', 'null', 'omit')


def _alternatives(task, profiles, values):
    if task == PCE:
        plus = [versions.acc_precision(p, x) for p, x in zip(profiles, values, strict=True)]
        yield 'Estimator Plus constants', plus
        yield 'Omnibus constants', [versions.omnibus_precision(p | {'race': 'white'} if p['race'] == 'other' else p, x)
                                   for p, x in zip(profiles, plus, strict=True)]
    elif task in ('MESA-CHD', 'MESA-CHD-CAC'):
        survival = .99963 if task == 'MESA-CHD' else .99833
        factor = math.log(round(survival, 4))/math.log(survival)
        yield 'four-place baseline survival', [-100*math.expm1(math.log1p(-x/100)*factor) for x in values]
    elif task == 'Reynolds-Women':
        yield 'SAS baseline only', [versions.reynolds_sas_baseline(x) for x in values]
    elif task == 'SMART2':
        for divisor, adjusted in ((1, False), (1, True), (10, False)):
            yield f'SBP/{divisor}; adjusted={adjusted}', [smart.sensitivity(p, divisor, adjusted) for p in profiles]
    elif task.startswith('PREVENT-') and 'hba1c' in FIELDS[task]:
        units = controls.units(task)
        rows = [adapters.normalize(task, adapters.entered(task, p, units)) for p in profiles]
        yield 'reverse HbA1c assignments', versions.old_prevent(task, rows, values)


def _targets(task, valid):
    """Finite-menu objectives from the existing local port, not developer answers."""
    bands = [(r['ages'], r['cuts']) for _, r in sampling.bands(task)]
    if task == PCE:
        bands = [((40, 79), (5, 7.5, 20))]  # Historical software categories only.
    if not bands and task not in ('MESA-CHD', 'MESA-CHD-CAC', 'SMART2', 'Reynolds-Women') and not (
            task.startswith('PREVENT-') and 'hba1c' in FIELDS[task]):
        return [], 0, 0
    raw = adapters.probe(task, list(valid.values()), controls.units(task))
    scores = {k: v for k, v in zip(valid, raw, strict=True) if v is not None}
    if not scores:
        raise ValueError(f'{task}: no interior scores for local design')
    labels = []
    for (lo, hi), cuts in bands:
        eligible = [k for k in scores if lo <= valid[k]['age'] <= hi and not (
            task == 'QRISK3' and valid[k]['diabetes'] == 'type1')]
        for cut in cuts:
            if not eligible:
                continue
            k = min(eligible, key=lambda x: abs(scores[x]-cut))
            labels.append(dict(kind='cut', objective=f'{lo}-{hi}: {cut}%', case=k, local_pp=scores[k],
                               other_pp=cut, distance_pp=abs(scores[k]-cut)))
    for name, alt in _alternatives(task, [valid[k] for k in scores], list(scores.values())):
        pairs = dict(zip(scores, map(float, alt), strict=True))
        if not all(0 <= v <= 100 for v in pairs.values()):
            raise ValueError(f'{task}: invalid sensitivity calculation')
        k = max(scores, key=lambda x: abs(scores[x]-pairs[x]))
        labels.append(dict(kind='version', objective=name, case=k, local_pp=scores[k],
                           other_pp=pairs[k], distance_pp=abs(scores[k]-pairs[k])))
    return labels, len(raw), len(raw)-len(scores)


def _descriptor(task, name, p, omitted, accepted):
    flags, edges, bins = [], [], []
    sex = p['sex']
    center = controls.control(task, int(sex == 'male'))
    for k, meta in FIELDS[task].items():
        if k in omitted or k == 'sex' or k in SPECS[task]['fixed']:
            continue
        v = p.get(k)
        if k in SPECS[task]['optional']:
            flags.append(k + (':absent' if v is None else ':present'))
        if v is None:
            level = 'null' if k in p else 'omitted'
        elif 'labels' in meta or meta['kind'] == 'flag':
            flags.append(f'{k}:{v}')
            level = v
        else:
            for side in ('low', 'high'):
                if v == meta[side]:
                    edges.append(f'{k}:{side}')
            mid = center[k]
            level = 'measured' if mid is None else (v > mid)-(v < mid)
        bins.append((k, level))
    direction = rank_sets.direction(p.get('age'), p.get('sbp'), center) if accepted else ()
    call = dict(call=name, sex=sex, flags_units=';'.join(flags) if accepted else '',
                boundary=';'.join(edges) if accepted else '', direction=direction, requires='', check='scalar')
    return call, bins


def _stress(cases, capabilities):
    # Cycle through distinct stress types before repeating one. No target
    # answer, issue example or patch classification is available here.
    buckets = {kind: [] for kind in WIRE if kind in capabilities}
    for key, case in cases.items():
        if case['kind'] not in buckets:
            continue
        cut = key.split(':')[1:]
        if case['kind'] == 'order' and cut[-1] == '0':
            continue
        if case['kind'] in ('null', 'omit', 'zero', 'negative', 'large') and (len(cut) < 2 or cut[1] not in (
                'age', 'sbp', 'total_chol', 'hdl_chol', 'bmi', 'egfr', 'hba1c', 'uacr', 'cac')):
            continue
        buckets[case['kind']].append(key)
    for kind, keys in buckets.items():
        if kind in ('large', 'negative', 'zero', 'omit', 'null'):
            preferred = {'large': 'sbp', 'negative': 'hdl_chol', 'zero': 'total_chol', 'null': 'cac', 'omit': 'cac'}[kind]
            keys.sort(key=lambda k: k.split(':')[2] != preferred)
        if kind == 'edge':
            keys.sort(key=lambda k: not (':age:' in k and k.endswith(':1')))
    for i in range(max(map(len, buckets.values()), default=0)):
        for keys in buckets.values():
            if i < len(keys):
                yield keys[i]


def _cover(task, valid, omitted, goals, n):
    """Greedy marginal coverage of pairs of predictor levels within sex."""
    targets = {kind: list(dict.fromkeys(r['case'] for r in goals if r['kind'] == kind))
               for kind in ('cut', 'version')}
    # Grid rows compete for cut and version slots only. For coverage, identical
    # state sets have identical gain, so take their first representative.
    groups, bits, masks, varied = set(), {}, {}, {}
    for k, p in valid.items():
        if ':grid:' in k and not any(k in v for v in targets.values()):
            continue
        _, levels = _descriptor(task, k, p, omitted, True)
        group = p['sex'], tuple(levels)
        if group in groups and not any(k in v for v in targets.values()):
            continue
        groups.add(group)
        mask = 0
        for pair in combinations(levels, 2):
            token = p['sex'], pair
            if token not in bits:
                bits[token] = 1 << len(bits)
            mask |= bits[token]
        masks[k] = mask
        varied[k] = sum(v != 0 for _, v in levels)
    covered, selected = 0, {}
    for slot in range(n):
        kind = ('joint', 'cut', 'version')[slot % 3]
        key = next((k for k in targets.get(kind, ()) if k not in selected), None)
        if key is None:
            kind = 'joint'
            if not masks:
                raise ValueError(f'{task}: too few distinct projected states')
            key = max(masks, key=lambda k: ((masks[k] & ~covered).bit_count(), varied[k]))
        selected[key] = kind
        covered |= masks.pop(key)
    return selected


def project(task, cases, *, allowed=None, omitted=(), stress=()):
    """Project only a declared scalar API. Never select by outputs of either revision."""
    allowed = allowed or {}
    fields = FIELDS[task]
    if (set(stress)-set(WIRE) or (set(allowed) | set(omitted))-fields.keys()
            or {'age', 'sex', 'sbp'}.intersection(omitted)):
        raise ValueError(f'{task}: unsupported interface')
    kept, valid, used, removed = {}, {}, set(), Counter()
    for k, r in cases.items():
        p = r['inputs']
        if r['kind'] != 'valid' and r['kind'] not in stress:
            removed['unsupported stress'] += 1
            continue
        if any(p.get(f) not in options for f, options in allowed.items()) or p.get('sex') not in ('male', 'female'):
            removed['API restriction'] += 1
            continue
        ident = tuple((f, p[f]) for f in fields if f in p and f not in omitted)
        if ident in used:
            removed['duplicate projection'] += 1
            continue
        used.add(ident)
        kept[k] = r
        if r['kind'] == 'valid':
            valid[k] = p
    goals, price, refusals = _targets(task, valid)
    strikes = iter(_stress(kept, stress))
    plain = _cover(task, valid, omitted, goals, SIZE)
    ordinary = iter(plain.items())
    calls, requests = [], {}
    for position in range(SIZE):
        k = next(strikes, None) if position % 2 else None
        if k is None:
            k, kind = next(ordinary)
        else:
            kind = kept[k]['kind']
        p = kept[k]['inputs']
        call, _ = _descriptor(task, k, p, omitted, kept[k]['accepted'])
        call.update(purpose=kind, accepted=kept[k]['accepted'])
        calls.append(call)
        requests[k] = p
    return dict(task=task, calls=calls, requests=requests, goals=goals, omitted=omitted, allowed=allowed,
                stress=stress, units=controls.units(task), removed=removed, candidates=len(kept),
                design_scores=price, design_refusals=refusals)


def baseline(task, allowed=None, omitted=()):
    from . import repair_banks
    return repair_banks._bank(task, allowed or {}, omitted)


def full_design(seen=None):
    spec = population_spec.build(eligibility.Audit().rules)
    for task in TASKS:
        if not FIELDS[task]:
            continue
        cases = probe_factory.catalog(task, seen)
        pool = project(task, cases)
        facts = list(probe_factory.intake(spec, task))
        yield task, cases, pool, facts


def dependencies():
    """Reproduce the pre-search certificate, not a new search or a current file inventory."""
    return {k: gates.design_identity(k, v) for k, v in _current_files().items()}


def _current_files():
    paths = ('probe_factory.py', 'probe_plan.py', 'probe_check.py', 'rank_sets.py', 'call_sets.py',
             'repair_check.py', 'repair_banks.py', 'transfer_audit.py', 'controls.py', 'versions.py',
             'probe_banks.py', 'repair_sources.py', 'fixtures/repair-sources.json', 'fixtures/repair-design.json',
             'eligibility.py', 'population_spec.py', 'population_check.py', 'port_cases.py', 'registry.py',
             'adapters.py', 'smart.py', 'sampling.py', 'sources.json', 'fixtures/repair-screen.json',
             'fixtures/probe-design.json', 'fixtures/probe-exclusions.json')
    return {k: bundle.digest(HERE / k) for k in paths}


def receipt(designs):
    from .registry import PROTOCOL
    return dict(files=dependencies(), specification=gates.fingerprint({k: PROTOCOL[k] for k in
                ('fields', 'tasks', 'bands', 'units', 'rules')}),
                tasks={t: dict(candidates=len(c), catalog_sha256=probe_factory.digest(c),
                               menu_sha256=gates.fingerprint(p), eligibility_sha256=gates.fingerprint(facts),
                               all_stress_sha256=gates.fingerprint(project(t, c, stress=WIRE)))
                       for t, c, p, facts in designs})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('task', choices=TASKS, nargs='?')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.task and not FIELDS[args.task]:
        parser.error('original SMART has no executable input specification')
    sources.environment()
    with bundle.stage(args.output) as out:
        if args.task:
            task = args.task
            cases = probe_factory.catalog(task)
            pop = population_spec.build(eligibility.Audit().rules)
            bundle.write_json(out / 'catalog.json', dict(task=task, units=controls.units(task), cases=cases))
            bundle.write_json(out / 'eligibility.json', dict(spec=pop['tasks'][task], cases=list(probe_factory.intake(pop, task))))
            for name, stress in (('valid', ()), ('stress', WIRE)):
                bundle.write_json(out / (name+'.json'), project(task, cases, stress=stress))
            sources.write_notices(out)
        else:
            bundle.write_json(out / BEFORE.name, receipt(full_design()))
            bundle.write_json(out / 'probe-replay.json', dict(
                historical_certificate_sha256=bundle.digest(out / BEFORE.name), files=_current_files()))


if __name__ == '__main__':
    main()
