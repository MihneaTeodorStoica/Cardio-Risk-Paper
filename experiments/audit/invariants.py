# SPDX-License-Identifier: MIT
"""Development checks that require a specification but no numerical reference answer."""

from collections import Counter

from . import adapters, bundle, controls, faults, relations, transfer
from .comparisons import TOL, compare
from .registry import FIELDS, TASKS, decode


def _panel(inputs):
    keys, requests = {}, {}
    for sex, label in enumerate(('female', 'male')):
        base = {k: values[1] for k, values in relations.LIMITS.items()}
        base.update(dict.fromkeys(relations.FLAGS, 0), sex=label)
        for suffix, delta in relations.calls():
            id_ = f'{sex}:{suffix}'
            alt = suffix.startswith('equivalent:')
            key = ('unit pair' if alt else transfer.BOOK, id_)
            row = inputs[key]
            p, units = decode(row['inputs']), decode(row['units'])
            expected = controls.units(faults.LAB)
            if alt:
                expected[suffix.split(':')[1]] = 'mmol/L'
            if p != base | delta or units != expected:
                raise ValueError(f'not the specified change: {id_}')
            keys[id_] = key
            requests[id_] = dict(inputs=p, units=units)
    return keys, dict(task=faults.LAB, requests=requests, tolerance_pp=TOL, source=relations.SOURCE,
                      scope='Synthetic implementation checks only. Not a risk calculator or clinical assessment. '
                            'Agreement with these relationships does not establish correct scores.',
                      instructions='For --check send a JSON object mapping every request ID to an unrounded percentage '
                                   'or the string refused. Sex prefixes are 0 female and 1 male. No patient data.')


def outcomes(keys, scores):
    return relations.evaluate({name: scores[key] for name, key in keys.items()}, TOL)


def flagged(results):
    return {k for k, result in results.items() if result == 'alarm'}


def lipid(out, inputs, singles, trials):
    keys, panel = _panel(inputs)
    bundle.write_json(out / 'relation-panel.json', panel)
    bundle.write_json(out / 'relation-example.json', {name: singles['clean'][k] for name, k in keys.items()})
    results = {name: outcomes(keys, scores) for name, scores in singles.items()}
    if set(results['clean'].values()) != {'pass'}:
        raise ValueError('unsatisfied Framingham baseline relation')
    bundle.write_csv(out / 'relation-checks.csv', (
        dict(sex=sex, kind=kind, test=test, **{name: data[sex, kind, test] for name, data in results.items()})
        for sex, kind, test in results['clean']))
    summary = []
    for name, data in results.items():
        alarms = Counter(k[1] for k in flagged(data))
        original = [trials[name][k] for k in keys.values()] if name != 'clean' else []
        summary.append(dict(state=name, calls=len(keys), original_alarms=original.count('detected'),
                            relations=len(data), alarms=alarms.total(), blocked=list(data.values()).count('blocked'),
                            unresolved=list(data.values()).count('unresolved'),
                            **{k: alarms[k] for k in ('acceptance', 'units', 'direction', 'relative', 'shape', 'combined')}))
    bundle.write_csv(out / 'relation-summary.csv', summary)
    return keys, results


def _status(expected, observed):
    metadata = ('status', 'task', 'endpoint', 'horizon_years')
    if any(expected[k] != observed[k] for k in metadata):
        return 'alarm'
    left, right = expected['risk_percent'], observed['risk_percent']
    if expected['status'] != 'ok':
        return 'pass' if left is None and right is None else 'alarm'
    return 'pass' if compare(left, right, 'full')[0] == 'agree' else 'alarm'


def _record(t, kind, case, result, *, injected=False):
    return dict(task=t, kind=kind, case=case, injected=int(injected), result=result)


def _batch_checks(tasks):
    batches = []
    for task in tasks:
        p = controls.control(task)
        minimum = p | {'age': FIELDS[task]['age']['low']}
        missing = {k: v for k, v in p.items() if k != 'age'}
        records = [dict(task=task, **r) for r in (p, minimum, missing)]
        single = [adapters.route([r])[0] for r in records]
        if [r['status'] for r in single] != ['ok', 'ok', 'invalid_input']:
            raise ValueError(f'{task}: batch check lacks its specified single-call controls')
        batches.append((records, single))
    # Interleave tasks; repeat an accepted call after a refusal. Compare each
    # position with a singleton, not just one batch with a second batch.
    mix = [(r[i], s[i], label) for i, label in enumerate(('interior', 'minimum age', 'age missing'))
           for r, s in batches]
    mix.extend((r[0], s[0], 'duplicate') for r, s in batches)
    for kind, sequence in (('interleaved', mix), ('reversed', mix[::-1])):
        actual = adapters.route([r for r, _, _ in sequence])
        for (_, single, case), result in zip(sequence, actual, strict=True):
            yield _record(single['task'], kind, case, _status(single, result))
        if kind == 'interleaved':
            for i, task in enumerate(tasks):
                swapped = actual[len(tasks)+i], actual[i]
                verdict = 'alarm' if any(_status(s, v) == 'alarm' for s, v in
                                         zip(batches[i][1][:2], swapped, strict=True)) else 'pass'
                yield _record(task, 'swapped outputs', 'interior vs minimum age', verdict, injected=True)


def _other_checks():
    tasks = [t for t in TASKS if FIELDS[t]]
    yield from _batch_checks(tasks)
    for t in tasks:
        base = {}
        for name, p, units, _ in controls.probes(t):
            sex = name.split(':')[0]
            if name.endswith(':interior'):
                base[sex], = adapters.probe(t, [p], units)
            elif ':equivalent:' in name:
                alt, = adapters.probe(t, [p], units)
                result = 'pass' if compare(alt, base[sex], 'full')[0] == 'agree' else 'alarm'
                yield _record(t, 'units', name, result)
    # Cook defines diaba1c = 0 without diabetes. The study wrapper would
    # refuse a non-null HbA1c in this case, so use the raw interface only.
    t = 'Reynolds-Women'
    p = adapters.labelled(t, adapters.normalize(t, controls.control(t)))
    for dm in (0, 1):
        low, high = adapters.probe(t, [p | dict(diabetes=dm, hba1c=x) for x in (3, 15)], controls.units(t))
        if low is None or high is None:
            result = 'blocked'
        else:
            holds = low < high if dm else abs(high-low) <= TOL
            result = 'pass' if holds else 'alarm'
        yield _record(t, 'conditional HbA1c', 'increasing' if dm else 'invariant', result)


def write(out):
    bundle.write_csv(out / 'route-relations.csv', _other_checks())
