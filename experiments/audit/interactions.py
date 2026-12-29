# SPDX-License-Identifier: MIT
"""Paired development perturbations. Never change a source, calculator or study comparison."""

from collections import Counter, defaultdict
from itertools import combinations

from . import adapters, budgets, bundle, faults, gates, invariants, lipid_check, transfer, versions
from .comparisons import TOL, cuts_for
from .registry import HERE, decode, read_csv, read_json, unique

DESIGN = HERE / 'fixtures/verification-design.json'
OUTPUTS = {'cap at 30', 'early tenth', 'fraction as percent', 'omit age by pressure'}


def _output(name, value, p):
    if name == 'cap at 30':
        return min(value, 30.)
    if name == 'early tenth':
        return versions.rounded(value)
    if name == 'fraction as percent':
        return value/100
    return transfer._omit_interaction(value, p)


def _change(p, units, operations):
    for name in operations:
        if name in OUTPUTS:
            continue
        if name in ('exclude 30', 'exclude 74'):
            if p['age'] == int(name.split()[1]):
                return None
        elif name == 'require UACR':
            if p['uacr'] is None:
                return None
        elif name in faults.LIPID_FAULTS:
            p = faults._lipid_input(name, p, units)
        else:
            p = transfer._input(name, p, units)
    return p


class Panel:
    def __init__(self, task, entries, bound):
        self.task = task
        self.rows = unique(entries)
        self.clean = {k: r['actual_pp'] for k, r in self.rows.items()}
        self.inputs = {k: decode(r['inputs']) for k, r in self.rows.items()}
        self.units = {k: decode(r['units']) for k, r in self.rows.items()}
        self.bound = bound
        self.cache = {(r['units'], tuple(self.inputs[k].items())): self.clean[k] for k, r in self.rows.items()}

    def run(self, operations):
        # Do not rescore an unchanged input, or rerun an input change already
        # seen with a different output error.
        queue, changed = defaultdict(dict), {}
        for k, p in self.inputs.items():
            q = _change(p, self.units[k], operations)
            if q is None:
                continue
            units = self.rows[k]['units']
            token = units, tuple(q.items())
            changed[k] = token, q
            if token not in self.cache:
                queue[units][token] = q
        for units, by_token in queue.items():
            values = adapters.probe(self.task, list(by_token.values()), decode(units))
            self.cache.update(zip(by_token, values, strict=True))
        scores = dict.fromkeys(self.rows)
        outputs = [name for name in operations if name in OUTPUTS]
        for k, (token, p) in changed.items():
            value = self.cache[token]
            if value is not None:
                for name in outputs:
                    value = _output(name, value, p)
            scores[k] = value
        trials = {k: transfer._trial(self.task, '', k, row, scores, self.bound)['result']
                  for k, row in self.rows.items()}
        return scores, trials


def _changed(a, b):
    if a is None or b is None:
        return a is not b
    return abs(a-b) > TOL


def _offset(clean, a, b, joint):
    if None in (a, b, joint):
        return 'refusal'
    left, right, residual = a-clean, b-clean, abs(joint-clean)
    small = min(abs(left), abs(right))
    if left*right >= 0 or small <= TOL:
        return 'other'
    if residual <= TOL:
        return 'cancelled'
    return 'partial' if small-residual > TOL else 'opposed'


def _effect(a, b, joint):
    if None in (a, b, joint):
        return 'unresolved'
    if joint:
        return 'retained' if a or b else 'new'
    if a or b:
        return 'lost both' if a and b else 'lost one'
    return 'quiet'


def _alarm(outcomes):
    if 'detected' in outcomes:
        return True
    if 'baseline flag' in outcomes or 'indeterminate' in outcomes:
        return None
    return False


def _band(base, value, cut):
    if value is None:
        return 'refused'
    if (base >= cut) == (value >= cut):
        return 'same'
    return 'up' if value >= cut else 'down'


def _bands(panel, key, pair, scores):
    p = panel.inputs[key]
    for cut in cuts_for(panel.task, p['age']):
        group = 'type1 stress' if panel.task == 'QRISK3' and p['diabetes'] == 'type1' else 'other controls'
        directions = [_band(panel.clean[key], v, cut) for v in scores]
        effect = 'refused' if 'refused' in directions else _effect(*(v != 'same' for v in directions))
        yield dict(**pair, check=key[0], case=key[1], group=group, cut_pp=cut,
                   first=directions[0], second=directions[1], joint=directions[2], effect=effect)


def _pattern(data, scores):
    return lipid_check.signature(data, [scores[k] for k in lipid_check.PROBES])


def _pattern_alarm(text):
    if set(text) & set('+-R'):
        return True
    return None if '?' in text else False


def _structural(result):
    if 'alarm' in result.values():
        return True
    return False if set(result.values()) == {'pass'} else None


def _diagnosis(data, keys, relations, names, singles, scores):
    pair = _pattern(data, scores)
    matches = [f for f, pattern in data['patterns'].items() if pair == pattern]
    match = matches[0] if matches else 'unmatched'
    lead = match if match in ('clean', 'unmatched') else 'constituent' if match in names else 'other'
    patterns = [_pattern(data, singles[f]) for f in names] + [pair]
    structural = [relations[f] for f in names] + [invariants.outcomes(keys, scores)]
    return dict(pattern=pair, original_match=match, lead=lead,
                portable=_effect(*map(_pattern_alarm, patterns)),
                structural=_effect(*map(_structural, structural)))


def _prior(out):
    previous = defaultdict(dict)
    for filename, column in (('fault-cases.csv', 'result'), ('challenge-cases.csv', 'full')):
        for r in read_csv(out / filename):
            if filename == 'fault-cases.csv' and r['task'] != faults.LAB:
                continue
            previous[r['task'], r['fault']][r['check'], r['case']] = r[column]
    return previous


def _pairs(panel, names, previous, portable, out, summary, bands):
    task = panel.task
    singles, tests = {'clean': panel.clean}, {}
    for name in names:
        singles[name], tests[name] = panel.run((name,))
        old = previous.pop((task, name), None)
        if not (task == 'QRISK3' and name in ('early tenth', 'fraction as percent')) and tests[name] != old:
            raise ValueError(f'{task}: single-fault verdicts changed for {name}')
    if task == faults.LAB:
        keys, relations = invariants.lipid(out, panel.rows, singles, tests)
    for a, b in combinations(names, 2):
        pair = dict(task=task, fault_a=a, fault_b=b)
        joint, verdict = panel.run((a, b))
        sensitivity = task in (faults.LAB, 'PREVENT-ASCVD-UACR')
        if sensitivity:
            reverse, reversed_test = panel.run((b, a))
        counts, offsets = Counter(), Counter()
        for k, clean in panel.clean.items():
            values = (singles[a][k], singles[b][k], joint[k])
            results = (tests[a][k], tests[b][k], verdict[k])
            effect = _effect(*(_alarm((r,)) for r in results))
            offset = _offset(clean, *values)
            counts[effect] += 1
            offsets[offset] += 1
            changed = reversed_result = ''
            if sensitivity:
                changed = int(_changed(joint[k], reverse[k]))
                reversed_result = reversed_test[k]
                counts['values'] += changed
                counts['verdicts'] += reversed_result != verdict[k]
            bands.extend(_bands(panel, k, pair, values))
            yield dict(**pair, check=k[0], case=k[1], first=results[0], second=results[1], joint=results[2],
                       effect=effect, offset=offset, order_changed=changed, reversed_result=reversed_result)
        full = _effect(*(_alarm(x.values()) for x in (tests[a], tests[b], verdict)))
        extra = (_diagnosis(portable, keys, relations, (a, b), singles, joint) if task == faults.LAB else
                 dict.fromkeys(('pattern', 'original_match', 'lead', 'portable', 'structural'), ''))
        summary.append(dict(**pair, checks=len(verdict), full=full, **extra,
                            **{k.replace(' ', '_'): counts[k] for k in
                               ('retained', 'new', 'lost one', 'lost both', 'quiet', 'unresolved')},
                            **{k: offsets[k] for k in ('cancelled', 'partial', 'opposed', 'other', 'refusal')},
                            order_changed=counts['values'] if sensitivity else '',
                            verdict_changed=counts['verdicts'] if sensitivity else ''))


def write(out, challenges):
    design = read_json(DESIGN)
    gates.check_baseline(out, design['previous_sha256'], 'verification design')
    previous = _prior(out)
    portable = read_json(out / 'fault-probes.json')
    summary, bands = [], []

    def trials():
        for task, spec in challenges.design['panels'].items():
            names = list(spec['faults'])
            bound = 0.
            if task == faults.LAB:
                names.extend(faults.LIPID_FAULTS)
                bound = faults._control_bound([r for _, r in challenges.rows[task]])
                budgets.write(out, unique(challenges.rows[task]), design['budget']['pools'])
            elif task == 'QRISK3':
                names.extend(('early tenth', 'fraction as percent'))
            names.sort(key=design['interactions']['order'].index)
            panel = Panel(task, challenges.rows[task], bound)
            yield from _pairs(panel, names, previous, portable, out, summary, bands)
    bundle.write_csv(out / 'interaction-cases.csv', trials())
    if previous:
        raise ValueError('incomplete replay of previous challenges')
    bundle.write_csv(out / 'interaction-summary.csv', summary)
    bundle.write_csv(out / 'interaction-bands.csv', bands)
