# SPDX-License-Identifier: MIT
"""Check relationships between unrounded Framingham 2008 lipid outputs, not the absolute risks."""

import argparse
import json
import math
import sys

from . import check_data

LIMITS = {'age': (30, 52, 74), 'sbp': (90, 145, 200), 'total_chol': (131, 225, 319), 'hdl_chol': (21, 60, 99)}
FLAGS = ('smoker', 'diabetes', 'bp_treated')
SOURCE = 'https://www.framinghamheartstudy.org/fhs-for-researchers/fhs-risk-functions/cardiovascular-disease-10-year-risk/'


def calls():
    """The two unit changes share their standard-unit partner with the other checks."""
    yield 'interior', {}
    for key, (low, _, high) in LIMITS.items():
        for value in (low, high):
            yield f'{key}:{value}:+0', {key: value}
    for key in FLAGS:
        yield key + ':flip', {key: 1}
    yield 'high_display', dict(age=74, sbp=190, **dict.fromkeys(FLAGS, 1))
    for key in ('total_chol', 'hdl_chol'):
        yield 'equivalent:' + key, {key: LIMITS[key][1]*.02586}


def _linear(v):
    return math.log(-math.log1p(-v/100))


def _risk(z):
    # Even extreme submitted percentages cannot overflow the inverse link.
    return 100. if z > 7 else -100*math.expm1(-math.exp(z))


def _interior(low, high, levels):
    a, b, c = levels
    weight = math.log(b/a) / math.log(c/a)
    return _risk((1-weight)*low + weight*high)


def _high(base, age74, smoker, diabetes, treated, upper):
    # Untreated log pressure slope and difference between the two slopes.
    pressure = (upper-base) * math.log(190/145)/math.log(200/145)
    treatment = (treated-base) * math.log(190)/math.log(145)
    return _risk(age74 + (smoker-base) + (diabetes-base) + pressure + treatment)


def _check(kind, values, tolerance, predict=None):
    if None in values:
        return 'blocked'
    if predict is not None:
        if any(not 0 < v/100 < 1 for v in values[1:]):
            return 'unresolved'
        expected = predict(*map(_linear, values[1:]))
        ok = abs(values[0]-expected) <= tolerance
    elif kind == 'units':
        ok = abs(values[0]-values[1]) <= tolerance
    else:
        ok = all(a < b for a, b in zip(values, values[1:]))
    return 'pass' if ok else 'alarm'


def evaluate(scores, tolerance):
    """One verdict per assertion. Do not treat refusal as a failed numerical identity."""
    results = {}
    for sex in (0, 1):
        v = {key: scores[f'{sex}:{key}'] for key, _ in calls()}
        base = v['interior']
        for name, value in v.items():
            results[sex, 'acceptance', name] = 'alarm' if value is None else 'pass'
        for key in ('total_chol', 'hdl_chol'):
            results[sex, 'units', key] = _check('units', [base, v['equivalent:'+key]], tolerance)
        for key, levels in LIMITS.items():
            lo, hi = (v[f'{key}:{x}:+0'] for x in (levels[0], levels[-1]))
            ordered = [hi, base, lo] if key == 'hdl_chol' else [lo, base, hi]
            results[sex, 'direction', key] = _check('direction', ordered, tolerance)
            results[sex, 'shape', key] = _check('shape', [base, lo, hi], tolerance,
                                                lambda a, b: _interior(a, b, levels))
        smoker, diabetes, treated = (v[key+':flip'] for key in FLAGS)
        for key in FLAGS:
            results[sex, 'direction', key] = _check('direction', [base, v[key+':flip']], tolerance)
        order = [diabetes, smoker] if sex else [smoker, diabetes]
        results[sex, 'relative', 'smoking vs diabetes'] = _check('relative', order, tolerance)
        components = [v['high_display'], base, v['age:74:+0'], smoker, diabetes, treated, v['sbp:200:+0']]
        results[sex, 'combined', 'high_display'] = _check('combined', components, tolerance, _high)
    return results


def submitted(data, raw):
    if raw.keys() != data['requests'].keys():
        raise ValueError('supply exactly one result per listed request ID')
    scores = {}
    for key, value in raw.items():
        if value == 'refused':
            value = None
        elif type(value) not in (int, float) or not 0 <= value <= 100:
            raise ValueError(f'{key}: expected an unrounded percentage from 0 to 100 or "refused"')
        scores[key] = value
    return evaluate(scores, data['tolerance_pp'])


def demonstrate(data, scores):
    """Permute the 30 existing responses. No calls to the port or a reference."""
    # The panel is closed under both exchanges. Apart from the two individual
    # flag changes, smoking and diabetes have equal values in every request.
    flag = {'smoker:flip': 'diabetes:flip', 'diabetes:flip': 'smoker:flip'}
    rows = []
    for state, reverse, swap in (('unchanged', False, False), ('reverse sex', True, False),
                                 ('swap smoking and diabetes', False, True), ('both', True, True)):
        altered = {}
        for case in scores:
            sex, name = case.split(':', 1)
            if reverse:
                sex = '1' if sex == '0' else '0'
            if swap:
                name = flag.get(name, name)
            altered[case] = scores[sex + ':' + name]
        outcomes = submitted(data, altered)
        shifts = [abs(altered[k]-v) for k, v in scores.items()]
        rows.append(dict(state=state, changed=sum(x > data['tolerance_pp'] for x in shifts),
                         max_abs_pp=round(max(shifts), 6), assertions=len(outcomes),
                         alarms=list(outcomes.values()).count('alarm'),
                         unresolved=sum(s not in ('pass', 'alarm') for s in outcomes.values())))
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--demo', action='store_true', help='relabel 30 recorded software outputs to demonstrate masking')
    mode.add_argument('--check', action='store_true', help='read JSON mapping request ID to percentage or "refused" from stdin')
    args = parser.parse_args(argv)
    try:
        data = check_data.load('relation-panel.json')
        if args.demo:
            rows = demonstrate(data, check_data.load('relation-example.json'))
            print('Framingham 2008 lipid model. Recorded port outputs, not workbook answers.')
            print(SOURCE)
            print('Changes from the unchanged port; maximum absolute change in percentage points.')
            print('Relabeling                 Changed / 30    Maximum     Alarms / 60   Unresolved')
            for r in rows:
                print(f"{r['state']:<26} {r['changed']:>7} {r['max_abs_pp']:>15.6f} {r['alarms']:>10} {r['unresolved']:>13}")
            print('Each exchange reverses the relative smoking and diabetes effects. Together they restore the order.')
            print(data['scope'])
            return
        if not args.check:
            print(json.dumps(data, ensure_ascii=False, indent=2))
            return
        results = submitted(data, check_data.decode(sys.stdin.read()))
    except ValueError as exc:
        parser.error(str(exc))
    details = [dict(sex=sex, kind=kind, test=test, status=status)
               for (sex, kind, test), status in results.items() if status != 'pass']
    print(json.dumps(dict(assertions=len(results), passed=len(results)-len(details), exceptions=details,
                          scope=data['scope'], source=SOURCE), indent=2))
    if details:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
