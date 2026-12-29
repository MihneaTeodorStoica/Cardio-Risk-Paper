# SPDX-License-Identifier: MIT
"""Check Framingham two-input interactions without expected scores or external packages."""

import argparse
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_UP, localcontext
import json
import math
import sys

from . import check_data, relations

PANEL = 'rectangle-panel.json'
EXAMPLE = 'rectangle-example.json'


def display(score, step, cap):
    if cap and score > 30:
        return '>30'
    if not step:
        return score
    return float(Decimal(str(score)).quantize(Decimal(step), rounding=ROUND_HALF_UP))


def _z(p):
    if p <= 0:
        return Decimal('-Infinity')
    if p >= 100:
        return Decimal('Infinity')
    return (-(1-p/100).ln()).ln()


def _interval(score, tolerance, step, cap):
    if score == 'refused':
        return None
    if cap and score == '>30':
        return _z(Decimal(30)), Decimal('Infinity')
    if type(score) not in (float, int) or not 0 <= score <= (30 if cap else 100):
        raise ValueError('expected a percentage in range, "refused", or ">30" with --cap')
    p = Decimal(str(score))
    if step and p % Decimal(step):
        raise ValueError('answer does not use the specified display increment')
    radius = Decimal(step)/2 if step else Decimal(str(tolerance))
    # Closed bins retain ambiguous ties. Above 30 the special category takes precedence.
    return _z(p-radius), _z(min(p+radius, 30) if cap else p+radius)


def _outward(x, rounding):
    if not x.is_finite():
        return None
    # Pad the transformed arithmetic before rounding the reported interval outwards.
    pad = Decimal('1e-25') * (1 if rounding == ROUND_CEILING else -1)
    return float((x+pad).quantize(Decimal('1e-12'), rounding=rounding))


def contrast(rect, boxes):
    """Each changed input has a negative log ratio, so their product is positive."""
    center, a, b, joint = (boxes[k] for k in rect['corners'])
    if None in (center, a, b, joint):
        return dict(status='blocked', lower=None, upper=None)
    product = Decimal(rect['product'])
    lo = _outward((joint[0]-a[1]-b[1]+center[0])/product, ROUND_FLOOR)
    hi = _outward((joint[1]-a[0]-b[0]+center[1])/product, ROUND_CEILING)
    if (lo is not None and lo > 0) or (hi is not None and hi < 0):
        status = 'alarm'
    elif lo is None or hi is None:
        status = 'unbounded'
    else:
        status = 'compatible'
    return dict(status=status, lower=lo, upper=hi)


def evaluate(panel, scores, step='', cap=False):
    if scores.keys() != panel['requests'].keys():
        raise ValueError('supply exactly one result per listed request ID')
    with localcontext() as ctx:
        ctx.prec = 48
        boxes = {k: _interval(v, panel['tolerance_pp'], step, cap) for k, v in scores.items()}
        return {k: contrast(rect, boxes) for k, rect in panel['rectangles'].items()}


def add_hidden_pair(panel, clean):
    """The known BMI cancellation leaves all prior controls unchanged, but not these corners."""
    ratio = math.log(30/52)/math.log(125/145)
    changed = clean.copy()
    for key, req in panel['requests'].items():
        p = req['inputs']
        if 'bmi' in p:
            dz = math.log(p['bmi']/29.25) * (math.log(p['age']/52) - ratio*math.log(p['sbp']/145))
            if dz:
                changed[key] = relations._risk(relations._linear(clean[key])+dz)
    return changed


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--check', action='store_true', help='read JSON: request ID to percent or "refused"')
    mode.add_argument('--demo', action='store_true', help='demonstrate the two-term BMI cancellation')
    parser.add_argument('--step', choices=('0.1', '1'), default='', help='display increment instead of unrounded answers')
    parser.add_argument('--cap', action='store_true', help='answers above 30 percent must use the string ">30"')
    args = parser.parse_args(argv)
    try:
        panel = check_data.load(PANEL)
        if args.demo:
            clean = check_data.load(EXAMPLE)
            for label, scores in [('Unchanged port', clean), ('Added BMI products', add_hidden_pair(panel, clean))]:
                values = {k: display(v, args.step, args.cap) for k, v in scores.items()}
                result = evaluate(panel, values, args.step, args.cap)
                alarms = [k for k, r in result.items() if r['status'] == 'alarm']
                print(f'{label}: {len(alarms)} of {len(result)} contrasts exclude zero.')
                if alarms:
                    print(', '.join(alarms))
            print(panel['scope'])
            return
        if not args.check:
            print(json.dumps(panel, ensure_ascii=False, indent=2))
            return
        result = evaluate(panel, check_data.decode(sys.stdin.read()), args.step, args.cap)
    except ValueError as exc:
        parser.error(str(exc))
    print(json.dumps(dict(contrasts=result, scope=panel['scope']), indent=2))
    if any(v['status'] != 'compatible' for v in result.values()):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
