# SPDX-License-Identifier: MIT
"""Check 30 unrounded Framingham lipid responses against the development workbook bounds."""

import argparse
import json
import sys

from . import check_data, relations


def pivot(scores):
    """Double each difference from the same-sex interior on the log cumulative hazard scale."""
    return {k: relations._risk(2*relations._linear(v) - relations._linear(scores[k[0]+':interior']))
            for k, v in scores.items()}


def verdict(value, center, radius, tolerance):
    if value == 'refused':
        return 'refused'
    distance = abs(value-center)
    if distance + radius <= tolerance:
        return 'agree'
    return 'disagree' if distance > tolerance + radius else 'indeterminate'


def check(panel, clean, proof, submitted, *, direct=False):
    """A missed screen is not a failed comparison. Reuse the interior for both unit conversions."""
    original = relations.submitted(panel, submitted)
    spec = proof['models'][panel['task']]
    radius = spec['workbook_bound_pp']
    tol = panel['tolerance_pp']
    anchors = [f'{sex}:{name}' for sex in (0, 1) for name in spec['layout']]
    screen = proof['screen_pp']
    inferred = []
    exceptions = {}
    if (not direct and spec['screen_upper_tau'] <= 1 and screen < tol
            and all(x == 'pass' for x in original.values())
            and all(verdict(submitted[k], clean[k], radius, screen) == 'agree' for k in anchors)
            and all(x == 'pass' for x in relations.evaluate(submitted, screen).values())):
        inferred = [k for k in clean if k not in anchors]
    else:
        for name, value in submitted.items():
            target = name[0]+':interior' if ':equivalent:' in name else name
            outcome = verdict(value, clean[target], radius, tol)
            if outcome != 'agree':
                exceptions[name] = outcome
    structural = [dict(sex=sex, kind=kind, test=test, status=status)
                  for (sex, kind, test), status in original.items() if status != 'pass']
    return dict(method='strict screen' if inferred else 'all direct', tolerance_pp=tol,
                direct=len(submitted)-len(inferred), inferred=inferred, numerical_exceptions=exceptions,
                structural_exceptions=structural, source=panel['source'], scope=proof['scope'])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='read the same JSON as relations --check from stdin')
    parser.add_argument('--direct', action='store_true', help='skip the strict screen; compare every response')
    args = parser.parse_args(argv)
    try:
        panel = check_data.load('relation-panel.json')
        clean = check_data.load('relation-example.json')
        proof = check_data.load('anchor-proof.json')
        if args.check:
            report = check(panel, clean, proof, check_data.decode(sys.stdin.read()), direct=args.direct)
            print(json.dumps(report, indent=2))
            if report['numerical_exceptions'] or report['structural_exceptions']:
                raise SystemExit(1)
            return
        print('Framingham Heart Study: 2008 general CVD, lipid model. Previously recorded software outputs.')
        print(panel['source'])
        print('State                   Structural alarms   Direct   Inferred   Numerical exceptions')
        for name, responses in [('Recorded port', clean), ('Doubled log differences', pivot(clean))]:
            result = check(panel, clean, proof, responses, direct=args.direct)
            print(f"{name:<24} {len(result['structural_exceptions']):>16} {result['direct']:>8} "
                  f"{len(result['inferred']):>10} {len(result['numerical_exceptions']):>22}")
        print('The alteration fixes both interior scores. It is not a defect observed in the port.')
        print(proof['scope'])
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
