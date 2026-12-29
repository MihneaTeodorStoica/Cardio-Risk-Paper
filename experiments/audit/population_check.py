# SPDX-License-Identifier: MIT
"""Check selected population rules on synthetic facts. Not a clinical or scoring decision."""

import argparse
from collections import defaultdict
import json
import math
import operator
import sys

from . import check_data

COMPARE = {'=': operator.eq, '!=': operator.ne, '<': operator.lt, '<=': operator.le,
           '>': operator.gt, '>=': operator.ge, 'in': lambda value, options: value in options}


def _valid(field, value):
    if value is None:
        return True
    if field['kind'] == 'label':
        return isinstance(value, str) and value in field['values']
    if field['kind'] == 'flag':
        return type(value) is int and value in (0, 1)
    if field['kind'] == 'integer':
        return type(value) is int and value >= 0
    return type(value) in (int, float) and value >= 0 and (type(value) is int or math.isfinite(value))


def _all(outcomes):
    if 'fail' in outcomes:
        return 'ineligible'
    if 'unknown' in outcomes or not outcomes:
        return 'unknown'
    return 'eligible'


def _rule(clauses, facts):
    # Conjunction across rules; disjunction within a rule. A single known
    # disease is sufficient for the SMART2 disease rule, not for stability.
    absent = set()
    for key, op, threshold in clauses:
        value = facts.get(key)
        if value is None:
            absent.add(key)
        elif COMPARE[op](value, threshold):
            return 'pass', set()
    return ('unknown' if absent or not clauses else 'fail'), absent


def evaluate(spec, task, facts):
    if task not in spec['tasks']:
        raise ValueError(f'unknown task: {task}')
    entry = spec['tasks'][task]
    for key, value in facts.items():
        field = entry['fields'].get(key)
        if not field or not _valid(field, value):
            raise ValueError(f'{task}: unknown field or invalid value for {key}; see --schema')
    if facts.get('diabetes') == 0 and facts.get('diabetes_type') is not None:
        raise ValueError('diabetes type supplied with diabetes absent')
    by_basis = defaultdict(list)
    outcomes, missing = {}, set()
    for name, rule in entry['rules'].items():
        status, required = _rule(rule['any_of'], facts)
        outcomes[name] = status
        by_basis[rule['basis']].append(status)
        missing.update(required)
    return dict(task=task, scope=spec['scope'], implementation=entry['implementation'],
                status=_all(outcomes.values()), by_basis={k: _all(v) for k, v in by_basis.items()},
                rules=outcomes, missing=sorted(missing))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('task', nargs='?', help='exact task ID; without --schema read one JSON object from stdin')
    parser.add_argument('--schema', action='store_true', help='show the task’s fields, units, rules and sources')
    args = parser.parse_args(argv)
    try:
        spec = check_data.load('population-spec.json')
        if not args.task:
            result = dict(scope=spec['scope'], tasks=list(spec['tasks']))
        elif args.task not in spec['tasks']:
            parser.error(f'unknown task: {args.task}')
        elif args.schema:
            result = dict(task=args.task, scope=spec['scope'], format=spec['format'], **spec['tasks'][args.task])
        else:
            result = evaluate(spec, args.task, check_data.decode(sys.stdin.read()))
    except ValueError as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == '__main__':
    main()
