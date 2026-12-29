# SPDX-License-Identifier: MIT
"""Compare displayed percentages from one calculator build. Synthetic software checks only."""

import argparse
from decimal import Decimal as D
import json
import sys

from . import check_data, fingerprint_branch as branch, fingerprint_questions as questions, fingerprint_resolution as resolution
from .fingerprint_fit import ROUNDING, Observation, fixed, outside_box, precision
from .fingerprint_models import predict


def _profile_key(profile):
    return tuple(sorted((k, D(str(x)) if type(x) in (float, int, D) else x) for k, x in profile.items()))


def profile(bank, p):
    fields = bank['fields']
    if not isinstance(p, dict) or p.keys() != fields.keys():
        raise ValueError('provide the exact named fields shown by --schema')
    for key, meta in fields.items():
        x = p[key]
        if key in bank['fixed']:
            ok = x == bank['fixed'][key] and type(x) is type(bank['fixed'][key])
        elif 'labels' in meta:
            ok = x in meta['labels']
        elif meta['kind'] == 'flag':
            ok = type(x) is int and x in (0, 1)
        else:
            ok = (type(x) in (int, float, D) and D(str(x)).is_finite()
                  and D(str(meta['low'])) <= D(str(x)) <= D(str(meta['high']))
                  and (meta['kind'] != 'integer' or type(x) is int))
        if not ok:
            raise ValueError(f'{key}: unsupported value or branch; see --schema')
    if p['hdl_chol'] >= p['total_chol']:
        raise ValueError('HDL must be below total cholesterol')
    return p


def transcript(bank, obj, step):
    if not isinstance(obj, dict) or not obj:
        raise ValueError('supply at least one request ID with its displayed percentage')
    for rid, item in obj.items():
        if not isinstance(rid, str) or not rid.strip():
            raise ValueError('a request ID must be a nonempty string')
        if isinstance(item, dict) and item.keys() == {'inputs', 'display_pp'}:
            p, value = profile(bank, item['inputs']), item['display_pp']
            if rid in bank['requests'] and _profile_key(bank['requests'][rid]) != _profile_key(p):
                raise ValueError(f'{rid}: different inputs already use that catalog ID')
        elif rid in bank['requests']:
            p, value = bank['requests'][rid], item
        else:
            raise ValueError(f'{rid}: use a menu ID or provide inputs and display_pp')
        if type(value) not in (int, float, D):
            raise ValueError(f'{rid}: expected a number in percentage points, not a refusal or label')
        display = D(str(value))
        if not display.is_finite() or not 0 <= display <= 100 or display != display.quantize(step):
            raise ValueError(f'{rid}: displayed percentage must be on the {step} pp grid in [0,100]')
        yield rid, p, display


def _choice(matrix, labels, bank, *, common=False):
    trial = questions.question(matrix, labels, common=common)
    case = trial['next']
    if case:
        trial['inputs'] = bank['requests'][case]
        trial['display_ranges_pp'] = {name: list(map(str, matrix[case][name])) for name in trial['candidates']}
    return trial


def analyze(task, bank, records, step, mode, *, menu=None):
    """Records contain case, typed source input and displayed percent. No pooling by source."""
    policies = tuple(ROUNDING) if mode == 'either' else (mode,)
    rows, seen = [], {}
    for case, p, display in records:
        prior, previous = seen.setdefault(_profile_key(p), (case, display))
        if previous != display:
            raise ValueError(f'{prior} and {case}: different displays for identical inputs rule out one deterministic build')
        rows.append(Observation(str(case), predict(task, p), display))
    versions = fixed(rows, bank['versions'], step, policies)
    survivors = [k for k, r in versions.items() if r['status'] != 'excluded']
    branches = {r.prediction.branch: r.prediction.printed for r in rows}
    box_misses = {rule: list(outside_box(rows, step, rule)) for rule in policies}
    fits = list(precision(rows, step, policies))
    active = [f for f in fits if f.status != 'excluded']
    available = bank['requests']
    if seen:
        available = {k: p for k, p in available.items() if _profile_key(p) not in seen}
    # With one rule, mechanisms admitting zero all contain the printed
    # response on every input. No question can eliminate one for sure.
    common = len(policies) == 1 and all(f.witness == 0 for f in active)
    primary = secondary = available
    if len(survivors) > 1 or (len(active) > 1 and not common):
        chosen = ({k: predict(task, p) for k, p in available.items()} if menu is None
                  else {k: menu[k] for k in available})
        if len(survivors) > 1:
            primary = questions.matrix(chosen, step, policies)
        if len(active) > 1 and not common:
            secondary = {case: {f.name: f.possible(model, step) for f in active} for case, model in chosen.items()}
    return dict(task=task, step_pp=str(step), policy=mode, observations=len(rows), units=bank['units'],
                outside_precision_box=box_misses,
                scope='One build. Compatibility is not identification. Ranges are outer bounds. No clinical use.',
                versions=bank['versions'], fixed=versions, next_fixed=_choice(primary, survivors, bank),
                precision={f.name: f.report(branches[f.branch]) for f in fits},
                next_precision=_choice(secondary, [f.name for f in active], bank, common=common))


def _print(report):
    print(f"{report['task']} | {report['observations']} observations | {report['step_pp']} pp | {report['policy']}")
    print(report['scope'])
    for rule, cases in report['outside_precision_box'].items():
        if cases:
            print(f'Outside the entire printed precision box ({rule}): {len(cases)}; first: {cases[0]}')
    for name in ('fixed', 'precision'):
        if name == 'precision' and not report['observations']:
            continue
        trial = report['next_'+name]
        print('\nFixed calculations:' if name == 'fixed' else '\nPrinted-precision explanations (one mechanism at a time):')
        for key, r in report[name].items():
            if name == 'precision' and r['status'] == 'excluded':
                continue
            detail = ''
            if name == 'fixed':
                detail = report['versions'][key.split('/')[0]]
                if r['misses']:
                    detail += f"; {len(r['misses'])} misses, first: {r['misses'][0]}"
            elif 'outer_lower' in r:
                detail = f"{r['scale']}: [{r['outer_lower']}, {r['outer_upper']}]"
                if not r['active_rows']:
                    detail += '; zero factor on all observed rows'
            print(' ', key, r['status'], detail)
        if not trial['candidates']:
            print('  No surviving candidate in this set.')
        elif len(trial['candidates']) == 1:
            print('  Only one candidate remains in this set.')
        elif not trial['next']:
            print(f"  No guaranteed separation on {trial['menu_size']} remaining inputs.")
        else:
            print(f"  Next: {trial['next']}; at most {trial['worst_left']} of {len(trial['candidates'])} remain.")
            print(' ', json.dumps(trial['inputs'], sort_keys=True))
            for k, (a, b) in trial['display_ranges_pp'].items():
                print(f'  {k}: {a}%' if a == b else f'  {k}: {a} to {b}%')
    print('\nInput units:', json.dumps(report['units'], sort_keys=True))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False, epilog=(
        'A task without observations asks for the first synthetic input. With --check, supply one object '
        'mapping IDs to displayed percentages or to {"inputs": {...}, "display_pp": number}. '
        'Use one source, step and build. Never submit patient records.'))
    parser.add_argument('task', nargs='?')
    parser.add_argument('--step', default='0.1', help='display increment in percentage points')
    parser.add_argument('--rule', choices=(*ROUNDING, 'either'), default='nearest', help='half up, truncate or compare both')
    parser.add_argument('--json', action='store_true', help='include all constraints and pair separations')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--schema', action='store_true', help='show input restrictions, units, versions and display steps')
    group.add_argument('--menu', action='store_true', help='export all eligible synthetic requests')
    group.add_argument('--check', action='store_true', help='read displayed results from stdin')
    group.add_argument('--refine', action='store_true', help='show the separate PCE or female Reynolds diagnostic at tenths')
    group.add_argument('--verify', action='store_true', help='recompute the complete closed-catalog experiment')
    args = parser.parse_args(argv)
    try:
        data = check_data.load('fingerprint-inputs.json')
        tasks = data['tasks']
        if args.verify:
            from .fingerprint_tables import verify
            verify(data)
            return
        if not args.task and not (args.check or args.schema or args.menu or args.refine):
            for task, bank in tasks.items():
                print(f"{task}: {len(bank['requests'])} synthetic inputs; {', '.join(bank['versions'])}")
            return
        if args.task not in tasks or args.step not in data['steps_pp']:
            raise ValueError(f"choose one of {', '.join(tasks)} and a step in {data['steps_pp']}")
        bank = tasks[args.task]
        if args.schema:
            result = {k: v for k, v in bank.items() if k != 'requests'} | {'steps_pp': data['steps_pp']}
        elif args.menu:
            result = dict(task=args.task, units=bank['units'], requests=bank['requests'])
        elif args.refine:
            if args.task not in (resolution.TASK, branch.TASK) or args.step != '0.1' or args.rule != 'nearest':
                raise ValueError('--refine requires PCE-2013 or Reynolds-Women and nearest tenths')
            module, name = (branch, 'branch') if args.task == branch.TASK else (resolution, 'resolution')
            result = module.refine(bank)
            if result != check_data.load('fingerprint-'+name+'.json'):
                raise ValueError('resolution certificate changed')
        else:
            step = D(args.step)
            rows = ()
            if args.check:
                answers = check_data.decode(sys.stdin.read(), parse_float=D)
                if 'refined' in answers and args.task in (resolution.TASK, branch.TASK):
                    record = (check_data.load('fingerprint-branch.json')['witness'] if args.task == branch.TASK
                              else check_data.load('fingerprint-resolution.json'))
                    answers['refined'] = dict(inputs=record['inputs'], display_pp=answers['refined'])
                rows = transcript(bank, answers, step)
            result = analyze(args.task, bank, rows, step, args.rule)
            if not args.json:
                _print(result)
                return
        print(json.dumps(result, indent=2, allow_nan=False))
    except (OSError, ValueError, ArithmeticError, KeyError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
