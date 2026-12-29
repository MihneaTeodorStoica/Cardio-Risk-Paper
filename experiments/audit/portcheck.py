# SPDX-License-Identifier: MIT
"""Check a local cardiovascular calculator against synthetic development cases. No clinical use."""

import argparse
import json
from shlex import quote
import subprocess
import sys

from . import check_data, port_cases, port_results


def _json(data):
    return json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2)


def _run(command, batch, timeout):
    if not command:
        raise ValueError('--run requires an executable followed by any arguments')
    # Deliberately pass argv, never a shell or executable selected by a data file.
    proc = subprocess.run(command, input=_json(batch).encode('utf-8'), stdout=subprocess.PIPE, timeout=timeout)
    if proc.returncode:
        raise ValueError(f'adapter exited with status {proc.returncode}; no comparison made')
    return check_data.decode(proc.stdout.decode('utf-8'))


def _text(report, only):
    count = len(report['observed'])
    print(f"{report['task']} | {report['version']} | {count} request{'s' if count != 1 else ''}")
    print(report['scope'])
    if report['batch']['notice']:
        print(report['batch']['notice'])
    print('Score comparison:', report['comparator'])
    if report['population_rules']:
        print('Intake:', report['population_scope'])
    if report['display_step_pp']:
        print(f"Display step: {report['display_step_pp']:g} pp. Match means compatible, not unrounded agreement.")
    else:
        print(f"Tolerance: {report['tolerance_pp']:g} percentage points (pp), inclusive. Positive = submitted higher.")
    print('\nCheck             Match  Different  Blocked  Indeterminate')
    summary = report['summary']
    for kind, counts in summary['by_kind'].items():
        if sum(counts.values()):
            print(f"{kind:<16}{counts['match']:>7}{counts['different']:>11}{counts['blocked']:>9}{counts['indeterminate']:>15}")
        elif not only:
            reason = {'intake': 'not requested (use --intake)', 'interaction': 'no matched corners'}
            print(f"{kind:<16} {reason.get(kind, 'not applicable')}")
    if not only:
        print(f"\nUnexpected acceptances: {summary['unexpected_acceptances']}; "
              f"unexpected refusals: {summary['unexpected_refusals']}.")
        print(f"Equivalent-unit pairs: {summary['unit_pairs']}. Other unit checks test invalid metadata.")
    n = summary['numeric']
    if n:
        print(f"\nUnrounded pairs: {n['n']}. Mean signed {n['mean_signed_pp']:+.8g} pp; "
              f"mean absolute {n['mae_pp']:.8g} pp.")
        print(f"Maximum absolute difference: {n['max_abs_pp']:.8g} pp (signed {n['worst_signed_pp']:+.8g}) at {n['worst_id']}.")
    if sum(summary['by_kind']['bands'].values()):
        b = summary['bands']
        for rule in report['band_rules']:
            lo, hi = rule['ages']
            print(f"Ages {lo}–{hi}: {', '.join(map(str, rule['cuts']))}%. {rule['exclusions']}")
        if report['task'] == 'QRISK3':
            print('Type 1 diabetes controls are excluded from the band comparison.')
        print(f"Band changes: {b['up']} up, {b['down']} down, {b['unchanged']} unchanged. Equality is upper.")
        if 'hidden' in b:
            print(f"Rounding both scores to tenths hides {b['hidden']} and creates {b['created']} changes.")
    print('\n' + ('All selected checks matched.' if report['ok'] else 'Review required.'))
    if not report['ok'] or only:
        shown = set()
        for status in ('different', 'indeterminate', 'blocked', 'match'):
            for key, row in report['checks'].items():
                if row['status'] != status or row['kind'] in shown or (status == 'match' and not only):
                    continue
                if not shown and not only:
                    print('One example per affected check type. Use --json for all checks.')
                shown.add(row['kind'])
                ids = row['ids']
                print(f"\n{status}: {key} ({len(ids)} request{'s' if len(ids) != 1 else ''})")
                if 'direction' in row and row['crossed']:
                    print(f"  {row['direction']} across {', '.join(map(str, row['crossed']))}%.")
                if 'reason' in row:
                    print(' ', row['reason'])
                if row['kind'] == 'intake':
                    for rule, value in row['rules'].items():
                        if value != 'pass':
                            print(f"  {value}: {report['population_rules'][rule]['requirement']}")
                for rid in ids:
                    print(f"  {rid}: expected {report['expected'][rid]}, received {report['observed'][rid]}")
                    if only:
                        print(' ', json.dumps(report['batch']['requests'][rid], ensure_ascii=False))
                if only:
                    print(_json(row))
                else:
                    print(f'  Replay: add --only {quote(key)} when exporting requests and before --run or --check.')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False, epilog=(
        'With a task and no mode, write the requests as JSON. With no arguments, list the tasks. '
        'Return one JSON object mapping IDs to percentages or "refused"; intake answers are '
        '"eligible", "ineligible" or "unknown". Exit 0: matched; 1: review needed; 2: invalid input or adapter error.'))
    parser.add_argument('task', nargs='?', help='exact task ID')
    parser.add_argument('--intake', action='store_true', help='also test selected population rules on separate facts')
    parser.add_argument('--only', metavar='CHECK', help='request only the inputs needed to replay one check')
    parser.add_argument('--step', choices=('0.1', '1'), default='', help='display step in pp; default: unrounded scores')
    parser.add_argument('--json', action='store_true', help='write the complete machine-readable report')
    parser.add_argument('--timeout', type=int, default=30, metavar='SECONDS', help='adapter timeout (default: 30)')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--schema', action='store_true', help='show the task contract, units, bands and rule sources')
    mode.add_argument('--check', action='store_true', help='read the response object from standard input')
    mode.add_argument('--demo', action='store_true', help='run the included unrounded Framingham adapter (default: lipids)')
    mode.add_argument('--run', nargs=argparse.REMAINDER, metavar='COMMAND',
                      help='last option: run a trusted local adapter with its arguments, without a shell')
    args = parser.parse_args(argv)
    try:
        if not 1 <= args.timeout <= 3600:
            raise ValueError('timeout must be 1 to 3600 seconds')
        if args.demo:
            if args.step:
                raise ValueError('the example supplies unrounded scores; omit --step')
            args.task = args.task or 'Framingham-CVD-labs'
        data = port_cases.bank()
        if not args.task:
            if args.check or args.run is not None or args.only or args.intake or args.schema or args.step:
                raise ValueError('a task ID is required')
            tasks = {k: v.get('unavailable', v['version']) for k, v in data['tasks'].items()}
            if args.json:
                print(_json(tasks))
            else:
                for name, description in tasks.items():
                    print(f'{name:<26} {description}')
            return
        suite = port_cases.Suite(data, args.task, intake=args.intake, only=args.only)
        if args.schema:
            print(_json(dict(task=args.task, **suite.meta)))
            return
        if args.check:
            answers = check_data.decode(sys.stdin.read())
        elif args.run is not None:
            answers = _run(args.run, suite.batch(), args.timeout)
        elif args.demo:
            from .framingham_example import respond
            answers = respond(suite.batch())
        else:
            print(_json(suite.batch()))
            return
        report = port_results.report(suite, answers, args.step)
    except subprocess.TimeoutExpired:
        parser.error(f'adapter timed out after {args.timeout} seconds; no comparison made')
    except (OSError, ValueError, KeyError) as exc:
        parser.error(str(exc))
    if args.json:
        print(_json(report))
    else:
        _text(report, args.only)
    if not report['ok']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
