# SPDX-License-Identifier: MIT
"""Check five Framingham 2008 lipid outputs on the specified development inputs only."""

import argparse
import hashlib
from importlib.resources import files
import json
import math

from . import worked

# The first two calls are one equivalent-unit check. The last checks acceptance only.
PROBES = (('workbook bound', '0:interior'), ('unit pair', '0:equivalent:total_chol'),
          ('paper', '1'), ('FHS cached', '2'), ('workbook bound', '0:age:74:+0'))
NAMES = ('MG', 'MMOL', 'PAPER', 'AGE30', 'AGE74')


def signature(data, scores):
    """Keep the sign of a failure, never an unobservable change inside a passing check."""
    mg, mmol, paper, age30, age74 = scores
    if any(v is not None and not 0 <= v <= 100 for v in scores):
        raise ValueError('expected percentages from 0 to 100 or refused')

    def compare(value, target, step=None):
        if value is None or target is None:
            return 'R'
        if step is not None:
            outcome, _ = worked.interval(value, target, step)
            if outcome == 'indeterminate':
                return '?'
            if outcome == 'compatible':
                return '.'
        elif abs(value - target) <= data['tolerance_pp']:
            return '.'
        return '+' if value > target else '-'

    return (compare(mmol, mg) + compare(paper, data['display_pp'], data['step_pp']) +
            compare(age30, data['cached_pp']) + ('R' if age74 is None else '.'))


def _score(text):
    if text == 'refused':
        return None
    value = float(text)
    if not math.isfinite(value) or not 0 <= value <= 100:
        raise argparse.ArgumentTypeError('use a percentage from 0 to 100 or refused')
    return value


def _read():
    folder = files(worked) / 'development'
    manifest = json.loads((folder / 'manifest.json').read_bytes())
    raw = (folder / 'fault-probes.json').read_bytes()
    if manifest['phase'] != 'develop' or hashlib.sha256(raw).hexdigest() != manifest['files']['fault-probes.json']:
        raise ValueError('four-check examples differ from the development receipt')
    return json.loads(raw)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scores', nargs=5, metavar=NAMES, type=_score,
                        help='unrounded percentages in the order shown, or refused for a rejected input')
    args = parser.parse_args(argv)
    data = _read()
    print('Framingham Heart Study, 2008 general CVD, lipid model. Software checks only, not for patient care.')
    print('https://www.framinghamheartstudy.org/fhs-risk-functions/cardiovascular-disease-10-year-risk/')
    print('Published example: https://doi.org/10.1161/CIRCULATIONAHA.107.699579')
    print('Checks: MMOL minus MG | paper display | cached age 30 | age 74 acceptance only')
    print('. pass   + above   - below   R refusal   ? unresolved display tie')
    patterns = {name: signature(data, scores) for name, scores in data['scores'].items()}
    if patterns != data['patterns'] or len(set(patterns.values())) != 8 or patterns['clean'] != '....':
        raise ValueError('the eight recorded patterns did not reproduce')
    if args.scores is not None:
        observed = signature(data, args.scores)
        if observed == '....':
            print('....  No alarm on these four checks. This does not establish correctness.')
            return
        matches = [name for name, pattern in patterns.items() if pattern == observed]
        label = f'Consistent with {matches[0]} among these seven faults only.' if matches else 'No matching single fault.'
        print(observed, label, 'Inspect the implementation before attributing a cause.')
        raise SystemExit(1)
    print('\nUse the same implementation for all five calls. Age in years, SBP in mmHg, 1=yes, 0=no.')
    print('Call    Sex     Age  SBP  Treated  Smoker  Diabetes  Total cholesterol  HDL')
    for name, probe in zip(NAMES, data['probes'], strict=True):
        p, units = probe['inputs'], probe['units']
        total = f"{p['total_chol']:g} {units['total_chol']}"
        print(f"{name:7} {p['sex']:7} {p['age']:3}  {p['sbp']:3g}  {p['bp_treated']:7}  {p['smoker']:6}  "
              f"{p['diabetes']:8}  {total:17}  {p['hdl_chol']:g} {units['hdl_chol']}")
    print('\nRecorded development examples, not new calculator runs. Columns:', *NAMES)
    for name, scores in data['scores'].items():
        print(patterns[name], f'{name:16}', *('refused' if v is None else f'{v:.9f}' for v in scores))
    print('\nUse --scores MG MMOL PAPER AGE30 AGE74 with unrounded percentages or refused.')
    print('These patterns separate the seven individual challenges and the clean run, not arbitrary defects.')


if __name__ == '__main__':
    main()
