# SPDX-License-Identifier: MIT
"""Where does a one-mmHg increase cross a cutoff within an existing ESC cell?"""

from bisect import bisect_left
from collections import Counter
from itertools import product

from . import adapters, controls, versions
from .registry import PROTOCOL


def lattice(task, p):
    """Use completed ages, integer pressures and lipid tenths, not fractional midpoints."""
    age, sbp, tc = int(p['age']-2.5), p['sbp']-10, round(10*p['total_chol'])-5
    ages, pressures = range(age, age+5), range(sbp, sbp+20)
    units = controls.units(task, mmol=True)
    lipids = []
    # At fixed HDL the same tenths index total and non-HDL cholesterol.
    # These two tasks have closed, rectangular age and pressure ranges.
    for value in range(tc, tc+10):
        for a, b in ((age, sbp), (ages[-1], pressures[-1])):
            request = p | dict(age=a, sbp=b, total_chol=value/10)
            if adapters.normalize(task, adapters.entered(task, request, units)) is None:
                break
        else:
            lipids.append(value)
    return ages, pressures, lipids


def transitions(pressures, risk, cuts):
    """Yield each relevant cutoff and the upper pressure of each crossing (None if absent).

    At fixed age and lipids the transformed predictor is affine in pressure.
    Half-up rounding puts the displayed boundary exactly 0.05 pp earlier.
    """
    lo, hi = risk(pressures[0]), risk(pressures[-1])
    if not lo < hi:
        raise ValueError('expected rising risk over the pressure interval')
    interior = pressures[1:-1]

    def cross(value):
        if lo < value <= hi:
            return pressures[1] + bisect_left(interior, value, key=risk)
        return None

    for cut in cuts:
        if lo >= cut or hi < cut-.05:
            continue
        raw, shown = cross(cut), cross(cut-.05)
        equal = (raw is not None and raw != shown
                 and versions.rounded(risk(raw-1)) == versions.rounded(risk(raw)))
        yield cut, raw, shown, equal


def _events(grid, p, cuts, name, score, tally):
    ages, pressures, lipids = grid
    events = {key: set() for key in ('raw', 'tenth', 'same_tenth')}
    tally['lines'] += len(ages)*len(lipids)
    tally['pairs'] += len(ages)*len(lipids)*(len(pressures)-1)
    for age, lipid in product(ages, lipids):
        q = p | dict(age=age, total_chol=lipid/10)

        def risk(sbp):
            q['sbp'] = sbp
            return score(name, q)

        for cut, raw, shown, equal in transitions(pressures, risk, cuts):
            if raw is not None:
                pair = age, lipid, cut, raw
                events['raw'].add(pair)
                if equal:
                    events['same_tenth'].add(pair)
            if shown is not None:
                events['tenth'].add((age, lipid, cut, shown))
            if raw is not None and shown is not None and raw != shown:
                tally['shifted_lines'] += 1
                tally['earlier_by_one'] += raw-shown == 1
                tally['max_earlier_mmhg'] = max(tally['max_earlier_mmhg'], raw-shown)
    events['retained'] = events['raw'] & events['tenth']
    events['hidden'] = events['raw'] - events['tenth']
    events['created'] = events['tenth'] - events['raw']
    return events


def analyze(task, scope, rows, score):
    """Count a cell once per event type. Never equate nearby or unpaired steps."""
    cuts = PROTOCOL['bands'][scope]['cuts']
    totals = {name: Counter(lines=0, pairs=0, shifted_lines=0, earlier_by_one=0, max_earlier_mmhg=0)
              for name in ('printed', 'source')}
    for _, p, *_ in rows:
        grid = lattice(task, p)
        paired = {name: _events(grid, p, cuts, name, score, c) for name, c in totals.items()}
        for name, c in totals.items():
            other = paired['source' if name == 'printed' else 'printed']
            for key, entries in paired[name].items():
                common = entries & other[key]
                c[key] += len(entries)
                c[key+'_cells'] += bool(entries)
                c[key+'_both_parameters'] += len(common)
                c[key+'_both_cells'] += bool(common)
    for name, c in totals.items():
        yield dict(task=task, scope=scope, parameters=name, cells=len(rows), **c)
