# SPDX-License-Identifier: MIT
"""Check only the published SMART examples in Gunn's BASS 2021 slides. No scoring route."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess

from . import sources
from .registry import HERE, read_json
from .worked import interval

RECEIPT = HERE / 'fixtures/smart-original.json'
LABELS = ('Patient', 'HDL cholesterol (mmol/L)', 'Total cholesterol (mmol/L)', 'Age (years)', 'Sex',
          'Current smoking status', 'Systolic BP (mm Hg)', 'Diabetes Mellitus', 'Coronary Heart Disease',
          'Cerebrovascular Disease', 'Abdominal Aortic Aneurysm', 'Peripheral Vascular Disease',
          'Years since ASCVD', 'eGFR (ml/min/1.73m)', 'hsCRP (mg/L) imputed', 'SMART 10-year predicted')


def _columns(page):
    # The PDF prints the unit for the last row on the next line. Ignore treatment scenarios.
    fields = {}
    for line in page.splitlines():
        parts = line.split()
        label = ' '.join(parts[:-13])
        if label in LABELS:
            if label in fields:
                raise ValueError(f'duplicate SMART label: {label}')
            fields[label] = parts[-13:]
    if tuple(fields) != LABELS or fields['Patient'] != [str(i) for i in range(1, 14)]:
        raise ValueError('SMART slide layout differs')
    return list(zip(*fields.values(), strict=True))


def _summary(columns, divisor):
    # Dorresteijn (2013), ch. 2, Appendix Table 2, model A; Gunn slide 7.
    # Slide 34 reports hsCRP in mg/L, not the equation's mg/dL.
    errors = []
    compatible = overlap = 0
    for _, hdl, total, age, sex, smoke, sbp, dm, cad, stroke, aaa, pad, years, egfr, crp, display in columns:
        if years == '-':
            continue
        flags = (smoke, dm, cad, stroke, aaa, pad)
        if sex not in ('M', 'F') or not set(flags) <= {'Yes', 'No'}:
            raise ValueError('invalid SMART indicator')
        h, t, a, b, y, g, c, target = map(float, (hdl, total, age, sbp, years, egfr, crp, display))
        fixed = math.sumprod((.262, .223, .140, .406, .558, .283), [v == 'Yes' for v in flags])
        base = (2.099 + fixed + .156*(sex == 'M') - .0850*a + .00105*a*a + .00429*b + .0229*y
                - .426*h + .0959*t - .0532*g + .000306*g*g)

        def risk(lp, hs):
            return -100 * math.expm1(math.log(.81066) * math.exp(lp + .139*math.log(hs/divisor)))

        value = risk(base, c)
        errors.append(value - target)
        compatible += interval(value, target, .1)[0] == 'compatible'
        # Conservative bound for ± half the last printed input digit. For each
        # quadratic f, |f(x+d)-f(x)| <= |f'(x)| |d| + |beta_2| d². Fix coefficients.
        radius = (.05*(abs(-.0850 + .00210*a) + abs(-.0532 + .000612*g) + .0229)
                  + (.00105 + .000306)*.05**2 + .00429*.5 + .426*.0005 + .0959*.005)
        overlap += risk(base-radius, c-.05) <= target+.05 and risk(base+radius, c+.05) >= target-.05
    return dict(compatible=compatible, input_rounding_overlap=overlap,
                min_signed_pp=round(min(errors), 3), max_signed_pp=round(max(errors), 3))


def verify(path):
    expected = read_json(RECEIPT)
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != sources.PINS['originals']['smart_gunn']['sha256']:
        raise ValueError('SMART slide digest mismatch')
    page = subprocess.run(['pdftotext', '-layout', '-f', '34', '-l', '34', '-', '-'], input=data,
                          stdout=subprocess.PIPE, check=True).stdout.decode()
    columns = _columns(page)
    missing = [int(col[0]) for col in columns if col[12] == '-']
    actual = dict(source='smart_gunn', page=34, examples=len(columns), missing_duration=missing,
                  compared=len(columns)-len(missing), hscrp_mg_dl=_summary(columns, 10),
                  hscrp_mg_l_sensitivity=_summary(columns, 1))
    if actual != expected:
        raise ValueError(f'SMART source comparison differs: {actual}')
    print(json.dumps(actual, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pdf', type=Path)
    verify(parser.parse_args().pdf)
