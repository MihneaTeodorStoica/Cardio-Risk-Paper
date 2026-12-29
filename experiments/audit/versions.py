# SPDX-License-Identifier: MIT
"""Sensitivity models, not independent ground truth. Scores are in percentage points."""

from decimal import Decimal, ROUND_HALF_UP
from functools import lru_cache
from importlib.metadata import distribution
import math

import numpy as np

from .registry import FIELDS, SPECS, read_csv


def rounded(value):
    return float(Decimal(str(value)).quantize(Decimal('0.1'), rounding=ROUND_HALF_UP))


def two_stage(value):
    """Undocumented sensitivity: round to hundredths before tenths, both half up."""
    cents = Decimal(str(value)).quantize(Decimal('0.01'), rounding=ROUND_HALF_UP)
    return rounded(cents)


def round_vector(x):
    return np.fromiter((rounded(v) for v in x), float, count=len(x))


@lru_cache(maxsize=1)
def _coefficients():
    path = distribution('cvd-risk').locate_file('cvd_risk/prevent/coefficients.csv')
    return {(r['model'], r['term']): r for r in read_csv(path)
            if r['years'] == '10' and r['term'] in ('hba1c_dm', 'hba1c_no_dm')}


def old_prevent(task, rows, current):
    """Reverse only the two HbA1c term assignments on the logit scale."""
    opts = SPECS[task]['options']
    model = opts['model']
    if model not in ('hba1c', 'full'):
        return current
    coef = _coefficients()
    columns = tuple(FIELDS[task])
    scores = np.asarray(current, float).copy()
    for i, row in enumerate(rows):
        h = row[columns.index('hba1c')]
        if h is None:
            continue
        dm = row[columns.index('diabetes')]
        key = opts['outcome'] + ('_male' if row[columns.index('sex')] else '_female')
        difference = float(coef[model, 'hba1c_dm'][key]) - float(coef[model, 'hba1c_no_dm'][key])
        delta = (h-5.3) * difference * (1-2*dm)
        p = scores[i] / 100
        scores[i] = 100 * p / (p + (1-p)*math.exp(-delta))
    return scores


def reynolds_sas_baseline(percent):
    """Change baseline survival alone; SAS also differs in other constants."""
    return -100 * math.expm1(math.log1p(-percent/100) * math.log(.989057) / math.log(.98634))


def acc_precision(p, published):
    """ACC estimator constants vs Goff Appendix 7 A; identical mean terms."""
    female, black = p['sex'] == 'female', p['race'] == 'african_american'
    old, new = {(True, False): (.9665, .96652), (True, True): (.9533, .95334),
                (False, False): (.9144, .91436), (False, True): (.8954, .89536)}[female, black]
    shift = 0.
    if female and black:
        age, tc, hdl, sbp = (math.log(p[k]) for k in ('age', 'total_chol', 'hdl_chol', 'sbp'))
        shift = ((17.1141-17.114)*age + (.9396-.940)*tc + (-18.9196+18.920)*hdl
                 + (4.4748-4.475)*age*hdl + (.6908-.691)*p['smoker'] + (.8738-.874)*p['diabetes'])
        shift += (((29.2907-29.291) + (-6.4321+6.432)*age) if p['bp_treated'] else
                  ((27.8197-27.820) + (-6.0873+6.087)*age)) * sbp
    exponent = math.log1p(-published/100) / math.log(old)
    return -100 * math.expm1(math.log(new)*exponent*math.exp(shift))


def omnibus_precision(p, plus):
    """Use Omnibus rather than Estimator Plus centering. Both inputs and results are percent."""
    key = p['sex'], p['race']
    printed, original = {
        ('female', 'white'): (-29.18, -29.1817), ('female', 'african_american'): (86.61, 86.6081),
        ('male', 'white'): (61.18, 61.1816), ('male', 'african_american'): (19.54, 19.5425),
    }[key]
    return -100 * math.expm1(math.log1p(-plus/100) * math.exp(printed-original))
