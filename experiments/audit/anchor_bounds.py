# SPDX-License-Identifier: MIT
"""How much can the fixed Framingham relationships constrain one sex-specific panel?"""

from itertools import combinations
import math

import numpy as np
from scipy.optimize import linprog

from . import relations
from .comparisons import TOL

# Outward allowance per score operation for this finite range, in percentage points.
PAD = 1e-10
AGE = 'age:74:+0'
PRESSURE = 'sbp:200:+0'
FLAGS = tuple(k + ':flip' for k in relations.FLAGS)
HIGH = 'high_display'
BASE = 'interior'
ALPHA = math.log(190/145) / math.log(200/145)
BETA = math.log(190) / math.log(145)
COEF = {AGE: 1., PRESSURE: ALPHA, FLAGS[0]: 1., FLAGS[1]: 1., FLAGS[2]: BETA}


def _upper(pp):
    """Report upper bounds in multiples of the audit tolerance, rounded outwards."""
    return math.ceil(pp / TOL * 10000) / 10000


class Geometry:
    def __init__(self, *, bmi):
        self.bmi = bmi
        self.levels = dict(relations.LIMITS)
        if bmi:
            self.levels = dict(age=self.levels['age'], sbp=self.levels['sbp'],
                               bmi=(18.5, 29.25, math.nextafter(40., 0.)))
        self.ends = {k: (f'{k}:{lo}:+0', 'bmi:40:-1' if k == 'bmi' else f'{k}:{hi}:+0')
                     for k, (lo, _, hi) in self.levels.items()}
        self.names = [BASE, *(n for pair in self.ends.values() for n in pair), *FLAGS, HIGH]
        self.layout = [*COEF, HIGH, *(pair[0] for k, pair in self.ends.items() if k not in ('age', 'sbp'))]
        self.weights = {k: math.log(mid/lo)/math.log(hi/lo) for k, (lo, mid, hi) in self.levels.items()}
        # Each row of A z = 0 starts from the observed output minus its prediction.
        unit = dict(zip(self.names, np.eye(len(self.names)), strict=True))
        rows = [unit[BASE] - (1-self.weights[k])*unit[lo] - self.weights[k]*unit[hi]
                for k, (lo, hi) in self.ends.items()]
        rows.append(unit[HIGH] - sum(c*unit[k] for k, c in COEF.items()) + (2+ALPHA+BETA)*unit[BASE])
        self.matrix = np.array(rows)

    def layouts(self):
        """For a given set of answers, solve only for the unobserved coordinates."""
        constraints, n = self.matrix.shape
        d = n - constraints
        for chosen in combinations(range(n), d):
            missing = [i for i in range(n) if i not in chosen]
            block = self.matrix[:, missing]
            rank = d - constraints + int(np.linalg.matrix_rank(block, tol=1e-10))
            gain = ''
            if rank == d:
                prediction = np.linalg.solve(block, -self.matrix[:, chosen])
                gain = round(max(1., float(np.abs(prediction).sum(axis=1).max())), 9)
            yield dict(anchors=';'.join(self.names[i] for i in chosen), rank=rank, gain_z=gain)

    def residual(self, sex, p):
        """Use the nonlinear checks, not linearized residuals, to accept a witness."""
        if not all(0 < p[k] < 100 for k in self.names if k != HIGH) or not 0 <= p[HIGH] <= 100:
            raise ValueError('invalid structural response')
        base = p[BASE]
        smoker, diabetes, treated = (p[k] for k in FLAGS)
        if not (base < min(smoker, diabetes, treated) and (smoker > diabetes if sex else smoker < diabetes)):
            raise ValueError('flag order failed')
        errors = []
        for k, (lo, hi) in self.ends.items():
            if not (p[hi] < base < p[lo] if k == 'hdl_chol' else p[lo] < base < p[hi]):
                raise ValueError(f'{k}: direction failed')
            prediction = relations._interior(relations._linear(p[lo]), relations._linear(p[hi]), self.levels[k])
            errors.append(abs(base-prediction))
        components = base, p[AGE], smoker, diabetes, treated, p[PRESSURE]
        errors.append(abs(p[HIGH] - relations._high(*map(relations._linear, components))))
        return max(errors)

    def bounds(self, ref, radius, screen):
        """Monotone inversion: bound the interior first, then the missing endpoints."""
        uncertainty = radius + screen + PAD
        residual = screen + PAD
        worst = {}
        for side in (-1, 1):
            # The high-case prediction can differ both from its submitted score
            # and from the workbook. All predictor coefficients here are positive.
            drivers = sum(c*relations._linear(ref[k] + side*uncertainty) for k, c in COEF.items())
            high = relations._linear(ref[HIGH] - side*(uncertainty + residual))
            base = relations._risk((drivers - high) / (2+ALPHA+BETA)) + side*PAD
            errors = {BASE: abs(base-ref[BASE]) + radius}
            target = relations._linear(base + side*residual)
            for k, (lo, hi) in self.ends.items():
                w = self.weights[k]
                missing, given, weight = (hi, lo, w) if lo in self.layout else (lo, hi, 1-w)
                other = relations._linear(ref[given] - side*uncertainty)
                value = relations._risk((target-(1-weight)*other) / weight) + side*PAD
                errors[missing] = abs(value-ref[missing]) + radius
            if not self.bmi:
                for field in ('total_chol', 'hdl_chol'):
                    errors['equivalent:' + field] = errors[BASE] + residual
            for name, value in errors.items():
                worst[name] = max(worst.get(name, 0.), _upper(value))
        return worst

    def omissions(self, sex, ref, radius, bounds):
        """One counterexample suffices for necessity. A failed search proves nothing."""
        scores = np.array([ref[k] for k in self.names])
        derivative = -(100-scores)*np.log1p(-scores/100)
        heads = [0]*len(self.ends) + [-1]
        jacobian = self.matrix * derivative[heads, None] / derivative
        for i, key in enumerate(self.names):
            if key in bounds and bounds[key] <= 1:
                yield dict(omitted=key, result='implied', bound_tau=bounds[key], offsets_tau='')
                continue
            changes = _candidate(jacobian, i)
            result = 'unresolved'
            if changes is not None:
                trial = dict(zip(self.names, scores + changes*TOL, strict=True))
                if (self.residual(sex, trial) <= TOL and abs(trial[key]-ref[key]) > TOL + radius
                        and all(abs(trial[k]-ref[k]) + radius <= TOL for k in self.names if k != key)):
                    result = 'counterexample'
            offsets = ''
            if result == 'counterexample':
                offsets = ';'.join(f'{k}={x:.6f}' for k, x in zip(self.names, changes, strict=True) if x)
            yield dict(omitted=key, result=result, bound_tau='', offsets_tau=offsets)


def _candidate(jacobian, omitted):
    # Fix one displacement at +1. Minimize the largest other displacement
    # or first-order residual. Move halfway into the resulting slack.
    n = jacobian.shape[1]
    matrix = np.vstack((np.delete(np.eye(n), omitted, axis=0), jacobian))
    inequalities = np.vstack((matrix, -matrix))
    limits = [(None, None)]*n + [(0, None)]
    limits[omitted] = (1, 1)
    sol = linprog([0]*n + [1], A_ub=np.column_stack((inequalities, -np.ones(len(inequalities)))),
                  b_ub=np.zeros(len(inequalities)), bounds=limits, method='highs-ds')
    if not sol.success:
        raise ValueError(f'counterexample search: {sol.message}')
    if sol.fun >= 1:
        return None
    return np.round(sol.x[:-1] * ((1+1/sol.fun)/2), 6)
