# SPDX-License-Identifier: MIT
"""Post hoc checks on known inputs only. Never change scores or adjudication."""

import hashlib
import math

import numpy as np
from scipy.optimize import linprog

from . import worked
from .registry import HERE, PROTOCOL, read_json

# Transcribed from the SCORE2 authors' Table 1 (ehab761) and SCORE2-OP
# supplementary methods Tables 1 and 3. No call to the package under test.
# Chart profiles exclude diabetes. Terms: age, smoking, SBP, TC, HDL, then
# age times each of the other four terms. Region order is fixed below.
REGIONS = ('low', 'moderate', 'high', 'very_high')
CHART = {
    ('SCORE2', 'male'): (
        (.3742, .6012, .2777, .1458, -.2698, -.0755, -.0255, -.0281, .0426), .9605, 0,
        ((-.5699, .7476), (-.1565, .8009), (.3207, .9360), (.5836, .8294))),
    ('SCORE2', 'female'): (
        (.4648, .7744, .3131, .1002, -.2606, -.1088, -.0277, -.0226, .0613), .9776, 0,
        ((-.7380, .7019), (-.3143, .7701), (.5710, .9369), (.9412, .8329))),
    ('SCORE2-OP', 'male'): (
        (.0634, .3524, .0094, .0850, -.3564, -.0247, -.0005, .0073, .0091), .7576, .0929,
        ((-.34, 1.19), (.01, 1.25), (.08, 1.15), (.05, .70))),
    ('SCORE2-OP', 'female'): (
        (.0789, .4921, .0102, .0605, -.3040, -.0255, -.0004, -.0009, .0154), .8082, .2290,
        ((-.52, 1.01), (-.10, 1.10), (.38, 1.09), (.38, .69))),
}


def article_cells(task, cases):
    """Rebuild Figure 3 from the guideline plus the independently read differences."""
    receipt = read_json(HERE / 'fixtures/figure3.json')[task]
    changes = receipt['article_guideline']
    article = {}
    for i, p, guideline in cases:
        age, sbp = int(p['age']-2.5), p['sbp']-10
        nonhdl = p['total_chol']-p['hdl_chol']-.5
        key = (f"{p['region']} {p['sex']} {p['smoker']} {age}-{age+4} {sbp}-{sbp+19} "
               f'{nonhdl:.1f}-{nonhdl+.9:.1f}')
        value, expected = changes.pop(key, (guideline, guideline))
        if expected != guideline:
            raise ValueError(f'guideline transcription differs: {key}')
        article[i] = value
    if changes or hashlib.sha256(bytes(article.values())).hexdigest() != receipt['sha256']:
        raise ValueError(f'{task}: Figure 3 grid differs')
    return article


def _terms(p, older):
    if p['diabetes']:
        raise ValueError('diabetes is outside the chart comparison')
    age = p['age']-73 if older else (p['age']-60)/5
    sbp = p['sbp']-150 if older else (p['sbp']-120)/20
    hdl = p['hdl_chol']-1.4 if older else (p['hdl_chol']-1.3)/.5
    factors = p['smoker'], sbp, p['total_chol']-6, hdl
    return (age, *factors, *(age*f for f in factors))


def _feasible(x, region, cells, offset, beta, scales, scale_half, beta_half):
    """Can one shared slope vector and four scale pairs reproduce every cell?

    Let z = log(-log(1-p)), q = 1/b and k = a/b for calibration a+b*LP.
    Then q*z_lo < X beta + offset + k < q*z_hi is linear. Maximize the
    smallest margin. Baseline survival, center and profile inputs stay fixed.
    """
    lo, hi = np.log(-np.log1p(-(cells + np.array([[-.5], [.5]]))/100))
    r = np.eye(len(scales))[region]
    # Unknowns: beta, k by region, q by region, common interior margin.
    top = np.column_stack((x, r, -r*hi[:, None], np.ones(len(x))))
    bottom = np.column_stack((-x, -r, r*lo[:, None], np.ones(len(x))))
    a, b = scales.T
    # (a-half)*q <= k <= (a+half)*q, with strictly positive q.
    limits = np.zeros((2*len(a), top.shape[1]))
    limits[:, len(beta):-1] = np.block([[np.eye(len(a)), -np.diag(a+scale_half)],
                                       [-np.eye(len(a)), np.diag(a-scale_half)]])
    bounds = [(v-beta_half, v+beta_half) for v in beta] + [(None, None)]*len(a)
    bounds.extend((1/(v+scale_half), 1/(v-scale_half)) for v in b)
    objective = np.zeros(top.shape[1])
    objective[-1] = -1
    sol = linprog(objective, A_ub=np.vstack((top, bottom, limits)),
                  b_ub=np.repeat([-offset, offset, 0.], [len(x), len(x), len(limits)]),
                  bounds=[*bounds, (None, None)], method='highs',
                  options={'primal_feasibility_tolerance': 1e-9, 'dual_feasibility_tolerance': 1e-9})
    if not sol.success or abs(sol.x[-1]) <= 1e-8:
        raise ValueError('chart precision sensitivity inconclusive')
    if sol.x[-1] < 0:
        return False
    # Independently check the witness in percentage space; never use it to score.
    slopes = sol.x[:len(beta)]
    k, q = np.split(sol.x[len(beta):-1], 2)
    z = (x @ slopes + offset + k[region]) / q[region]
    if (np.any(abs(slopes-beta) > beta_half+1e-9) or np.any(abs(k/q-a) > scale_half+1e-9)
            or np.any(abs(1/q-b) > scale_half+1e-9) or np.any(abs(-100*np.expm1(-np.exp(z))-cells) >= .5)):
        raise ValueError('invalid chart precision witness')
    return True


def _summary(task, scope, source, actual, reference):
    errors = np.abs(np.asarray(actual, float) - reference)
    if not np.all(np.isfinite(errors)):
        raise ValueError(f'{task}: missing calculation')
    return dict(task=task, scope=scope, calculation=source, n=len(errors),
                over_tolerance=int((errors > PROTOCOL['agreement']['tolerance_pp']).sum()),
                max_abs_pp=float(errors.max()), article_misses='', guideline_misses='', different_cells='',
                article_scales_only='', article_scales_and_slopes='', guideline_scales_and_slopes='')


def check(batch, scores, summaries):
    """Compare unrounded calculations once per input, not once per publication."""
    t, src = batch.task, batch.source
    if t.startswith('Reynolds-') and src == 'paper':
        expected = [worked.reynolds(p)[0] for _, p, _ in batch.cases]
        summaries.append(_summary(t, 'worked examples', 'printed Model B equation', scores, expected))
    elif src == 'MESA Table 2':
        summaries.append(_summary(t, 'Figures 2 and 6 and 29 age-eligible inputs', 'printed Table 2 equation',
                                  scores, [v for _, _, v in batch.cases]))
    elif src == 'Appendix 2 recalculated':
        summaries.append(_summary(t, 'known inputs', 'Appendix 2 B13 (LibreOffice)', scores,
                                  [v for _, _, v in batch.cases]))
    elif src == 'ESC chart':
        article = article_cells(t, batch.cases)
        older = t == 'SCORE2-OP'
        for sex in ('male', 'female'):
            rows = [(p, y, article[i], s) for (i, p, y), s in zip(batch.cases, scores, strict=True) if p['sex'] == sex]
            profiles, guideline, original, actual = zip(*rows)
            beta, base, center, scales = CHART[t, sex]
            beta, scales = np.array(beta), np.array(scales)
            x = np.array([_terms(p, older) for p in profiles])
            region = np.array([REGIONS.index(p['region']) for p in profiles])
            offset = math.log(-math.log(base))-center
            a, b = scales[region].T
            reference = -100*np.expm1(-np.exp(a + b*(x @ beta + offset)))
            row = _summary(t, sex, 'printed equation at inferred inputs', actual, reference)
            categories = np.floor(np.asarray(actual)+.5)
            original, guideline = np.array(original), np.array(guideline)
            row.update(article_misses=int((categories != original).sum()),
                       guideline_misses=int((categories != guideline).sum()),
                       different_cells=int((original != guideline).sum()))

            def feasible(cells, width):
                return _feasible(x, region, cells, offset, beta, scales, .005 if older else .00005, width)

            row['article_scales_only'] = feasible(original, 0.)
            joint = row['article_scales_only'] or feasible(original, .00005)
            row['article_scales_and_slopes'] = joint
            row['guideline_scales_and_slopes'] = feasible(guideline, .00005) if row['different_cells'] else joint
            summaries.append(row)
        return article
