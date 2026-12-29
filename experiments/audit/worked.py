# SPDX-License-Identifier: MIT
"""Scalar calculations for published examples. No scoring package or external service."""

from decimal import Decimal
import math

SURVIVAL = {'MESA-CHD': .99963, 'MESA-CHD-CAC': .99833, 'Reynolds-Men': .8990, 'Reynolds-Women': .98634}
CAC_SLOPE = .2743


def interval(value, display, step, cuts=()):
    """Unknown tie convention: endpoints and intersecting cuts are not resolved."""
    delta = abs(Decimal(str(value)) - Decimal(str(display)))
    half = Decimal(str(step)) / 2
    gap = max(Decimal(0), delta - half)
    ambiguous = any(abs(Decimal(str(c)) - Decimal(str(display))) <= half for c in cuts)
    if delta == half or (not gap and ambiguous):
        return 'indeterminate', float(gap)
    return ('disagree' if gap else 'compatible'), float(gap)


def mesa(task, p, *, edge=0, coarse=False):
    """McClelland Table 2, in the published units. The last two options are sensitivities."""
    race = p['race']
    x = (p['age'], p['sex'] == 'male', race == 'chinese', race == 'african_american', race == 'hispanic',
         p['diabetes'], p['smoker'], p['total_chol'], p['hdl_chol'], p['lipid_meds'], p['sbp'],
         p['bp_meds'], p['family_history'])
    if task == 'MESA-CHD-CAC':
        x += (math.log1p(p['cac']),)
        beta = (.0172, .4079, -.3475, .0353, -.0222, .3892, .3717, .0043, -.0114, .1206, .0066,
                .2278, .3239, CAC_SLOPE)
    else:
        beta = (.0455, .7496, -.5055, -.2111, -.1900, .5168, .4732, .0053, -.0140, .2473, .0085,
                .3381, .4522)
    survival = SURVIVAL[task]
    lp = math.sumprod(x, beta)
    if edge:
        # Risk increases in the predictor and decreases in baseline survival.
        lp += edge * .00005 * math.fsum(map(abs, x))
        survival -= edge * .000005
    if coarse:
        survival = round(survival, 4)
    return -100 * math.expm1(math.log(survival) * math.exp(lp))


def reynolds_terms(p):
    if p['diabetes']:
        raise ValueError('Reynolds worked examples are non-diabetic')
    return dict(age=math.log(p['age']) if p['sex'] == 'male' else p['age'],
                sbp=math.log(p['sbp']), total_chol=math.log(p['total_chol']), hdl_chol=math.log(p['hdl_chol']),
                smoker=p['smoker'], hscrp=math.log(p['hscrp']), parental_history=p['parental_history'])


def reynolds(p):
    """Paper, Cook statements, and Cook slopes/center with paper survival."""
    x = reynolds_terms(p).values()
    male = p['sex'] == 'male'
    survival = SURVIVAL['Reynolds-Men' if male else 'Reynolds-Women']

    def risk(beta, center, survival):
        return -100 * math.expm1(math.log(survival) * math.exp(math.sumprod(x, beta) - center))

    if male:
        value = risk((4.385, 2.607, .963, -.772, .405, .102, .541), 33.097, survival)
        return value, value, value
    paper = risk((.0799, 3.137, 1.382, -1.172, .818, .180, .438), 22.325, survival)
    cook = (.07988, 3.13693, 1.38163, -1.17186, .81795, .17989, .43770)
    return paper, risk(cook, 22.324591018, .989057), risk(cook, 22.324591018, survival)
