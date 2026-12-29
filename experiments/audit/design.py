# SPDX-License-Identifier: MIT
"""Pre-data operating characteristics. No generator, fit, result or clinical decision."""

import math
from statistics import NormalDist

from experiments.public_synthetic.report import _wilson
from . import bundle, gates
from .registry import MARGINS, PROTOCOL, SPECS, TASKS


def upper_bound(failures, n, alpha):
    if not 0 <= failures <= n or not 0 < alpha < 1:
        raise ValueError('invalid binomial arguments')
    if not n:
        return None
    if not failures:
        return -math.expm1(math.log(alpha)/n)
    if failures == n:
        return 1.
    from scipy.stats import beta
    return float(beta.ppf(1-alpha, failures+1, n-failures))


def _least_n(k, limit, alpha):
    # The (k+1)th event occurs after n trials iff Bin(n, limit) <= k.
    # Invert that waiting-time distribution, then enforce the scoring rule at ties.
    if not k:
        n = math.ceil(math.log(alpha)/math.log1p(-limit))
    else:
        from scipy.stats import nbinom
        n = k + 1 + int(nbinom.isf(alpha, k+1, limit))
    while n > k+1 and upper_bound(k, n-1, alpha) <= limit:
        n -= 1
    while upper_bound(k, n, alpha) > limit:
        n += 1
    return n


def capacity(n, limit, alpha):
    """Largest passing count at fixed n. None means that even zero cannot pass."""
    if n < 1 or not 0 <= limit <= 1:
        raise ValueError('invalid rate design')
    best = upper_bound(0, n, alpha)
    minimum = None if limit == 0 else 1 if limit == 1 else _least_n(0, limit, alpha)
    lo, hi = -1, n+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if upper_bound(mid, n, alpha) <= limit:
            lo = mid
        else:
            hi = mid
    return dict(n=n, allowed=limit, alpha=alpha, best_upper=best, assessable=lo >= 0,
                minimum_n_zero=minimum, max_failures=lo if lo >= 0 else None)


def minimum_n(limit, alternative, alpha, target):
    """First n attaining the requested one-bound power, not a monotone search in n."""
    from scipy.stats import binom
    if not 0 <= alternative < limit < 1 or not 0 < target < 1 or not 0 < alpha < 1:
        raise ValueError('require a lower alternative and interior limit, alpha and power')
    # Between successive passing-count increases power can only fall. Test each
    # first feasible n in order, never interpolate across a discrete power drop.
    k = 0
    while True:
        n = _least_n(k, limit, alpha)
        if binom.cdf(k, n, alternative) >= target:
            return n
        k += 1


def power(n, limit, alternative, m, target, total_alpha):
    from scipy.stats import binom
    if m < 1:
        raise ValueError('power requires a nonempty family')
    alpha = total_alpha/m
    result = capacity(n, limit, alpha)
    k = result['max_failures']
    p = 0. if k is None else float(binom.cdf(k, n, alternative))
    return result | dict(alternative=alternative, power_one=p, target=target,
                         minimum_n_power=minimum_n(limit, alternative, alpha, target),
                         all_lower_if_identical=max(0., 1-m*(1-p)), all_upper_if_identical=p)


def scenarios():
    plan, grid = PROTOCOL['run'], PROTOCOL['design_audit']
    fits = len(plan['fit_seeds'])*len(PROTOCOL['fit']['arms'])
    available = PROTOCOL['reference']['executable']
    implemented = [t for t in TASKS if SPECS[t]['implementation']]

    def maximum(tasks):
        return fits * sum(1 + 2*bool(SPECS[t]['bands']) for t in tasks)

    families = [('one unadjusted bound', 1), ('one supported rate', fits), ('two supported rates', 2*fits),
                ('three supported rates', 3*fits), ('executable capacity', maximum(available)),
                ('implementation ceiling', maximum(implemented))]
    for scope, m in families:
        for limit in grid['candidate_limits']:
            result = power(plan['n']['broad'], limit, limit*grid['alternative_fraction'], m,
                           grid['target_power'], PROTOCOL['clinical']['alpha'])
            yield dict(scenario=scope, hypothetical_bounds=m, **result)


def broad_precision(n, grid):
    """Worst-case Bernoulli planning envelope, not precision for a fitted model's MAE."""
    se, width = grid['max_mcse_pp'], grid['max_wilson_half_width_pp']
    if n < 1 or not (0 < se < 50 and 0 < width < 50):
        raise ValueError('invalid broad precision target or denominator')
    z = NormalDist().inv_cdf(.975)
    # Both maxima occur at p = 1/2. For odd n the continuous envelope is conservative.
    mcse_n = math.ceil((50/se)**2)
    wilson_n = math.ceil(z*z*((50/width)**2-1))
    return dict(n=n, target_mcse_pp=se, target_wilson95_half_width_pp=width,
                worst_mcse_pp=50/math.sqrt(n),
                worst_wilson95_half_width_pp=round(50*z/math.sqrt(n+z*z), 12),
                minimum_n_mcse=mcse_n, minimum_n_wilson_envelope=wilson_n,
                meets_both=n >= max(mcse_n, wilson_n))


def precision():
    grid = PROTOCOL['design_audit']
    alpha = PROTOCOL['clinical']['alpha']
    ref, plan = PROTOCOL['reference'], PROTOCOL['run']
    sizes = [('manual size only; not random', ref['manual_n']), ('executable per task', ref['n']),
             ('independent broad per task', plan['n']['broad'])]
    for scope, n in sizes:
        for rate in grid['detection_rates']:
            yield dict(scenario=scope, n=n, hypothetical_rate=rate, expected=n*rate,
                       iid_detection=-math.expm1(n*math.log1p(-rate)),
                       iid_n_for_95pct_detection=math.ceil(math.log(.05)/math.log1p(-rate)),
                       iid_zero_upper=upper_bound(0, n, alpha), mcse_pp=100*math.sqrt(rate*(1-rate)/n))


def near_yield():
    from scipy.stats import beta, binom
    n = PROTOCOL['run']['n']['near']
    target = PROTOCOL['sampling']['per_side']
    for q in PROTOCOL['design_audit']['slice_yields']:
        yield dict(candidates=n, target_per_side=target, hypothetical_yield=q,
                   expected=n*q, probability_fill=float(binom.sf(target-1, n, q)),
                   yield_for_95pct_fill=float(beta.ppf(.95, target, n-target+1)))


def _rounded(rows):
    # Planning output only. Formal decisions use unrounded bounds.
    for r in rows:
        yield {k: format(x, '.10g') if isinstance(x, float) else x for k, x in r.items()}


def write(out):
    n = PROTOCOL['run']['n']['broad']
    z = NormalDist().inv_cdf
    target = PROTOCOL['design_audit']['target_power']
    bundle.write_csv(out / 'power.csv', _rounded(scenarios()))
    bundle.write_csv(out / 'precision.csv', _rounded(precision()))
    bundle.write_csv(out / 'near-yield.csv', _rounded(near_yield()))
    # A ceiling over implemented tasks is not a reviewed roster or a set of approvals.
    implemented = [t for t in TASKS if SPECS[t]['implementation']]
    bundle.write_json(out / 'design.json', dict(
        stage='planning only; no observations or clinical decisions',
        supported_limits=[t for t in TASKS if MARGINS[t]['status'] == 'established'],
        supported_bounds_if_all_implemented=gates.multiplicity(implemented),
        resolution_if_all_implemented=gates.resolution(implemented),
        broad_n=n, expected_in_upper_percent=n/100,
        broad_precision=broad_precision(n, PROTOCOL['design_audit']),
        wilson95_at_one_percent=[round(v, 12) for v in _wilson(n//100, n)],
        wilson95_at_half=[round(v, 12) for v in _wilson(n//2, n)],
        paired_mae_conditional_normal_approximation=dict(
            unit='multiples of the effective SD; sum independent stratum variances of fixed-weight paired profile differences after averaging fits',
            half_width_95=round(z(.975)/math.sqrt(n), 12), target_power=target,
            detectable_shift_two_sided=round((z(.975)+z(target))/math.sqrt(n), 12)),
        scope='Wilson intervals are pointwise. Power concerns hypothetical exact bounds only. No clinical decisions. The joint range assumes the same marginal power, not independent fits. Near-cut yield is per stratum, cut and original side.'))
