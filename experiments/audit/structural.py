# SPDX-License-Identifier: MIT
"""Task structure for two regression designs. No scoring software or fitted constants."""

import numpy as np

from .registry import FIELDS, PROTOCOL, SPECS

EQUATION = 'equation_ridge'
SPLINE = 'spline_ridge'
PREVENT = ('PREVENT-ASCVD', 'PREVENT-ASCVD-full')
FRAMINGHAM = ('Framingham-CVD-BMI', 'Framingham-CVD-labs')
SUPPORTED = (*FRAMINGHAM, *PREVENT, 'MESA-CHD-CAC', 'PCE-2013', 'QRISK3', 'SMART2')


def _levels(task, x, key):
    return [x[key] == i for i in range(1, len(FIELDS[task][key]['labels']))]


def _spline(task, x):
    terms = []
    for key, f in FIELDS[task].items():
        if key == 'sex' or key in SPECS[task]['fixed']:
            continue
        v = x[key]
        if f['kind'] == 'category':
            terms.extend(_levels(task, x, key))
        elif f['kind'] == 'flag':
            terms.append(v)
        else:
            z = (v-f['low'])/(f['high']-f['low'])
            if key in SPECS[task]['optional']:
                absent = np.isnan(z)
                terms.append(absent)
                z[absent] = 0.
            terms.extend((z, z*z, z**3))
            terms.extend(np.maximum(z-knot, 0.)**3 for knot in (.25, .5, .75))
    return terms


def _log_terms(x, task, male, black):
    a, s = np.log(x['age']/55), np.log(x['sbp'])
    treated = s*x['bp_treated']
    untreated = s-treated
    sm = x['smoker']
    terms = [a, treated, untreated, sm, x['diabetes']]
    if task == 'Framingham-CVD-BMI':
        return terms + [np.log(x['bmi'])]
    tc, hdl = np.log(x['total_chol']/225), np.log(x['hdl_chol']/60)
    terms.extend((tc, hdl))
    if task == 'PCE-2013':
        if not black:
            terms.extend((a*tc, a*hdl, a*sm))
            if not male:
                terms.append(a*a)
        elif not male:
            terms.extend((a*hdl, a*treated, a*untreated))
    return terms


def _prevent(x):
    # The 10-year ASCVD columns do not use BMI. Separate missing indicators
    # keep absent optional measurements distinct from reference values.
    a = (x['age']-55)/10
    factor = PROTOCOL['units']['cholesterol_mg_dl_to_mmol_l']
    nh = (x['total_chol']-x['hdl_chol'])*factor-3.5
    hdl = x['hdl_chol']*factor-1.3
    low = np.minimum(x['sbp']-110, 0.)
    high = np.maximum(x['sbp'], 110.)-130
    gfr = np.minimum(x['egfr']-60, 0.)
    tx, statin, dm, sm = x['bp_treated'], x['statin'], x['diabetes'], x['smoker']
    terms = [a, nh, hdl, low, high, dm, sm, gfr, np.maximum(x['egfr'], 60.)-90,
             tx, statin, tx*high, statin*nh, a*nh, a*hdl, a*high, a*dm, a*sm, a*gfr]
    if 'sdi' in x:
        sd, ua, hb = x['sdi'], x['uacr'], x['hba1c']
        centered = np.where(np.isnan(hb), 0., hb-5.3)
        terms.extend(((sd >= 4) & (sd <= 6), sd >= 7, np.isnan(sd),
                      np.log(np.where(np.isnan(ua), 1., ua)), np.isnan(ua),
                      centered*(1-dm), centered*dm, np.isnan(hb)))
    return terms


def _qrisk(x, male):
    # Recenter products at simple interior coordinates, not source calibration
    # means. All lower-order terms are present, so this preserves their span.
    age, bmi = x['age']/10, x['bmi']/10
    ages = [age**k-5.**k for k in ((-1, 3) if male else (-2, 1))]
    body = [bmi**-2-2.5**-2, bmi**-2*np.log(bmi)-2.5**-2*np.log(2.5)]
    pressure = x['sbp']-145
    varying = [*_levels('QRISK3', x, 'smoking'), *_levels('QRISK3', x, 'diabetes'),
               x['af'], x['corticosteroids'], x['migraine'], x['ckd'], x['bp_treated'],
               x['family_history'], x['erectile_dysfunction'] if male else x['sle'],
               *body, pressure, x['townsend']]
    return [*ages, *varying, *_levels('QRISK3', x, 'ethnicity'), x['chol_hdl_ratio'], x['sbp_sd'],
            x['atypical_antipsychotics'], x['rheumatoid_arthritis'], x['severe_mental_illness'],
            *([x['sle']] if male else []), *(a*term for a in ages for term in varying)]


def _pooled(task, x):
    if task == 'MESA-CHD-CAC':
        return [x[k] for k in x if k not in ('race', 'cac')] + _levels(task, x, 'race') + [np.log1p(x['cac'])]
    # SMART2 has a region offset, not a separate set of slopes per region.
    terms = [x[k] for k in x if k not in ('region', 'hscrp', 'non_hdl_chol')]
    return terms + _levels(task, x, 'region') + [np.log(x['hscrp']), np.log(x['non_hdl_chol']),
            x['age']**2, x['egfr']**2, x['years_since_diagnosis']**2]


def features(task, rows, arm):
    fields = FIELDS[task]
    x = dict(zip(fields, np.asarray(rows, dtype='<f8').reshape(-1, len(fields)).T, strict=True))
    if arm == EQUATION and task not in SUPPORTED:
        raise ValueError(f'{task}: no approved equation design')
    if arm == EQUATION and task in ('MESA-CHD-CAC', 'SMART2'):
        return np.column_stack(_pooled(task, x))
    # Fit branch intercepts and active slopes only; leave one global intercept.
    common = _spline(task, x) if arm == SPLINE else _prevent(x) if task in PREVENT else None
    columns = []
    for male in (False, True):
        use = x['sex'] == male
        by_race = arm == EQUATION and task == 'PCE-2013'
        for black in (False, True) if by_race else (False,):
            mask = use & ((x['race'] == 1) == black) if by_race else use
            if columns:
                columns.append(mask)
            if common is not None:
                terms = common
            elif task == 'QRISK3':
                terms = _qrisk(x, male)
            else:
                terms = _log_terms(x, task, male, black)
            columns.extend(mask*v for v in terms)
    return np.column_stack(columns)


def standardize(x, scale=None):
    """Consume this design in place. Infer moments only on a training prefix."""
    if scale is None:
        low = x.min(axis=0)
        constant = low == x.max(axis=0)
        mean, sd = x.mean(axis=0), x.std(axis=0)
        mean[constant], sd[constant] = low[constant], 1.
        scale = mean, sd
    x -= scale[0]
    x /= scale[1]
    return scale


def response(task, arm, fractions):
    if arm != EQUATION:
        return fractions, 'fraction', 0
    p = np.clip(fractions, 1e-12, 1-1e-12)
    count = int((p != fractions).sum())
    if task in PREVENT:
        return np.log(p)-np.log1p(-p), 'log odds', count
    return np.log(-np.log1p(-p)), 'log cumulative hazard', count


def inverse(task, arm, linear):
    if arm != EQUATION:
        return linear
    if not np.isfinite(linear).all():
        raise ValueError('nonfinite regression predictor')
    if task in PREVENT:
        return np.exp(-np.logaddexp(0., -linear))
    # exp(z) can exceed binary64 while the risk rounds to one.
    with np.errstate(over='ignore'):
        return -np.expm1(-np.exp(linear))
