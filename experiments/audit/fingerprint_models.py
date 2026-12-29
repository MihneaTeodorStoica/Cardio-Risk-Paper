# SPDX-License-Identifier: MIT
"""Numerical hypotheses for local display checks. No calculator or clinical API."""

from dataclasses import dataclass
from decimal import Decimal as D
from functools import lru_cache

from .enclosure import Interval, enclose


@lru_cache(maxsize=256)
def log(x):
    # Measured CAC=0 and hsCRP=1 give exactly zero, not an uncertain sign.
    return enclose(0) if x == 1 else enclose(x).ln()


def transform(pp):
    """Log cumulative hazard at an interior display edge, in percentage points."""
    return (-((100-enclose(pp))/100).ln()).ln()


def score(z):
    return 100 * (1-(-z.exp()).exp())


def _half(value):
    return D(5).scaleb(value.as_tuple().exponent-1)


@dataclass(frozen=True, slots=True)
class Equation:
    beta: dict
    survival: D
    center: D | None = None

    def hazard_log(self, factors):
        predictor = sum(factors[k]*b for k, b in self.beta.items())
        return (-log(self.survival)).ln() + predictor - (self.center or 0)

    def limits(self):
        """Offsets from printed constants, with survival on the log-hazard scale."""
        s = self.survival
        width = _half(s)
        survival = (-Interval(s-width, s+width).ln()).ln() - (-log(s)).ln()
        bounds = {'survival': survival}
        if self.center is not None:
            h = _half(self.center)
            bounds['center'] = Interval(-h, h)
            bounds['joint-offset'] = survival - bounds['center']
        for name, value in self.beta.items():
            h = _half(value)
            bounds['slope:'+name] = Interval(-h, h)
        return bounds


def _equation(names, values, survival, center=None):
    # Retain trailing zeros: they set the half-last-digit sensitivity limits.
    return Equation(dict(zip(names.split(), map(D, values.split()), strict=True)),
                    D(survival), D(center) if center else None)


# McClelland et al., JACC 2015 Table 2, reference categories female and White.
_MESA = 'age male chinese african_american hispanic diabetes smoker total_chol hdl_chol lipid_meds sbp bp_meds family_history'
MESA = {
    'MESA-CHD': _equation(_MESA, '.0455 .7496 -.5055 -.2111 -.1900 .5168 .4732 .0053 -.0140 .2473 .0085 .3381 .4522', '.99963'),
    'MESA-CHD-CAC': _equation(_MESA+' log1p_cac', '.0172 .4079 -.3475 .0353 -.0222 .3892 .3717 .0043 -.0114 .1206 .0066 .2278 .3239 .2743', '.99833'),
}

# Ridker et al., male Appendix C and female Box (Model B). The Cook numbers
# are an arithmetic alternative, not a statement about the program's horizon.
_REYNOLDS = 'age sbp total_chol hdl_chol smoker hscrp parental_history'
REYNOLDS = {
    'Reynolds-Men': _equation(_REYNOLDS, '4.385 2.607 .963 -.772 .405 .102 .541', '.8990', '33.097'),
    'Reynolds-Women': _equation(_REYNOLDS, '.0799 3.137 1.382 -1.172 .818 .180 .438', '.98634', '22.325'),
}
_COOK = _equation(_REYNOLDS, '.07988 3.13693 1.38163 -1.17186 .81795 .17989 .43770', '.989057', '22.324591018')

# Goff et al., Appendix 7 Table A. Each sex and race equation has its own
# constants. The last two columns give Plus survival and the Omnibus mean.
_WHITE = 'age total_chol age_tc hdl_chol age_hdl treated untreated smoker age_smoker diabetes'
_BLACK = 'age total_chol hdl_chol treated untreated smoker diabetes'
_BW = _BLACK+' age_hdl age_treated age_untreated'
_PCE = {
    'female/white': (_equation(_WHITE+' age_sq', '-29.799 13.540 -3.114 -13.578 3.149 2.019 1.957 7.574 -1.665 .661 4.884', '.9665', '-29.18'), '.96652', '-29.1817'),
    'male/white': (_equation(_WHITE, '12.344 11.853 -2.664 -7.990 1.769 1.797 1.764 7.837 -1.795 .658', '.9144', '61.18'), '.91436', '61.1816'),
    'female/african_american': (_equation(_BW, '17.114 .940 -18.920 29.291 27.820 .691 .874 4.475 -6.432 -6.087', '.9533', '86.61'), '.95334', '86.6081'),
    'male/african_american': (_equation(_BLACK, '2.469 .302 -.307 1.916 1.809 .549 .645', '.8954', '19.54'), '.89536', '19.5425'),
}
_PLUS_BW = _equation(_BW, '17.1141 .9396 -18.9196 29.2907 27.8197 .6908 .8738 4.4748 -6.4321 -6.0873', '.95334', '86.61')


@dataclass(frozen=True, slots=True)
class Prediction:
    branch: str
    printed: Equation
    factors: dict
    z: Interval
    scores: dict

    def factor(self, mechanism):
        if mechanism.startswith('slope:'):
            return self.factors[mechanism[6:]]
        return enclose(-1 if mechanism == 'center' else 1)


def _mesa(task, p):
    eq = MESA[task]
    terms = {k: enclose(D(str(p[k]))) for k in eq.beta if k in p}
    terms['male'] = enclose(int(p['sex'] == 'male'))
    for race in ('chinese', 'african_american', 'hispanic'):
        terms[race] = enclose(int(p['race'] == race))
    if task == 'MESA-CHD-CAC':
        terms['log1p_cac'] = (1+enclose(D(str(p['cac'])))).ln() if p['cac'] else enclose(0)
    z = eq.hazard_log(terms)
    coarse = Equation(eq.beta, eq.survival.quantize(D('0.0001')))
    return Prediction(task, eq, terms, z, {'table2': score(z), 'four-place': score(coarse.hazard_log(terms))})


def _reynolds(task, p):
    if p['diabetes'] or p.get('hba1c') is not None:
        raise ValueError('only the non-diabetic Reynolds branches are compared')
    eq = REYNOLDS[task]
    terms = {k: log(D(str(p[k]))) for k in ('sbp', 'total_chol', 'hdl_chol', 'hscrp')}
    terms.update(age=log(p['age']) if task == 'Reynolds-Men' else enclose(p['age']),
                 smoker=enclose(p['smoker']), parental_history=enclose(p['parental_history']))
    z = eq.hazard_log(terms)
    values = {'model-b': score(z)}
    if task == 'Reynolds-Women':
        cook = _COOK.hazard_log(terms)
        hybrid = Equation(_COOK.beta, eq.survival, _COOK.center)
        values.update(cook=score(cook), hybrid=score(hybrid.hazard_log(terms)),
                      extrapolated=score(cook+log(D('1.25'))))
    return Prediction(task, eq, terms, z, values)


def _pce(p):
    race = 'white' if p['race'] == 'other' else p['race']
    branch = p['sex']+'/'+race
    eq, survival, center = _PCE[branch]
    age, sbp, tc, hdl = (log(D(str(p[k]))) for k in ('age', 'sbp', 'total_chol', 'hdl_chol'))
    treated, untreated = sbp*p['bp_treated'], sbp*(1-p['bp_treated'])
    terms = dict(age=age, age_sq=age*age, total_chol=tc, hdl_chol=hdl, age_tc=age*tc, age_hdl=age*hdl,
                 treated=treated, untreated=untreated, age_treated=age*treated, age_untreated=age*untreated,
                 smoker=enclose(p['smoker']), age_smoker=age*p['smoker'], diabetes=enclose(p['diabetes']))
    z = eq.hazard_log(terms)
    plus = _PLUS_BW if branch == 'female/african_american' else Equation(eq.beta, D(survival), eq.center)
    newer = plus.hazard_log(terms)
    return Prediction(branch, eq, terms, z, {'table-a': score(z), 'plus': score(newer),
                                            'omnibus': score(newer+eq.center-D(center))})


def predict(task, profile):
    if task in MESA:
        return _mesa(task, profile)
    if task in REYNOLDS:
        return _reynolds(task, profile)
    if task == 'PCE-2013':
        return _pce(profile)
    raise ValueError('unsupported fingerprint task')
