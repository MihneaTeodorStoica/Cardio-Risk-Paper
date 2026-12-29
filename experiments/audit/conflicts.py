# SPDX-License-Identifier: MIT
"""Post hoc source comparisons on known cases only. Never supply labels or adjudicate."""

from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass
from functools import cached_property
import math
import re

from . import (
    band_audit, bundle, chart_conflicts, diabetes_displays, display_contrasts,
    esc_cells, esc_sensitivity, gates, reconcile, sources, versions, worked,
)
from .comparisons import TOL, cuts_for
from .registry import unique

PROGRAMS = {'SCORE2': 'score2risk.ado', 'SCORE2-OP': 'score2oprisk.ado', 'SCORE2-Diabetes': 'score2dmrisk.ado'}
MESA_SUBSET = 'MESA archived displays (within wrapper)'


def _cloglog(percent):
    return math.log(-math.log1p(-percent/100))


def _offsets(rows):
    # With all other terms fixed, one slope change d shifts each log hazard by x*d.
    # The same d must work for every printed value, including any rows with x=0.
    male = rows[0][1]['sex'] == 'male'
    terms = [worked.reynolds_terms(p) for _, p, _, _ in rows]
    feasible = []
    for key in terms[0]:
        half = .00005 if key == 'age' and not male else .0005
        low, high = -half, half
        for (_, _, display, actual), factors in zip(rows, terms, strict=True):
            x = factors[key]
            if not x:
                if abs(display-actual) >= .05:
                    break
                continue
            ends = [(_cloglog(display+e)-_cloglog(actual))/x for e in (-.05, .05)]
            low, high = max(low, min(ends)), min(high, max(ends))
            if low >= high:
                break
        else:
            feasible.append(key)
    return ';'.join(feasible)


def _bounds(data):
    for (task, source), (cases, scores, _) in data.items():
        mesa = task.startswith('MESA-')
        if source not in ('MESA Figure 2', 'MESA Figure 6', 'MESA archived displays', MESA_SUBSET) and not (
                task.startswith('Reynolds-') and source == 'paper'):
            continue
        # Keep one-sided rejections in the ledger, not the numerical intervals.
        rows = [(*case, actual) for case, actual in zip(cases, scores, strict=True) if actual is not None]
        positive = [(math.log1p(p['cac']), y, x) for _, p, y, x in rows if p.get('cac', 0) > 0]

        def slope_bound(edge, extreme):
            if not positive:
                return ''
            return worked.CAC_SLOPE + extreme((_cloglog(y+edge)-_cloglog(x))/z for z, y, x in positive)

        survival = worked.SURVIVAL[task]
        half = .00005 if task == 'Reynolds-Men' else .000005
        # S=(1-p)^exp(-LP). S decreases with p. Endpoints are not evidence of a tie rule.
        def inverse(display, actual):
            return math.exp(math.log1p(-display/100)*math.log(survival)/math.log1p(-actual/100))

        lo = max(inverse(y+.05, x) for _, _, y, x in rows)
        hi = min(inverse(y-.05, x) for _, _, y, x in rows)
        # A center shift d is equivalent to replacing S with S**exp(-d).
        def with_center(width):
            lower = (survival-width)**math.exp(.0005)
            upper = (survival+width)**math.exp(-.0005)
            return max(lo, lower) < min(hi, upper)
        yield dict(task=task, source=source, n=len(rows), survival=survival, half_last_digit=half,
                   joint_lower=lo, joint_upper=hi,
                   within_precision=max(lo, survival-half) < min(hi, survival+half),
                   center_only='' if mesa else with_center(0.),
                   survival_and_center='' if mesa else with_center(half),
                   nearest_misses=sum(versions.rounded(x) != y for _, _, y, x in rows),
                   truncation_misses=sum(math.floor(x*10)/10 != y for _, _, y, x in rows),
                   four_decimal_survival_misses=sum(versions.rounded(worked.mesa(task, p, coarse=True)) != y
                                                    for _, p, y, _ in rows) if mesa else '',
                   compatible_single_slopes='' if mesa else _offsets(rows),
                   positive_cac_n=len(positive) if task == 'MESA-CHD-CAC' else '',
                   cac_slope_lower=slope_bound(-.05, max), cac_slope_upper=slope_bound(.05, min))


def cook_models(root):
    """Extract the four AHA/ACC numeric predictors, not the later Reynolds section."""
    models = {}
    section = sources.cook_statements(root).split('** Original ATP III Model;', 1)[0]
    for sex, block in re.findall(r'if sex=([12]) then do;(.*?)\bsurvrw=', section, re.S):
        for black, s0, center, expr in re.findall(
                r'if black=([01]) then do;\s*bsurvrw=([\d.]+);\s*bxave_rw=\s*([-\d.]+);\s*bxrw=\s*([^;]+);', block):
            key = ('male' if sex == '1' else 'female', 'white' if black == '0' else 'african_american')
            terms = []
            for term in re.findall(r'[+-]?[^+-]+', ''.join(expr.split())):
                coefficient, *names = term.split('*')
                terms.append((float(coefficient), names))
            models[key] = float(s0), float(center), terms
    if len(models) != 4 or sum(len(terms) for _, _, terms in models.values()) != 38:
        raise ValueError('incomplete Cook AHA/ACC predictors')
    return models


def _cook_score(p, model):
    survival, center, terms = model
    sbp = math.log(p['sbp'])
    factors = dict(lnage=math.log(p['age']), lnchol=math.log(p['total_chol']), lnhdl=math.log(p['hdl_chol']),
                   lsbp_trt=sbp if p['bp_treated'] else 0., lsbp_untrt=0. if p['bp_treated'] else sbp,
                   currsmoke=p['smoker'], diabetes=p['diabetes'])
    lp = math.fsum(b * math.prod(factors[name] for name in names) for b, names in terms)
    return 100 * (1 - survival ** math.exp(lp-center))


def pce(models, cases, scores, accepted):
    """Fixed upstream inputs only. The Omnibus column is arithmetic, not workbook execution."""
    groups = {}
    for (_, p, plus), printed, within in zip(cases, scores, accepted, strict=True):
        key = p['sex'], p['race']
        age = 'whole' if float(p['age']).is_integer() else 'fractional'
        wrapper = 'accepted' if within else 'rejected'
        group = (*key, age, wrapper)
        if group not in groups:
            groups[group] = dict(sex=p['sex'], race=p['race'], age=age, wrapper=wrapper, n=0,
                                 cook_over_tolerance=0, cook_max_abs_pp=0.,
                                 printed_to_plus_up=0, printed_to_plus_down=0,
                                 printed_to_omnibus_up=0, printed_to_omnibus_down=0,
                                 plus_to_omnibus_up=0, plus_to_omnibus_down=0)
        row = groups[group]
        row['n'] += 1
        delta = abs(_cook_score(p, models[key])-printed)
        row['cook_over_tolerance'] += int(delta > TOL)
        row['cook_max_abs_pp'] = max(row['cook_max_abs_pp'], delta)
        original = versions.omnibus_precision(p, plus)
        for label, left, right in (('printed_to_plus', printed, plus), ('printed_to_omnibus', printed, original),
                                   ('plus_to_omnibus', plus, original)):
            if left < 7.5 <= right:
                row[label+'_up'] += 1
            elif right < 7.5 <= left:
                row[label+'_down'] += 1
    for group in sorted(groups):
        yield groups[group]


@dataclass(frozen=True)
class _Program:
    beta: list
    survival: float
    center: float
    scales: list

    @cached_property
    def offset(self):
        return math.log(-math.log(self.survival))-self.center


def _parameters(path, task):
    """Read the hash-pinned European defaults only; never execute the Stata files."""
    text = path.read_text().replace('///\n', '')
    model = text.split('* replace with rounded coefficients', 1)[0]
    region = text.split('**** Europe: Published work ****', 1)[1].split('**** Asia', 1)[0]
    older = task == 'SCORE2-OP'
    result = {}
    for code, sex in enumerate(('male', 'female'), 1):
        lines = re.findall(r'lp_m1_ep_cv = (.*?) if sex == '+str(code), model)
        slopes = [tuple(map(float, re.findall(r'(-?\d+\.\d+)\*', line))) for line in lines]
        expected = [11, 6, 9, 1] if task == 'SCORE2-Diabetes' else [11]
        if list(map(len, slopes)) != expected:
            raise ValueError(f'{task}: unexpected default predictor terms')
        baseline, = re.findall(r's010_m1_ep_cv = (.*?) if sex == '+str(code), model)
        if older:
            center, = re.findall(r'local lp_mean'+str(code)+r' = (\d+\.\d+)', model)
            survival = 1-float(baseline.removeprefix('1 - '))
        else:
            center, survival = 0., float(baseline)
        cells = unique(((int(r), int(k)), float(v)) for k, v, r in re.findall(
            r'replace scale([12])\s*=\s*(-?\d+\.\d+) if riskreg\s*==\s*([1-4]) & sex\s*==\s*'+str(code), region))
        scales = [(cells[i, 1], cells[i, 2]) for i in range(1, 5)]
        result[sex] = _Program(slopes, survival, float(center), scales)
    return result


def _predictor(task, p, beta):
    # Terms follow each program's own order. The OP examples and charts have no diabetes.
    if task == 'SCORE2-OP':
        return math.sumprod(beta[0], chart_conflicts.op_terms(p))
    smoke, chol, dm = p['smoker'], p['total_chol']-6, p['diabetes']
    age, sbp, hdl = (p['age']-60)/5, (p['sbp']-120)/20, (p['hdl_chol']-1.3)/.5
    lp = math.sumprod(beta[0], (age, smoke, sbp, dm, chol, hdl, age*smoke, age*sbp, age*dm, age*chol, age*hdl))
    if task == 'SCORE2-Diabetes':
        diagnosis = (p['age_at_diabetes_diagnosis']-50)/5
        hba1c, kidney = (p['hba1c']-31)/9.34, (math.log(p['egfr'])-4.5)/.15
        # FULLADJ=1 adds the nine-term adjustment, not the age-only else branch.
        lp += math.sumprod(beta[1], (dm*diagnosis, hba1c, kidney, kidney**2, age*hba1c, age*kidney))
        lp += math.sumprod(beta[2], (age, sbp, chol, hdl, smoke, age*sbp, age*chol, age*hdl, age*smoke))
    return lp


def _variants(task, source, p, printed):
    sex = p['sex']
    program = source[sex]
    i = reconcile.REGIONS.index(p['region'])
    # Appendix 2 uses the four-decimal SCORE2 regional coefficients.
    chart = 'SCORE2' if task == 'SCORE2-Diabetes' else task
    a, b = reconcile.CHART[chart, sex][3][i]
    c, d = program.scales[i]
    original = (_cloglog(printed)-a)/b
    alternative = _predictor(task, p, program.beta)+program.offset

    def risk(z):
        return -100*math.expm1(-math.exp(z))

    return {'printed': printed, 'scales only': risk(c+d*original),
            'predictor only': risk(a+b*alternative), 'source': risk(c+d*alternative)}


def _summary(task, scope, rows, precision, *, chart=False):
    # Each row has one ID, profile, reference answer and all four calculations.
    for method in rows[0][3]:
        above, below, misses, twice, differences = [], [], [], [], []
        for i, p, expected, values in rows:
            score, printed = values[method], values['printed']
            differences.append(abs(score-printed))
            if chart:
                cuts = cuts_for(task, p['age'])
                delta = bisect_right(cuts, score) - bisect_right(cuts, printed)
                if delta:
                    (above if delta > 0 else below).append(str(i))
                match = math.floor(score+.5) == expected
            elif precision == 'full':
                match = abs(score-expected) <= TOL
            else:
                match = worked.interval(score, expected, precision)[0] == 'compatible'
                if task == 'SCORE2-Diabetes' and versions.two_stage(score) != expected:
                    twice.append(str(i))
            if not match:
                misses.append(str(i))
        two_stage = task == 'SCORE2-Diabetes' and precision != 'full'
        yield dict(task=task, target=scope, parameters=method, n=len(rows),
                   max_change_from_printed_pp=max(differences), misses=len(misses),
                   missed_cases=';'.join(misses), two_stage_misses=len(twice) if two_stage else '',
                   two_stage_cases=';'.join(twice), higher_than_printed=';'.join(above), lower_than_printed=';'.join(below))


def _chart_cases(task, grid, article):
    """Keep discrepant labels, unresolved cells and continuous band changes, not whole grids."""
    for i, p, guideline, values in grid:
        published = article[i]
        printed, source = values['printed'], values['source']
        cuts = cuts_for(task, p['age'])
        band_shift = bisect_right(cuts, source) - bisect_right(cuts, printed)
        label_shift = bisect_right(cuts, guideline) - bisect_right(cuts, published)
        if guideline == published == math.floor(source+.5) and not band_shift:
            continue
        yield dict(task=task, case=i, printed_pp=printed, source_pp=source,
                   article_percent=published, guideline_percent=guideline,
                   source_minus_printed_bands=band_shift, guideline_minus_article_bands=label_shift)


def _score2(root, data, tables, details):
    for task, filename in PROGRAMS.items():
        parameters = _parameters(root / filename, task)
        if task == 'SCORE2-Diabetes':
            # Match by normalized source content, not by position or by score. Rejections
            # have no workbook value and stay in the main comparison ledger.
            cases, _, _ = data[task, 'Appendix 2 recalculated']
            paired = unique((gates.fingerprint(p), _variants(task, parameters, p, y)) for _, p, y in cases)
            groups = {}
            for name in ('Appendix 2 recalculated', 'graphical abstract', 'paper', 'U-Prevent Diabetes'):
                rows = [(i, p, y, paired[gates.fingerprint(p)]) for i, p, y in data[task, name][0] if y is not None]
                yield from _summary(task, name, rows, 'full' if name == 'Appendix 2 recalculated' else .1)
                if name != 'Appendix 2 recalculated':
                    groups[name] = rows
            details['diabetes-displays.csv'].extend(diabetes_displays.rows(groups))
            continue
        name = 'paper' if task == 'SCORE2' else 'Methods Table 3'
        cases, scores, _ = data[task, name]
        examples = [(i, p, y, _variants(task, parameters, p, x))
                    for (i, p, y), x in zip(cases, scores, strict=True)]
        yield from _summary(task, name, examples, .1 if task == 'SCORE2' else .01)
        cases, scores, article = data[task, 'ESC chart']
        grid = [(i, p, y, _variants(task, parameters, p, x))
                for (i, p, y), x in zip(cases, scores, strict=True)]
        band_audit.esc(tables, task, grid, article)
        chart_conflicts.analyze(task, grid, article, parameters, details)

        def score(name, p):
            if name == 'printed':
                return esc_cells.printed_score(task, p)
            program = parameters[p['sex']]
            a, b = program.scales[reconcile.REGIONS.index(p['region'])]
            z = a + b*(_predictor(task, p, program.beta)+program.offset)
            return -100*math.expm1(-math.exp(z))

        details['esc-cell-bands.csv'].extend(esc_cells.analyze(
            task, grid, article, score, details['esc-color-cases.csv'], details['esc-pressure-steps.csv']))
        for output, row in esc_sensitivity.analyze(task, score):
            details[output].append(row)
        yield from _summary(task, 'guideline', grid, 'chart', chart=True)
        details['score2-chart-cases.csv'].extend(_chart_cases(task, grid, article))
        original = [(i, p, article[i], values) for i, p, _, values in grid]
        yield from _summary(task, 'article', original, 'chart', chart=True)


def write(root, out, data, tables):
    sources.stata(root, 'score2')
    bundle.write_csv(out / 'display-bounds.csv', _bounds(data))
    bundle.write_csv(out / 'display-contrasts.csv', display_contrasts.rows(data))
    details = defaultdict(list)
    bundle.write_csv(out / 'score2-versions.csv', _score2(root, data, tables, details))
    for filename, rows in details.items():
        bundle.write_csv(out / filename, rows)
