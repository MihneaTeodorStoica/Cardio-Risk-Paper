# SPDX-License-Identifier: MIT
"""Known European display checks, not a second developer implementation.

Hageman et al. doi:10.1093/eurheartj/ehac056, Table 2 (pressure unit),
Supplementary Table 2 (beta, year 10 baseline, mean and E/O). The extra
centering term is a package inference from these same displays.
"""

import json
from math import exp, log

RATIOS = {
    'europe_low': 0.81590, 'europe_moderate': 0.6973285,
    'europe_high': 0.5085825, 'europe_very_high': 0.2285371,
    'asia': 0.4043255, 'australia': 1.0040808, 'japan': 0.8825678,
    'north_america': 0.4714961, 'latin_america': 0.5075670,
}
FIELDS = ('age', 'sex', 'smoker', 'diabetes', 'sbp', 'non_hdl_chol', 'egfr', 'hscrp',
          'years_since_diagnosis', 'cad', 'cerebrovascular', 'pad', 'aaa', 'region', 'antithrombotic')


def sensitivity(p, divisor, adjusted):
    a, e, y = p['age'], p['egfr'], p['years_since_diagnosis']
    lp = (-0.03496022*a + 0.000551072*a*a + 0.287658743*(p['sex'] == 'male')
          + 0.345583271*p['smoker'] + 0.318170659*p['diabetes']
          + 0.018913154*p['sbp']/divisor + 0.540364249*log(p['non_hdl_chol'])
          - 0.03967521*e + 0.000218613*e*e + 0.151760173*log(p['hscrp'])
          + 0.047699585*y - 0.00164973*y*y + 0.294701954*p['cad']
          + 0.34831786*p['cerebrovascular'] + 0.22446658*p['pad']
          + 0.330356631*p['aaa'] - 0.21072103*p['antithrombotic'])
    center = -0.0463729 - 0.21072103*adjusted
    return 100 * (1 - (1 - 0.165822797)**exp(lp - center - log(RATIOS[p['region']])))


def known(root):
    folder = root / 'reference/smart2/fixtures'
    for r, suffix, ids in [(1, '', range(30)), (2, '2', range(100, 122))]:
        patients = json.loads((folder / f'uprevent_patients{suffix}.json').read_text())
        lines = (folder / f'uprevent_results{suffix}.jsonl').read_text().splitlines()
        if r == 1 and 'fields' not in json.loads(lines.pop(0)):
            raise ValueError('missing SMART2 display metadata')
        answers = [json.loads(line) for line in lines if line.strip()]
        for group in (patients, answers):
            if sorted(p['id'] for p in group) != list(ids):
                raise ValueError('SMART2 missing or duplicate fixture ID')
        by_id = {p['id']: p for p in patients}
        for result in answers:
            i = result['id']
            original = by_id[i]
            entered = {k: original[k] for k in FIELDS}
            if i == 21:
                entered['non_hdl_chol'] = 1.6  # entered total constrained to 2.5, HDL 0.9
            if (entered['antithrombotic'] not in (0, 1)) != (i in (120, 121)):
                raise ValueError('unexpected SMART2 treatment')
            yield r, i, original, entered, float(result['risk10'].removesuffix('%'))


def diagnostic(cases):
    """Display intervals have width 0.1 pp. Do not recover latent errors."""
    usable = [x for x in cases if x[1] not in (120, 121)]
    vectors = {tuple(p.values()) for _, _, _, p, _ in usable}
    controls = {i: (p, value) for _, i, _, p, value in usable if i in (0, 100)}
    if controls[0] != controls[100]:
        raise ValueError('SMART2 repeated control differs')
    for div in (1, 10):
        for adjusted in (False, True):
            for rnd in (1, 2):
                distances = [abs(sensitivity(p, div, adjusted) - val) for r, _, _, p, val in usable if r == rnd]
                yield dict(round=rnd, sbp_divisor=div, center='inferred' if adjusted else 'published',
                           comparable=len(distances), compatible=sum(d < .05-1e-12 for d in distances),
                           ties=sum(abs(d-.05) <= 1e-12 for d in distances),
                           max_outside_interval_pp=max(0., max(distances)-.05),
                           both_rounds_entered_unique=len(usable)-1,
                           both_rounds_predictors_unique=len(vectors),
                           excluded='120;121 unsupported treatment modes' if rnd == 2 else '')
