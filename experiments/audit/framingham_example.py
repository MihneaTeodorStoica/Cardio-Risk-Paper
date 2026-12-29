# SPDX-License-Identifier: MIT
"""Example portcheck adapter for synthetic tests only. Not for patient care.

D’Agostino et al. (2008), doi:10.1161/CIRCULATIONAHA.107.699579.
Both tables and centering constants: Framingham Heart Study, 10-year CVD,
https://www.framinghamheartstudy.org/fhs-for-researchers/fhs-risk-functions/cardiovascular-disease-10-year-risk/
No workbook or scoring package is used. No endorsement is implied.
"""

import json
from math import exp, expm1, log
import sys

# Baseline survival, center, log age, log untreated/treated pressure, smoking,
# diabetes, then log BMI or log total cholesterol and log HDL cholesterol.
MODELS = {
    'Framingham-CVD-labs': {
        'female': (.95012, 26.1931, 2.32888, 2.76157, 2.82263, .52873, .69154, 1.20904, -.70833),
        'male': (.88936, 23.9802, 3.06117, 1.93303, 1.99881, .65451, .57367, 1.12370, -.93263),
    },
    'Framingham-CVD-BMI': {
        'female': (.94833, 26.0145, 2.72107, 2.81291, 2.88267, .61868, .77763, .51125),
        'male': (.88431, 23.9388, 3.11296, 1.85508, 1.92672, .70953, .53160, .79277),
    },
}
FLAGS = ('smoker', 'diabetes', 'bp_treated')
BASE = {'age': 'years', 'sex': 'label', 'sbp': 'mmHg', **dict.fromkeys(FLAGS, '0/1')}
LIPIDS = ('total_chol', 'hdl_chol')


def score(task, data, units):
    bmi = task == 'Framingham-CVD-BMI'
    fields = BASE.keys() | ({'bmi'} if bmi else set(LIPIDS))
    if data.keys() != fields or units.keys() != fields or any(units[k] != u for k, u in BASE.items()):
        return 'refused'
    if any(type(data[k]) not in (int, float) for k in fields - {'sex'}):
        return 'refused'
    if any(type(data[k]) is not int or data[k] not in (0, 1) for k in FLAGS):
        return 'refused'
    if data['sex'] not in ('female', 'male') or not 30 <= data['age'] <= 74 or data['age'] % 1:
        return 'refused'
    if not 90 <= data['sbp'] <= 200:
        return 'refused'
    if bmi:
        if units['bmi'] != 'kg/m²' or not 18.5 <= data['bmi'] < 40:
            return 'refused'
        measures = [data['bmi']]
    else:
        if any(units[k] not in ('mg/dL', 'mmol/L') for k in LIPIDS):
            return 'refused'
        measures = [data[k] if units[k] == 'mg/dL' else data[k] / .02586 for k in LIPIDS]
        if not (131 <= measures[0] <= 319 and 21 <= measures[1] <= 99):
            return 'refused'
    survival, center, age, untreated, treated, smoking, diabetes, *weights = MODELS[task][data['sex']]
    pressure = treated if data['bp_treated'] else untreated
    z = (age * log(data['age']) + pressure * log(data['sbp']) + smoking * data['smoker']
         + diabetes * data['diabetes'] + sum(w * log(x) for w, x in zip(weights, measures, strict=True)))
    return -100 * expm1(log(survival) * exp(z - center))


def intake(facts):
    age, prior = facts.get('age'), facts.get('prior_cvd')
    if prior == 1 or (age is not None and not 30 <= age <= 74):
        return 'ineligible'
    return 'unknown' if None in (age, prior) else 'eligible'


def respond(batch):
    task = batch['task']
    if task not in MODELS:
        raise ValueError('this example implements only the two Framingham tasks')
    return {key: intake(r['inputs']) if r['kind'] == 'intake' else score(task, r['inputs'], r['units'])
            for key, r in batch['requests'].items()}


if __name__ == '__main__':
    json.dump(respond(json.load(sys.stdin)), sys.stdout, allow_nan=False)
