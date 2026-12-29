# SPDX-License-Identifier: MIT
"""Finite, one-input error searches. Slices never enter broad performance estimates."""

from math import ceil

import numpy as np

from . import adapters, controls, gates
from .registry import FIELDS, PROTOCOL


def ages(task, row):
    p = adapters.request(task, row)
    age = FIELDS[task]['age']
    for value in range(age['low'], age['high']+1-int(age['upper_open'])):
        changed = adapters.normalize(task, p | {'age': value})
        if changed is not None:
            yield changed


def extreme(ids, truth, prediction):
    errors = abs(prediction-truth)
    count = ceil(len(ids)/100)
    total = errors.sum()
    tail = np.partition(errors, -count)[-count:].sum()
    tied = np.flatnonzero(errors == errors.max())
    i = tied[np.argmin(ids[tied])]
    return i, dict(n=len(ids), mae_pp=errors.mean(), top_n=count, top_share=tail/total if total else '')


def investigate(panel, scores, models, tables, phase):
    task = panel.task
    units = gates.encoded(controls.units(task)).decode().strip()
    slices = {}
    for (seed, arm), (raw, clipped) in scores.items():
        anchors = {}
        for view, predictions in [('raw', raw), ('clipped', clipped)]:
            i, stats = extreme(panel.ids, panel.labels, predictions)
            anchors.setdefault(i, []).append((view, stats))
        for i, views in anchors.items():
            row = panel.rows[i]
            if i not in slices:
                rows = list(ages(task, row))
                slices[i] = rows, adapters.exact(task, rows), rows.index(row)
            rows, truth, start = slices[i]
            before, after = models[seed, arm].predict(task, rows)
            if not np.allclose([truth[start], before[start], after[start]], [panel.labels[i], raw[i], clipped[i]],
                               rtol=0, atol=PROTOCOL['fit']['parity_pp']):
                raise ValueError(f'{task}: age sweep differs at the observed profile')
            key = dict(phase=phase, task=task, seed=seed, arm=arm, broad_row_id=int(panel.ids[i]))
            for j, changed in enumerate(rows):
                tables['age-sweeps'].append(dict(**key, age=changed[0], observed=j == start,
                    implementation_pp=truth[j], raw_pp=before[j], clipped_pp=after[j],
                    raw_signed_pp=before[j]-truth[j], clipped_signed_pp=after[j]-truth[j]))
            for view, stats in views:
                errors = (before if view == 'raw' else after)-truth
                j = int(np.argmax(abs(errors)))  # Increasing age breaks ties.
                tables['error-tails'].append(dict(**key, view=view, **stats,
                    inputs=gates.encoded(adapters.labelled(task, row)).decode().strip(), units=units,
                    implementation_pp=panel.labels[i], raw_pp=raw[i], clipped_pp=clipped[i],
                    signed_worst_pp=(raw if view == 'raw' else clipped)[i]-panel.labels[i],
                    clipping_gain_pp=abs(raw[i]-panel.labels[i])-abs(clipped[i]-panel.labels[i]),
                    valid_ages=len(rows), worst_age=rows[j][0], age_signed_worst_pp=errors[j]))
