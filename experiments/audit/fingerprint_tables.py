# SPDX-License-Identifier: MIT
"""Rebuild the question-selection results solely from synthetic menu inputs."""

from decimal import Decimal as D

from . import check_data, fingerprint_branch, fingerprint_questions, fingerprint_resolution
from .fingerprint_models import predict


def menu(task, bank):
    return {case: predict(task, p) for case, p in bank['requests'].items()}


def experiment(data, menus):
    summaries, pairs, paths = [], [], []
    for task in sorted(menus):
        for summary, distinctions, routes in fingerprint_questions.experiment(task, menus[task], map(D, data['steps_pp'])):
            summaries.append(summary)
            pairs.extend(distinctions)
            paths.extend(routes)
    return {'fingerprint-questions': summaries, 'fingerprint-pairs': pairs, 'fingerprint-paths': paths}


def verify(data):
    menus = {task: menu(task, bank) for task, bank in data['tasks'].items()}
    tables = experiment(data, menus)
    for name, rows in tables.items():
        check_data.verify_table(name, rows)
    stress = fingerprint_resolution.refine(data['tasks'][fingerprint_resolution.TASK])
    if stress != check_data.load('fingerprint-resolution.json'):
        raise ValueError('input-resolution evidence differs')
    if fingerprint_branch.refine(data['tasks'][fingerprint_branch.TASK]) != check_data.load('fingerprint-branch.json'):
        raise ValueError('branch refinement differs')
    print(f"Recomputed {sum(map(len, menus.values()))} synthetic inputs, {len(tables['fingerprint-pairs'])} pair comparisons, "
          f"{len(tables['fingerprint-paths'])} adaptive paths and the separate PCE and Reynolds diagnostics.")
    print('Closed catalog only. Run develop for source comparisons and arithmetic parity.')
