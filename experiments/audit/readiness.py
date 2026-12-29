# SPDX-License-Identifier: MIT
"""Development checks and outstanding evidence, not permission or prospective results."""

from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from . import adapters, bundle, controls, engines, gates, report, sampling, sources
from . import learning as learning_plan
from .comparisons import TOL
from .registry import (HERE, INVENTORY, PROTOCOL, ROOT, SPECS, TASKS, USE_STATUS, cleared, executable_tasks,
                       manual_tasks, read_csv, read_json, unique)

RECEIPT = HERE / 'fixtures/engine-controls.csv'
CONTROL_TASKS = (*engines.FHS, *engines.GLOBO, engines.DIABETES)


def development():
    """Check all stored evidence before using it, not just its input fingerprint."""
    folder = HERE / 'development'
    manifest = read_json(folder / 'manifest.json')
    gates.check_development(manifest)
    if (manifest['files'] != bundle.hashes(folder, ('manifest.json',))
            or manifest['distribution_sha256'] != bundle.digest(HERE / 'distribution.csv')
            or manifest['engine_controls_sha256'] != bundle.digest(RECEIPT)
            or manifest['smart_original_sha256'] != bundle.digest(HERE / 'fixtures/smart-original.json')
            or manifest['sources'] != bundle.digest(HERE / 'sources.json') or manifest['clinrisk'] != sources.notice()):
        raise ValueError('development evidence differs')
    policy = PROTOCOL['archived_answers']
    if (manifest['files']['comparisons.csv'] != policy['ledger_sha256']
            or manifest['files']['versions.csv'] != policy['versions_sha256']):
        raise ValueError('development projection differs from the protocol')
    for name in sources.NOTICES:
        sources.checked_notice(folder / name)
    return manifest


def preflight(*, framingham=None, score2_diabetes=None, check_workbooks=False):
    """Report what this design could establish. Never collect observations, choose a roster or write locks."""
    development()
    if PROTOCOL['status'] == 'draft' and (PROTOCOL['freeze_utc'] is not None or
            any((ROOT / path).exists() for path in (gates.PROTOCOL_LOCK, gates.REFERENCE_LOCK))):
        raise ValueError('draft has a freeze date or a study lock')
    rows = unique((r['task'], r) for r in read_csv(HERE / 'development/readiness.csv'))
    selected = executable_tasks(PROTOCOL)
    if tuple(rows) != TASKS or [t for t, r in rows.items() if r['authorized_reference'] == 'executable'] != selected:
        raise ValueError('development inventory or reference decisions differ')
    originals = {}
    if framingham:
        originals.update(zip((engines.FHS[1], engines.FHS[0]), framingham, strict=True))
    if score2_diabetes:
        originals[engines.DIABETES] = score2_diabetes
    workbooks = {}
    for task in selected:
        if task in engines.FHS or task == engines.DIABETES:
            workbooks[task] = 'not supplied'
            if task in originals:
                path = bundle.checked(originals[task])
                if path.is_relative_to(ROOT) or bundle.digest(path) != engines.source_hash(task):
                    raise ValueError(f'{task}: require the pinned original outside the checkout')
                workbooks[task] = 'digest verified'
    controls_checked = {}
    if check_workbooks:
        if not workbooks or any(task not in originals for task in workbooks):
            raise ValueError('supply all selected workbook originals to check fixed controls')
        with TemporaryDirectory() as tmp:
            session = engines.Engines(Path(tmp), workbooks, framingham=framingham, score2_diabetes=score2_diabetes)
            controls_checked = _check_replay(workbooks, recalculate(session))
    candidates = [t for t, r in rows.items() if r['learning_candidate'] == 'True']
    blocked = [t for t in selected if rows[t]['pass_possible_if_new_match'] != 'True']
    n = PROTOCOL['reference']['n']
    learning = dict(candidates_not_roster=candidates,
                    missing_unrounded_match=[t for t, r in rows.items() if r['training_and_release_cleared'] == 'True'
                                             and r['same_version_unrounded_match'] != 'True'])
    if len(candidates) >= PROTOCOL['reference']['minimum_tasks']:
        learning['if_all_qualify'] = dict(
            secondary_design=learning_plan.workload(candidates),
            weights=report.weightings(candidates),
            broad_underlying_profiles=len(sampling.groups(candidates))*PROTOCOL['run']['n']['broad'],
            primary_band_available=PROTOCOL['primary_band'] in candidates,
            secondary_band_tasks=[t for t in candidates if t != PROTOCOL['primary_band'] and SPECS[t]['bands']])
    return dict(protocol=PROTOCOL['status'], scope='Planning only. No authorization, collection or fitting.',
                inventory=len(rows), known=Counter(r['development_status'] for r in rows.values()),
                executable_routes=len(engines.NAMES), selected=selected, external_workbooks=workbooks,
                workbook_controls=controls_checked,
                planned_task_checks=n*len(selected), planned_underlying_profiles=n*len(sampling.groups(selected)),
                prior_barriers=blocked, maximum_combined_passes=len(selected)-len(blocked), learning=learning)


def control_fingerprint(task, cases, actual):
    paired = [[key, r, *engines.entered(task, r), float(value)]
              for (key, r), value in zip(cases, actual, strict=True)]
    return gates.fingerprint(paired)


def _controls(task):
    # Unit-equivalent probes repeat an interior profile and have a separate comparison.
    cases = [(name, row) for name, _, _, row in controls.probes(task)
             if row is not None and ':equivalent:' not in name]
    rows = [r for _, r in cases]
    actual = adapters.exact(task, rows)
    keys = dict(task=task, source=engines.NAMES[task], n=len(rows), source_sha256=engines.source_hash(task),
                inputs_sha256=control_fingerprint(task, cases, actual))
    return keys, cases, actual


def recalculate(session):
    for t in CONTROL_TASKS:
        if t not in session.tasks:
            continue
        keys, cases, actual = _controls(t)
        observed = session.scores(t, [row for _, row in cases])
        errors, misses, rejected = [], [], []
        for (case, _), x, y in zip(cases, actual, observed, strict=True):
            if y is None:
                rejected.append(case)
                continue
            errors.append(abs(float(x)-y))
            if errors[-1] > TOL:
                misses.append(case)
        yield keys | dict(paired=len(errors), max_abs_pp=max(errors) if errors else '',
                          over_tolerance=';'.join(misses), reference_rejected=';'.join(rejected),
                          text_above_30=sum(y is not None and y > 30 for y in observed) if t in engines.FHS else '',
                          observed_sha256=gates.fingerprint(observed))


def _check_replay(workbooks, receipts):
    """Check all cells, including input and answer digests, not just the error counts."""
    expected = unique((r['task'], r) for r in read_csv(RECEIPT) if r['task'] in workbooks)
    actual = unique((r['task'], r) for r in receipts)
    if actual.keys() != expected.keys() or actual.keys() != workbooks.keys():
        raise ValueError('incomplete workbook control replay')
    for task, row in actual.items():
        if {k: str(v) for k, v in row.items()} != expected[task]:
            raise ValueError(f'{task}: recalculated controls differ from the pinned receipt')
    return actual


def verify_controls(audit):
    engines.calibration()
    recorded = unique((r['task'], r) for r in read_csv(RECEIPT))
    if tuple(recorded) != CONTROL_TASKS:
        raise ValueError('incomplete executable control receipt')
    for t, r in recorded.items():
        keys, cases, _ = _controls(t)
        rejected, over = (set(r[k].split(';')) if r[k] else set() for k in ('reference_rejected', 'over_tolerance'))
        paired = int(r['paired'])
        maximum = float(r['max_abs_pp']) if r['max_abs_pp'] else None
        if (any(r[k] != str(v) for k, v in keys.items()) or not (rejected | over) <= {k for k, _ in cases}
                or rejected & over or paired+len(rejected) != keys['n']
                or (maximum is not None) != bool(paired)
                or (maximum is not None and (not 0 <= maximum <= 100 or (maximum > TOL) != bool(over)))):
            raise ValueError(f'{t}: executable controls changed; recalculate with pinned sources')
        if rejected or over:
            audit.conflicts[t].add(engines.NAMES[t] + ' controls')
    return bundle.digest(RECEIPT)


def _next_source(task):
    if task in engines.FHS:
        return 'Keep Framingham.md with numerical evidence. Inspect any new pairs separately; no workbook or endorsement.'
    if task in engines.GLOBO:
        return 'Clarify public country-linked score pairs, local labels, training and distribution of individual and shared weights.'
    if task == 'QRISK3':
        return 'Keep the ClinRisk warning with scores; check exports and joint terms. No website use.'
    if task.startswith('PREVENT-'):
        model = SPECS[task]['options']['model']
        reason = {'base': 'Historical base terms unchanged.', 'uacr': 'Historical UACR terms unchanged.',
                  'sdi': 'Require measured deprivation; blank ZIP is insufficient.',
                  'hba1c': 'Verify corrected HbA1c terms in both diabetes states.',
                  'full': 'Verify corrected HbA1c terms and measured deprivation.'}[model]
        return reason + ' Need an authorized current AHA source, not preventr.'
    if task.startswith('WHO-'):
        return 'Verify original Stata execution and rights to calibration; chart cells are not continuous scores.'
    return {
        'MESA-CHD': 'Identify constants and builds for the 2015 and 2016 displays; the unversioned service is excluded.',
        'MESA-CHD-CAC': 'Require an unrounded developer match at positive CAC for 2015 Table 2. Figure 6B and the archived displays are rounded and unversioned.',
        'PCE-2013': 'Require unrounded developer evidence at printed Appendix 7 precision. Cook is a separate port; Estimator Plus and Omnibus use different constants.',
        'Reynolds-Men': 'Obtain unrounded Model B evidence and the display rule for the 20.4% example. Truncation fits but is not established.',
        'Reynolds-Women': 'Use the published ten-year baseline 0.98634. Verify coefficient precision and the Table 6 display rule against unrounded evidence.',
        'SCORE2': 'Identify authoritative chart edition and midpoints. Six-decimal regional scales match the article only.',
        'SCORE2-OP': 'Resolve Table 3 scales and cell 686 against the exact generation code and chart inputs.',
        'SMART': 'Obtain reproducible clinical model A inputs, parameters and a runnable implementation.',
        'SMART2': 'Verify centering and the pressure scale; obtain permission for the relevant European version.',
    }[task]


def inventory(coverage, audit):
    auto, manual = executable_tasks(PROTOCOL), manual_tasks(PROTOCOL)
    for row in coverage:
        t = row['task']
        authorized = 'executable' if t in auto else 'manual' if t in manual else 'none'
        exclusion = PROTOCOL['reference']['panel_exclusions'].get(t, '')
        if exclusion:
            next_step = 'Development evidence only. Reconsider new panels by documented amendment and separate clearance.'
        elif t == engines.DIABETES:
            next_step = 'Noncommercial Appendix 2 checks only after public freeze. Reconcile prose, displays and adjusted terms; no modeling.'
        elif authorized == 'none':
            next_step = _next_source(t)
        elif PROTOCOL['status'] == 'draft':
            next_step = 'Draft only. Publish the protocol lock before collection; review the evidence before selecting a roster.'
        else:
            next_step = 'Obtain separate authorization before collecting new checks under the published protocol. Review the evidence before selecting a roster.'
        yield dict(task=t, version=INVENTORY[t]['version'], implementation=SPECS[t]['implementation'] or 'unavailable',
                   development_status=row['status'], strongest_known=row['strongest'],
                   same_version_unrounded_match=t in audit.precise, executable=engines.NAMES.get(t, ''),
                   **{use+'_basis': level for use, level in USE_STATUS[t].items()},
                   authorized_reference=authorized, training_and_release_cleared=cleared(t, PROTOCOL),
                   pass_possible_if_new_match=t in auto and audit.permits_pass(t),
                   learning_candidate=not audit.learning_exclusion(row),
                   panel_exclusion=exclusion, next_evidence=next_step,
                   limitation=row['reason'])
