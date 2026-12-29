# SPDX-License-Identifier: MIT
"""Known comparisons and the separate, publication-gated reference experiment."""

from collections import defaultdict
import hashlib
from itertools import compress
import math
import shutil

import numpy as np

from . import adapters, bundle, controls, gates, known, legacy, reconcile, sampling, smart, sources, versions
from . import attribution, conflicts, demo, design, eligibility, faults, prospective, readiness, selection, transfer, worked
from . import age_bounds, anchors, domain_audit, interaction_probes, interactions, invariants, population_spec, port_controls, regressions
from . import band_audit, band_stats, transfer_audit, repair_banks, repair_audit, probe_audit, fingerprint_audit, pressure_check
from . import recalculate as source_replay
from . import chart_sources, evidence_scope
from .comparisons import Adjudicator, TOL, baseline_record, minimize_ledger, record
from .registry import HERE, INVENTORY, PROTOCOL, SPECS, TASKS, read_csv, read_json


def _version(t, source, case, left, right, reason, n=1, **counts):
    delta = right-left if left is not None and right is not None else None
    direction = ''
    # Keep numerical pairs only on our constructed inputs, not on source examples.
    if source not in ('sensitivity', 'one change'):
        if delta is not None:
            direction = 'within tolerance' if abs(delta) <= TOL else 'above' if delta > 0 else 'below'
        left = right = delta = None
    return dict(task=t, source=source, case=case, n=n, implementation_pp=left, alternative_pp=right,
                alternative_minus_implementation_pp=delta,
                up=counts.get('up', ''), down=counts.get('down', ''), max_abs_pp=counts.get('maximum', ''),
                residual_over_tolerance=counts.get('residual', ''), interpretation=reason,
                alternative_vs_implementation=direction)


def _paired(batch, seen, alternatives, summaries, follow):
    t, src = batch.task, batch.source
    inputs, meta = [], batch.units
    for i, p, _ in batch.cases:
        if t != 'SMART2' or i not in (120, 121):
            inputs.append(p)
    opts = {'year': batch.years} if batch.years else {}
    raw = adapters.probe(t, inputs, meta, **opts)
    article = reconcile.check(batch, raw, summaries)
    accepted = bytearray() if follow is not None and src in ('ACC constants', 'MESA archived displays') else None
    scores = iter(raw)
    up = down = residual = 0
    maximum = 0.
    for pos, (i, p, expected) in enumerate(batch.cases):
        if t == 'SMART2' and i in (120, 121):
            yield record(t, src, i, batch.authority, batch.precision, False, p, meta, None, expected,
                         unavailable='unsupported treatment', reason=str(p['antithrombotic']))
            continue
        actual = next(scores)
        norm = None if p.get('country') == 'SSD' else adapters.normalize(t, adapters.entered(t, p, meta))
        if accepted is not None:
            accepted.append(norm is not None)
        if norm is not None:
            seen.reserve(t, norm)
        detail = p if not batch.years else dict(p, year=batch.years[pos])
        note = batch.note
        if src == 'ACC constants':
            alternate = versions.acc_precision(p, actual)
            residual += abs(alternate-expected) > TOL
            up += int(actual < 7.5 <= expected)
            down += int(expected < 7.5 <= actual)
            maximum = max(maximum, abs(expected-actual))
            if (actual >= 7.5) != (expected >= 7.5):
                alternatives.append(_version(t, src, i, actual, None,
                    'historical 7.5% precision probe; direction only, not a study band',
                    up=int(actual < 7.5), down=int(actual >= 7.5)))
        elif t == 'PCE-2013' and p['sex'] == 'male' and p['race'] == 'white':
            alternatives.append(_version(t, src, i, actual, 100*(1-.9144**math.exp(60.69-61.18)),
                                         'Appendix 7 Table B uses intermediate 60.69; not higher precision ACC constants'))
            printed = 100*(1-.9144**math.exp(60.69-61.18))
            full = 100*(1-.9144**math.exp(60.6995-61.18))
            if versions.rounded(printed) == expected and abs(actual-full) < .001:
                note = 'intermediate rounding: use printed linear predictor 60.69'
        elif src in ('MESA Figure 2', 'MESA Figure 6'):
            lo, hi = (worked.mesa(t, p, edge=s) for s in (-1, 1))
            alternatives.append(_version(t, 'MESA survival precision', i, actual, worked.mesa(t, p, coarse=True),
                f'round S(10) only to four decimals; not a correction. With half-digit uncertainty in all '
                f'printed slopes and survival the range is [{lo:.6f}, {hi:.6f}]%'))
        elif src == 'S12 old labels':
            previous = versions.old_prevent(t, [norm], np.array([actual]))[0]
            alternatives.append(_version(t, src, i, actual, previous, 'reconstructed old labels vs historical fraction ×100',
                                         residual=int(abs(previous-expected) > TOL)))
        elif t.startswith('Reynolds-') and src == 'paper':
            printed, cook, hybrid = worked.reynolds(p)
            alternatives.append(_version(t, 'Model B', i, actual, printed, 'printed equation vs printed example',
                                         residual=int(versions.rounded(printed) != expected)))
            alternatives.append(_version(t, 'Cook statements', i, actual, cook, 'transcribed arithmetic vs paper; not SAS execution',
                                         residual=int(versions.rounded(cook) != expected)))
            if t == 'Reynolds-Women':
                alternatives.append(_version(t, 'Cook slopes and center', i, actual, hybrid,
                    'sensitivity only: Cook slopes and center with paper S0 0.98634 vs Table 6',
                    residual=int(versions.rounded(hybrid) != expected)))
                extrapolated = -100 * math.expm1((10/8) * math.log1p(-cook/100))
                alternatives.append(_version(t, 'Cook 8-to-10-year extrapolation', i, actual, extrapolated,
                    'constant-hazard sensitivity from 0.989057; not the published ten-year equation or proof of the extrapolation method',
                    residual=int(versions.rounded(extrapolated) != expected)))
                note = 'Table 6; Cook precision at printed survival is a sensitivity, not a correction'
            else:
                note = 'Appendix C and Cook agree; example differs at 0.1 pp; printing rule unknown'
        elif t == 'Reynolds-Women' and src == 'Cook SAS':
            alternatives.append(_version(t, src, i, actual, versions.reynolds_sas_baseline(actual),
                                         'only S0 changed from 0.98634 to 0.989057; not all SAS constants'))
        elif src == 'Methods Table 3':
            # Start at the printed intermediate probability. Table 1 specifies other scales.
            a, b, risk = (-.61, .89, .2966) if p['sex'] == 'male' else (-.85, .82, .2442)
            result = -100*math.expm1(-math.exp(a+b*math.log(-math.log1p(-risk))))
            alternatives.append(_version(t, src, i, actual, result,
                f'printed intermediate {risk} with Table 3 scales ({a}, {b}), not Table 1',
                residual=int(worked.interval(result, expected, .01)[0] != 'compatible')))
        elif src == 'U-Prevent Diabetes' and expected is None:
            note = 'form rejected age below 55; not a numerical comparison'
            if p['age_at_diabetes_diagnosis'] > p['age']:
                note += '; diagnosis after current age also rejected'
        elif src == 'U-Prevent Diabetes':
            two_step = versions.two_stage(actual)
            if worked.interval(actual, expected, .1)[0] == 'disagree':
                note = ('outside display interval; undocumented two-stage rounding ' +
                        ('would reproduce' if two_step == expected else 'does not reproduce') + ' the display')
            alternatives.append(_version(t, src, i, actual, None,
                'two-step rounding sensitivity; residual indicates a missed display, not a documented rule',
                residual=int(two_step != expected)))
        elif t == 'SCORE2-Diabetes' and src == 'paper' and worked.interval(actual, expected, .1)[0] == 'disagree':
            note = 'Results prose differs from graphical abstract; check the same input in Appendix 2'
        elif t == 'SMART2':
            if i == 21:
                detail = dict(detail, original_non_hdl_chol=1.5)
                note += '; original 1.5, entered 1.6 mmol/L'
            for div in (1, 10):
                for adjust in (False, True):
                    alternatives.append(_version(t, src, i, actual, smart.sensitivity(p, div, adjust),
                                                 f'SBP/{div}; center ' + ('inferred' if adjust else 'published')))
        elif src == 'ESC chart' and math.floor(actual+.5) != expected:
            # Keep ALL mismatches. Do not waive upstream's four anomalous cells.
            alternatives.append(_version(t, src, i, None, None,
                f"{p['region']} {p['sex']} smoker={p['smoker']} age {p['age']-2.5:g}–{p['age']+1.5:g} "
                f"SBP {p['sbp']-10}–{p['sbp']+9} non-HDL {p['total_chol']-p['hdl_chol']-.5:.1f}–"
                f"{p['total_chol']-p['hdl_chol']+.4:.1f}: " + ('different published cells' if expected != article[i]
                                            else 'same printed cell; see joint precision check')))
        yield record(t, src, i, batch.authority, batch.precision, batch.same_version, detail,
                     meta if not batch.years else dict(meta, year='calendar year'), actual, expected,
                     wrapper='accepted' if norm is not None else 'rejected', reason=note,
                     unavailable='no reference' if src == 'MESA age stress' else '')
    if follow is not None:
        follow(batch, raw, article, accepted)
    if src == 'ACC constants':
        alternatives.append(_version(t, src, 'all', None, None, 'ACC vs guideline at historical 7.5%; residual after precision substitution',
                                     len(inputs), up=up, down=down, maximum=maximum, residual=residual))


def constructed(task, binary, seen, alternatives):
    if not SPECS[task]['implementation']:
        yield record(task, 'inventory', 'unavailable', 'none', 'none', False, {}, {}, None, None,
                     unavailable='unavailable', reason=INVENTORY[task]['limitations'], origin='constructed')
        return
    groups = defaultdict(list)
    for name, p, units, row in controls.probes(task):
        groups[tuple(units.items())].append((name, p, row))
    interior = {}
    for unit_items, group in groups.items():
        units = dict(unit_items)
        actual = adapters.probe(task, [x[1] for x in group], units)
        normalized = [x[2] for x in group if x[2] is not None]
        if task == 'QRISK3':
            official = iter(controls.c_scores(binary, normalized))
        for (name, p, row), val in zip(group, actual, strict=True):
            if row is not None:
                seen.reserve(task, row)
            prefix = name.split(':')[0]
            if name.endswith(':interior'):
                interior[prefix] = val
            source, authority, expected, same = 'boundary', 'none', None, False
            unavailable, note = 'no reference', 'raw implementation response; no developer observation'
            if source_replay.control_scope(task, name):
                unavailable = 'separate replay'
                note = 'no paired value in this row; see fixtures/source-replay.csv for recalculated controls'
            elif task in readiness.CONTROL_TASKS and row is not None and ':equivalent:' not in name:
                unavailable, note = 'separate replay', 'see fixtures/engine-controls.csv; not a new reference case'
            if task == 'QRISK3':
                if row is None:
                    unavailable, note = 'wrapper only', 'not sent to C; wrapper rejection, not author rejection'
                else:
                    expected = next(official)
                    source, authority, same, unavailable = 'ClinRisk 2017 C', 'developer code', True, ''
                    note = 'shared coefficients; C percent, not a fraction; see ClinRisk notice'
            if ':equivalent:' in name:
                expected = interior[prefix]
                source, authority, same, unavailable = 'unit pair', 'internal', False, ''
                note = 'equivalent units on identical profile'
            if task.startswith('PREVENT-') and row and (':addon:' in name or ':absent:' in name):
                previous = versions.old_prevent(task, [row], np.asarray([val]))[0]
                alternatives.append(_version(task, 'sensitivity', name, val, previous,
                                             'reverse HbA1c terms only; not independent corrected evidence'))
            if task == 'SMART2' and row and (':region:' in name or ':antithrombotic:' in name or name.endswith(':interior')):
                for div in (1, 10):
                    for adjusted in (False, True):
                        alternatives.append(_version(task, 'one change', name, val, smart.sensitivity(p, div, adjusted),
                                                     f'SBP/{div}; inferred={adjusted}; no new display'))
            yield record(task, source, name, authority, 'full', same, p, units, val, expected,
                         wrapper='accepted' if row else 'rejected', reason=note, unavailable=unavailable, origin='constructed')


def _known(batches, control_tasks, binary, seen, alternatives, summaries, follow=None):
    # Both receipt generation and verification need source cases before controls.
    for batch in batches:
        yield from _paired(batch, seen, alternatives, summaries, follow)
    for t in control_tasks:
        yield from constructed(t, binary, seen, alternatives)


def _reserved(seen, roster):
    return {t: sorted(x.hex() for x in seen.shared[sampling.stratum(t)]) for t in roster}


def exclusions(reference_dir):
    seen = sampling.Seen()
    if reference_dir is None:
        reserved = read_json(HERE / 'development/manifest.json')['smoke_exclusions']
        for t, keys in reserved.items():
            seen.shared[sampling.stratum(t)].update(bytes.fromhex(x) for x in keys)
    else:
        for t, values in bundle.read_arrays(reference_dir / 'reserved.npz').items():
            seen.shared[sampling.stratum(t)].update(x.tobytes() for x in values)
    return seen


def recalculate(out, args):
    """Run only the selected fixed inputs, never a prospective sampler."""
    keys = []
    if args.framingham:
        keys.append('reference/framingham/fixtures/spreadsheet_examples.csv')
    if args.prevent or args.preventr:
        keys.append('reference/prevent/fixtures/worked_examples.csv')
    if args.preventr:
        keys.extend('reference/prevent/fixtures/' + k for k in ('aha_patients.json', 'aha_results.jsonl'))
    if args.who:
        keys.append('reference/who2019/fixtures/charts.csv')
    if args.globorisk:
        keys.extend('reference/globorisk/fixtures/' + k for k in ('patients.csv', 'reference.csv', 'VERSION'))

    def selected(ref):
        if args.framingham:
            yield from (b for b in known.published() if b.task in TASKS[:2])
            yield from known.framingham(ref)
        if args.pce:
            yield from (b for b in known.published() if b.task == 'PCE-2013')
        if args.globorisk:
            yield from known.globorisk(ref)
        if args.prevent:
            yield from known.prevent_examples(ref)

    def inputs(batches, tasks):
        return _known(batches, tasks, None, sampling.Seen(), [], [])

    with sources.acquire(keys) as root:
        ref = root / 'reference'
        if args.framingham or args.globorisk or args.prevent or args.score2_diabetes or args.pce:
            tasks = (TASKS[:2] if args.framingham else ()) + (TASKS[7:22] if args.prevent else ())
            source_replay.run(root, out, args, inputs(selected(ref), tasks))
        if args.preventr:
            from . import preventr
            preventr.run(root, out, inputs(known.prevent(ref), TASKS[7:22]))
        if args.pooled_cohort:
            from . import pooled
            pooled.replay(root, out)
        if args.repairs:
            from . import repair_sources
            repair_sources.replay(root, out)
        if args.who:
            from . import who
            who.run(root, out, inputs(known.who(ref), TASKS[-2:]))


def collect(out, phase, *, framingham=None, score2_diabetes=None):
    if phase not in ('develop', 'references'):
        raise ValueError('invalid comparison phase')
    if phase == 'references':
        gates.check_protocol()
        readiness.development()
    chart_sources.bind()
    audit, seen, alternatives, summaries = Adjudicator(), sampling.Seen(), [], []
    diagnostics = {}
    prior = attribution.Index() if phase == 'develop' else None
    scope = evidence_scope.Evidence() if phase == 'develop' else None
    challenges = transfer.Challenges() if phase == 'develop' else None
    population = eligibility.Audit() if phase == 'develop' else None
    history = regressions.History() if phase == 'develop' else None
    tables = band_stats.Tables() if phase == 'develop' else None
    ports = port_controls.Recorder() if phase == 'develop' else None
    rectangles = interaction_probes.reserve(seen)
    repair_inputs = repair_banks.build_banks(seen)
    if phase == 'references':
        probe_audit.reserve(seen)
        fingerprint_audit.reserve(seen, read_json(HERE / 'development/fingerprint-resolution.json'),
                                  read_json(HERE / 'development/fingerprint-inputs.json')['tasks']['PCE-2013'])
        chart_sources.reserve(seen)
    lipid_cases, examples, age_cases = [], [], []
    bindings = source_replay.Bindings()
    engines = {name: source_replay.Bindings(name) for name in ('preventr', 'who')}
    with sources.acquire() as root:
        binary = controls.compile_qrisk(root)
        scm = list(smart.known(root))
        bundle.write_csv(out / 'smart2.csv', smart.diagnostic(scm))

        def follow(batch, scores, article, accepted):
            t, src = batch.task, batch.source
            if src == 'ACC constants':
                # Consume the 20,000 inputs here rather than retaining a second bulk panel.
                models = conflicts.cook_models(root)
                bundle.write_csv(out / 'pce-versions.csv', conflicts.pce(models, batch.cases, scores, accepted))
                history.pce(batch.cases, scores, accepted)
                band_audit.pce(tables, batch.cases, scores, accepted)
                fingerprint_audit.pce(out, batch.cases, scores, accepted)
            elif src == 'WHO chart':
                band_audit.who(tables, t, batch.cases, scores)
            elif t in conflicts.PROGRAMS or t.startswith(('MESA-', 'Reynolds-')) or (t, src) == ('PCE-2013', 'paper'):
                diagnostics[t, src] = batch.cases, scores, article
                if t == 'MESA-CHD-CAC' and src == 'MESA archived displays':
                    # A nested sensitivity, not further ledger observations.
                    diagnostics[t, conflicts.MESA_SUBSET] = (
                        list(compress(batch.cases, accepted)), list(compress(scores, accepted)), None)

        def evidence():
            checks = follow if phase == 'develop' else None
            for row in _known(known.batches(root, scm), TASKS, binary, seen, alternatives, summaries, checks):
                bindings.add(row)
                if row['task'].startswith('PREVENT-'):
                    engines['preventr'].add(row)
                elif row['task'].startswith('WHO-'):
                    engines['who'].add(row)
                audit.add(row)
                if prior is not None:
                    prior.add(row)
                    scope.add(row)
                    challenges.add(row)
                    population.add(row)
                    history.add(row)
                    if row['origin'] == 'constructed':
                        ports.add(row)
                        if ':age:' in row['case'] or row['case'].endswith(':interior'):
                            age_cases.append(row)
                    if row['authority'] in ('paper', 'workbook') and (row['task'], row['source'], row['case']) in demo.CASES:
                        examples.append(row)
                    if row['task'] == faults.LAB and row['wrapper'] == 'accepted':
                        lipid_cases.append(row)
                yield baseline_record(row)
        bundle.write_csv(out / 'comparisons.csv', evidence())
        if phase == 'develop':
            conflicts.write(root, out, diagnostics, tables)
            reports = sources.verification_reports(root)
            corners = repair_audit.corners(binary, challenges, out)
        if phase == 'references':
            prospective.collect(root, binary, seen, out, audit,
                                framingham=framingham, score2_diabetes=score2_diabetes)
            for name in ('LICENSE', 'src/cvd_risk/qrisk3/LICENSE'):
                shutil.copyfile(root / name, out / ('MIT.txt' if name == 'LICENSE' else 'LGPL.txt'))
    replay_digest = bindings.verify()
    engine_digests = {name: pairs.verify() for name, pairs in engines.items()}
    control_digest = readiness.verify_controls(audit)
    coverage = audit.coverage(phase)
    bundle.write_csv(out / 'coverage.csv', coverage)
    bundle.write_csv(out / 'versions.csv', alternatives)
    if bundle.digest(out / 'versions.csv') != PROTOCOL['archived_answers']['versions_sha256']:
        raise ValueError('unexpected change to the shared version diagnostics')
    bundle.write_csv(out / 'reconciliation.csv', summaries)
    sources.write_notices(out)
    if phase == 'develop':
        bundle.write_csv(out / 'readiness.csv', readiness.inventory(coverage, audit))
        for name, table in scope.tables(coverage, read_csv(out / 'readiness.csv')):
            bundle.write_csv(out / (name+'.csv'), table)
        bundle.write_csv(out / 'contribution-index.csv', prior.rows(reports, out, audit.by_source))
        selection.write(out, coverage, prior, audit, summaries, diagnostics)
        selection.examples(out, examples, diagnostics)
        faults.write(out, lipid_cases)
        challenges.write(out)
        population.write(out)
        interactions.write(out, challenges)
        anchors.write(out, rectangles)
        history.write(out, diagnostics)
        plan = band_audit.check_design(out)
        band_audit.write(out, tables, history, challenges)
        transfer_audit.write(out, plan['transfer'], challenges, history)
        repair_audit.write(out, repair_inputs, challenges, corners)
        catalogs = probe_audit.write(out, seen, fingerprint_audit.TASKS)
        fingerprint_audit.write(out, seen, catalogs, ports.tasks, diagnostics)
        chart_sources.reserve(seen)
        band_audit.check_design(out, band_audit.FOLLOWUP, band_audit.FOLLOWUP_SHA256)
        invariants.write(out)
        population_spec.write(out, population.rules)
        design.write(out)
        age_bounds.write(out, age_cases)
        domain_audit.write(out)
        minimize_ledger(out)
        ports.write(out)
        for name, rows in pressure_check.evaluate(lambda key: (out / key).read_bytes()).items():
            bundle.write_csv(out / (name+'.csv'), rows)
        (out / 'legacy.md').write_text(legacy.supplement(), encoding='utf-8')
        bundle.write_json(out / 'manifest.json', dict(phase='develop', files=bundle.hashes(out),
            inputs_sha256=gates.fingerprint(gates.files(include_manifest=False)),
            engine_controls_sha256=control_digest,
            known_profiles_sha256={t: hashlib.sha256(keys).hexdigest() for t, keys in prospective.reservations(seen)},
            sources=bundle.digest(HERE / 'sources.json'), source_replay_sha256=replay_digest,
            comparator_sha256=engine_digests,
            distribution_sha256=bundle.digest(HERE / 'distribution.csv'),
            smart_original_sha256=bundle.digest(HERE / 'fixtures/smart-original.json'),
            known_counts=known.REQUIRED, clinrisk=sources.notice(),
            smoke_exclusions=_reserved(seen, PROTOCOL['smoke']['roster']),
            external='Bulk inputs and pairs are identified by case digests. The shared ledger omits answers and residuals for both groups in protocol.archived_answers. It keeps decisions and the local values needed for fixed controls and PREVENT correction replay. The distribution amendment excludes the unversioned MESA service observation. See Verification.md before copying evidence. Case is upstream ID, one-based archive row for MESA archived displays or zero-based chart index. Separate replay outcomes are in fixtures/source-replay.csv, engine-controls.csv, preventr.csv and who.csv. Historical release replays are in fixtures/repair-replay.json and the eight QRISK3 corners are separate development evidence, not primary observations. Generated probe comparisons use separate known and new source pairs. These and all diagnostic examples are development evidence only. Rectangle, preventr signal and PooledCohort BMI receipts are also separate development checks, not additional primary observations.'))
    else:
        minimize_ledger(out)
        bundle.save(out / 'reserved.npz', **{t: np.frombuffer(keys, dtype='u1').reshape(-1, 16)
                                             for t, keys in prospective.reservations(seen)})
        eligible = audit.eligibility(coverage) | dict(phase='references', evidence=bundle.hashes(out),
                                                     sources=prospective.pins())
        bundle.write_json(out / 'eligible.json', eligible)
        validate_references(out)


def validate_references(root):
    eligible = read_json(bundle.member(root, 'eligible.json'))
    if eligible['phase'] != 'references' or eligible['sources'] != prospective.pins():
        raise ValueError('invalid reference phase or source receipts')
    if bundle.hashes(root, ('eligible.json', 'protocol-lock.json', 'reference-lock.json')) != eligible['evidence']:
        raise ValueError('reference file digests differ')
    audit = Adjudicator()
    prospective.verify(root, audit)
    readiness.verify_controls(audit)
    coverage = audit.coverage('references')
    if [{k: str(v) for k, v in r.items()} for r in coverage] != list(read_csv(root / 'coverage.csv')):
        raise ValueError('reference coverage differs')
    if any(eligible[k] != v for k, v in audit.eligibility(coverage).items()):
        raise ValueError('eligibility differs from paired evidence')
    return eligible
