# SPDX-License-Identifier: MIT
"""One generation path; a second, fit-free path from observed records and parameters."""

from contextlib import ExitStack, contextmanager
from pathlib import Path
import shutil

import numpy as np

from . import (adapters, baselines, benchmark, bundle, controls, diagnostics, engines, gates,
               learners, learning, panels, readiness, references, sample_effects, sampling, sources, tails)
from .registry import FIELDS, HERE, PROTOCOL, ROOT, SPECS, TASKS, executable_tasks, read_csv


def _dictionary(phase, roster):
    info = dict(phase=phase, inventory=list(TASKS), fitted=roster if len(roster) >= 2 else [],
        units='Scores and differences in percentage points; rates in [0,1]. Empty cells are not estimable or not applicable.',
        reference='Coverage is for fixed tasks, not profiles. Developer displays and charts cannot establish unrounded agreement.',
        reference_counts='fresh_planned and fresh_attempted count new checks. fresh_comparable counts determinate matches and mismatches, not refusals or indeterminate answers. fresh_rejected and fresh_indeterminate count those separately. fresh_result grades completeness and agreement on the new panel alone; fresh_max_abs_pp is the maximum absolute difference on unrounded pairs, blank if none. The task status also accounts for known evidence and controls. Unit failures are internal, not developer disagreements.',
        direction='Prediction minus implementation. Equality at a cutoff enters the upper band.',
        source_receipt='sources.json pins code, coefficients, external evidence, acquisition and limitations.',
        qrisk3='Keep ClinRisk.md with QRISK3 scores. Show the warning or a prominent link alongside displayed scores.',
        score2_diabetes='Keep SCORE2-Diabetes.md with numerical pairs. Noncommercial verification only; never use as training labels.',
        framingham='Keep Framingham.md with both 2008 models. No workbook redistribution or FHS endorsement.',
        distribution='Keep Verification.md and applicable source notices with extracts. No release approval follows from replay.',
        scope='Synthetic engineering test only. No clinical use. No inference about patients.')
    if phase == 'run':
        ref = PROTOCOL['reference']
        info['reference_terms'] = {t: r['release_terms'] for t, r in ref['executable_authorizations'].items()}
        if len(roster) >= 2:
            cleared = ref['cleared_outputs']
            info['data_and_model_terms'] = {t: cleared[t]['release_terms'] for t in roster}
            info['joint_terms'] = cleared[roster[0]]['joint_terms']
    else:
        info['release'] = 'Smoke only. No permission for public scores or model distribution is implied.'
    if len(roster) < 2:
        return info | dict(reason='Fewer than two eligible tasks: no learned or timing analyses.')
    return info | dict(
        features={t: FIELDS[t] for t in roster},
        inputs='Rows follow manifest feature order. Labels are zero-indexed in codebooks. x is float64 with 0 only as a placeholder where missing=true. row_id=cluster_id is (first registry index of stratum + 1) × 10^9 + partition index × 10^7 + candidate position. Fingerprint is the first 128 SHA-256 bits of shared predictors.',
        partitions=list(sampling.PARTITIONS),
        draws='0 accepted; 1 invalid; 2 duplicate; 3 unused batch suffix. All accepted near candidates retained. cut is nearest applicable cutoff (ties lower), 0 if no rule. Only selected=true enters prediction records.',
        fits='One numeric archive per arm and seed. tN means zero-based inventory index. mean/sd: observed training values. w/b: dense layer weights/biases, inactive weights retained. Parity: library raw percentages on disjoint profiles. Training ns include partial_fit calls, not data preparation or export.',
        predictions='Task files contain paired row IDs, raw and clipped network percentages for broad and selected near inputs. Held-out developer answers include source digest, IDs and input fingerprints. Accepted=false denotes rejection, with zero only as a storage placeholder. Signed decomposition uses only matched unrounded scores. Legacy observations are not study labels.',
        secondary=PROTOCOL['secondary'],
        training_streams=sampling.training_streams(phase, PROTOCOL[phase]),
        repeats='train-2 etc. use independent streams with common exclusions. secondary/train-N/ repeats only full and prefix comparisons on original broad IDs. sample-training.csv records the crossed fits, with directories relative to the bundle. Blank regression seed means one fit per training sample and size. For structural fits the moments apply to the derived columns. response gives the fit scale and link_clipped counts training fractions changed for the link only.',
        sensitivity='sample-grid.csv: clipped broad MAE or named minus reference MAE (pp). Each cell uses identical evaluation IDs. sample-means.csv averages over fit seeds for a sample, or samples for a fit seed. sample-variation.csv: population SD of each set of marginal means and RMS of the doubly centered grid, not confidence limits. Fit seed varies initialization and batch order. No seed dispersion for deterministic levels or deterministic differences.',
        secondary_files='Directories under secondary/ use the same neural fit and prediction arrays. Subset IDs are zero-based registry indices. Prefix and subset predictions are broad only. secondary-training.csv lists the actual participating tasks, optimizer counters and prefix lengths. Only the primary fits enter sizes and route timing.',
        baselines='ridge-N/fits/TASK archives contain mean, sd, coef and intercept, with raw library percentages in parity/. Products follow the upper triangle of the task-local design in row order, excluding within-field pairs except numeric squares. The sex curvature arm appends standardized age squared times the male minus female indicator. fixed means deterministic; blank seed in summary tables. Training ns cover the solver call only. Full-size baseline predictions also include any selected near rows.',
        partner_effects='interference.csv: partner added to target and other_partners, allocated across all orders, or substituted for instead_of in two-task training. learning-effects.csv: current minus reference. Counts refer to per-profile changes in absolute error, averaged over fits first for paired mean rows. Reduction and increase are positive contributions divided by all profiles, not just changed profiles.',
        curves='learning-curves.csv reports individual broad fits. In learning-efficiency.csv blank first_sustained_n means no tested prefix matched the full independent mean at that and every larger size. This is not a clinical or population sample-size requirement.',
        tails='error-tails.csv and age-sweeps.csv join by task, arm, seed and broad_row_id. Raw and clipped maxima can select different rows; one trace suffices for identical anchors. top_share is blank if total absolute error is zero. Sweeps keep other fields fixed; no new developer evidence.',
        timing='One ordered route per process, workload, round and order, in ns. Summary ms from stored observations. File counts exclude caches, interpreter and training-only packages.',
        analysis='Near rows are descriptive. Broad Wilson intervals are pointwise for independent synthetic draws. Contrasts are shared minus independent MAE in pp. Weight individual identifies a single task; family and task are fixed-weight averages. Intervals condition on these fits and the synthetic design. Clinical limits and safety decisions are out of scope. Worst-case perturbations are exploratory, not causal.')


def _dispatch():
    requests = []
    for t in TASKS:
        if FIELDS[t]:
            requests.extend([dict(task=t, **controls.control(t)), dict(task=t)])
        else:
            requests.append(dict(task=t))
    for req, result in zip(requests, adapters.route(requests), strict=True):
        expected = 'unavailable' if not FIELDS[req['task']] else 'ok' if 'age' in req else 'invalid_input'
        if result['status'] != expected:
            raise ValueError(f"dispatch failed: {req['task']} expected {expected}")
        yield result


def _references(out, phase, src):
    folder = out / 'references'
    if phase == 'smoke':
        dev = HERE / 'development'
        readiness.development()
        folder.mkdir()
        for name in (*sources.NOTICES, 'manifest.json', 'coverage.csv', 'smart2.csv', 'versions.csv', 'reconciliation.csv',
                     'display-bounds.csv', 'score2-versions.csv', 'score2-chart-cases.csv',
                     'display-contrasts.csv', 'diabetes-displays.csv', 'score2-order.csv',
                     'score2-precision.csv', 'score2-presentation.csv',
                     'esc-cell-bands.csv', 'esc-color-cases.csv', 'esc-pressure-steps.csv',
                     'esc-step-sensitivity.csv', 'esc-profile-bands.csv', 'esc-boundary-shifts.csv',
                     'reference-sensitivity.csv', 'reference-pairs.csv', 'reviewer-cases.json',
                     'evidence-scope.csv', 'panel-scope.csv', 'pce-intermediates.csv', 'prevent-resolution.csv', 'probe-choice.csv',
                     'contribution-index.csv', 'fault-cases.csv', 'fault-summary.csv',
                     'fault-signatures.csv', 'fault-suites.csv', 'fault-access.csv', 'fault-probes.json',
                     'challenge-cases.csv', 'challenge-summary.csv', 'challenge-suites.csv',
                     'eligibility-rules.csv', 'eligibility-probes.csv', 'eligibility-summary.csv',
                     'budget-calls.csv', 'budgets.csv', 'relation-panel.json', 'relation-checks.csv',
                     'relation-example.json', 'relation-summary.csv', 'route-relations.csv', 'interaction-cases.csv',
                     'interaction-summary.csv', 'interaction-bands.csv', 'population-spec.json', 'population-fields.csv',
                     'anchor-detection.csv', 'anchor-layouts.csv', 'anchor-omissions.csv',
                     'anchor-screen.csv', 'anchor-products.csv', 'anchor-rank.csv', 'anchor-proof.json',
                     'interaction-layouts.csv', 'interaction-minima.csv', 'interaction-witnesses.csv', 'interaction-menu.csv',
                     'rectangle-panel.json', 'rectangle-example.json', 'rectangle-bounds.csv', 'rectangle-envelopes.csv',
                     'rectangle-trials.csv', 'rectangle-hidden.csv', 'release-tests.csv',
                     'release-subsets.csv', 'bmi-tests.csv', 'source-tests.csv',
                     'band-displays.csv', 'band-shifts.csv', 'band-changes.csv', 'band-distances.csv',
                     'band-windows.csv', 'transfer-ceilings.csv',
                     'transfer-inputs.json', 'transfer-alarms.json', 'transfer-receipt.json',
                     'transfer-sets.csv', 'transfer-summary.csv', 'transfer-targets.csv',
                     'repair-inputs.json', 'repair-outcomes.json', 'repair-receipt.json', 'rank-alarms.json',
                     'repair-sets.csv', 'repair-pairs.csv', 'repair-summary.csv', 'repair-prefixes.csv',
                     'repair-means.csv', 'repair-validation.csv', 'repair-residuals.csv',
                     'repair-witnesses.csv', 'rank-summary.csv',
                     'probe-inputs.json', 'probe-outcomes.json', 'probe-receipt.json',
                     'probe-inventory.csv', 'probe-objectives.csv', 'probe-contrasts.csv',
                     'probe-pairs.csv', 'probe-summary.csv', 'probe-means.csv',
                     'probe-witnesses.csv', 'probe-validation.csv', 'probe-sensitivity.csv',
                     'rank-targets.csv', 'rank-corners.csv', 'rank-trials.csv',
                     'common-trials.csv', 'common-summary.csv', 'age-controls.json', 'approximation-bounds.csv',
                     'age-breaks.csv', 'age-minimax.csv', 'domain-inputs.json', 'domain-anchors.csv',
                     'domain-curves.csv', 'domain-intervals.csv', 'domain-pieces.csv', 'domain-pressure.csv',
                     'domain-guards.csv', 'pressure-crossings.csv', 'pressure-grids.csv',
                     'pressure-summary.csv', 'pressure-costs.csv', 'fingerprint-inputs.json',
                     'fingerprint-resolution.json', 'fingerprint-branch.json', 'fingerprint-parity.csv', 'fingerprint-questions.csv',
                     'fingerprint-pairs.csv', 'fingerprint-paths.csv', 'fingerprint-sources.csv',
                     'fingerprint-versions.csv', 'fingerprint-precision.csv', 'fingerprint-pce.csv'):
            shutil.copyfile(dev / name, folder / name)
        bundle.write_csv(out / 'dispatch.csv', _dispatch())
        roster = PROTOCOL['smoke']['roster']
    elif phase == 'run':
        eligible = references.validate_references(src)
        roster = eligible['roster']
        shutil.copytree(src, folder)
        for key in (gates.PROTOCOL_LOCK, gates.REFERENCE_LOCK):
            shutil.copyfile(ROOT / key, folder / Path(key).name)
    else:
        raise ValueError('unknown study phase')
    shutil.copyfile(folder / 'coverage.csv', out / 'reference-coverage.csv')
    sources.write_notices(out)
    bundle.write_json(out / 'data-dictionary.json', _dictionary(phase, roster))
    if len(roster) < 2:
        shutil.copyfile(folder / 'coverage.csv', out / 'coverage.csv')
    return roster


def _inputs(out, phase, roster, settings, original, parts, seen, summary):
    retained = {}
    for part in parts:
        if original is None:
            stream = sampling.draw_partition(roster, part, settings, seen, small=phase == 'smoke')
        else:
            stream = panels.verify_partition(original, roster, part, settings, seen, small=phase == 'smoke')
        retained[part] = {}
        for panel in stream:
            path = panels.path(panel.task, part)
            if original is None:
                bundle.save(out / path, **panel.arrays())
            else:
                _copy(original, out, path)
            summary.append(panels.summary(panel))
            retained[part][panel.task] = panels.selected(panel)
        if list(retained[part]) != panels.inventory(roster, part):
            raise ValueError(f'{part}: missing or unordered task panels')
    return retained


def _copy(root, out, name):
    target = bundle.member(out, name)
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(bundle.member(root, name), target)


def _fit(out, settings, roster, inputs, original):
    params = learners.parameters(settings)
    train = {t: inputs['train'][t] for t in roster}
    parity = {t: inputs['parity'][t] for t in roster}
    arms = params['arms']
    records, loaded = [], {}
    if original is not None:
        records = list(read_csv(original / 'training.csv'))
    for seed in settings['fit_seeds']:
        directory = Path('fits') / str(seed)
        if original is None:
            results = learners.fit({t: p.rows for t, p in train.items()}, {t: p.labels for t, p in train.items()},
                seed, out / directory, protocol=params, roster=roster, parity={t: p.rows for t, p in parity.items()})
            records.extend(results)
            loaded[seed] = {arm: learners.load(out / directory / (arm+'.npz'), protocol=params, roster=roster)
                            for arm in arms}
        else:
            observed = [r for r in records if r['seed'] == str(seed)]
            loaded[seed] = learners.verify_fits(original / directory, seed, observed, train, parity,
                                                protocol=params, roster=roster)
            for arm in arms:
                for sub in ('', 'parity'):
                    _copy(original, out, (directory / sub / (arm+'.npz')).as_posix())
    per_seed = len(arms) + (len(roster)-1 if 'independent' in arms else 0)
    if [int(r['seed']) for r in records] != [s for s in settings['fit_seeds'] for _ in range(per_seed)]:
        raise ValueError('unexpected training grid')
    bundle.write_csv(out / 'training.csv', records)
    return loaded, records


def _additional(out, settings, roster, inputs, original, sizes, primary, *, subsets):
    initial = {int(r['seed']): r['initial_sha256'] for r in primary}
    records, grids = [], {}
    for folder, n, group, arms in learning.grids(roster, sizes, subsets=subsets):
        options = settings | dict(layout_roster=roster, arms=arms, prefix=n)
        src = original / folder if original is not None else None
        models, measured = _fit(out / folder, options, group, inputs, src)
        for r in measured:
            if r['initial_sha256'] != initial[int(r['seed'])]:
                raise ValueError('secondary fit did not start at the paired initial state')
            records.append(dict(directory=folder, distinct_train=n, participants=';'.join(group), **r))
        grids[folder] = n, group, models
    bundle.write_csv(out / 'secondary-training.csv', records)
    return grids, records


def _outputs(out, task, data, models, original):
    results = {part: {} for part in data}
    for seed, fits in models.items():
        for arm, model in fits.items():
            name = f'predictions/{seed}/{arm}/{task}.npz'
            saved = {} if original is None else bundle.read_arrays(original / name)
            if original is not None and set(saved) != {part+'_'+suffix for part in data for suffix in ('id', 'raw', 'clipped')}:
                raise ValueError('prediction grid differs')
            for part, panel in data.items():
                calculated, clipped = model.predict(task, panel.rows)
                if original is None:
                    saved[part+'_id'], saved[part+'_raw'], saved[part+'_clipped'] = panel.ids, calculated, clipped
                else:
                    ids, raw, shown = (saved[part+'_'+key] for key in ('id', 'raw', 'clipped'))
                    if (not np.array_equal(ids, panel.ids) or ids.dtype != panel.ids.dtype or
                            raw.shape != calculated.shape or raw.dtype != calculated.dtype or shown.dtype != raw.dtype or
                            not np.array_equal(shown, np.clip(raw, 0., 100.)) or
                            not np.allclose(raw, calculated, atol=PROTOCOL['fit']['parity_pp'], rtol=0)):
                        raise ValueError(f'{name}/{part}: predictions differ from NumPy inference')
                results[part][seed, arm] = (saved[part+'_raw'], saved[part+'_clipped'])
            if original is None:
                bundle.save(out / name, **saved)
            else:
                _copy(original, out, name)
    return results


def _secondary_outputs(out, original, task, data, models, results, grids, regressions, analysis, crossed, stream):
    """Reuse the actual primary predictions at the full size and both subset endpoints."""
    full = analysis.sizes[-1]
    broad = {'broad': data['broad']}
    curves, subsets = {full: results['broad']}, {}
    for folder, (n, group, fits) in grids.items():
        if task not in group:
            continue
        src = original / folder if original is not None else None
        scores = _outputs(out / folder, task, broad, fits, src)['broad']
        if n == full:
            subsets[group] = scores
        else:
            curves[n] = scores
    for n in analysis.sizes:
        folder = baselines.directory(n)
        src = original / folder if original is not None else None
        scores = _outputs(out / folder, task, data if n == full else broad,
                          {'fixed': regressions[task, n]}, src)
        for part, values in scores.items():
            dest = results[part] if n == full else curves[n]
            dest.update({('', arm): pair for (_, arm), pair in values.items()})
    crossed.observe(stream, data['broad'], curves)
    if stream != 'train':
        return
    analysis.compare(data['broad'], curves, subsets)
    scorers = {(seed, arm): model for seed, fits in models.items() for arm, model in fits.items()}
    scorers.update({('', arm): model for arm, model in regressions[task, full].items()})
    tails.investigate(data['broad'], results['broad'], scorers, analysis.tables, analysis.phase)


def _developer_scores(out, task, part, ids, rows, session, original):
    path = f'comparators/{task}/{part}.npz'
    identities = np.frombuffer(b''.join(sampling.fingerprint(r) for r in rows), dtype='<u8').reshape(-1, 2)
    expected = dict(row_id=ids, fingerprint=identities,
                    source_sha256=np.frombuffer(bytes.fromhex(engines.source_hash(task)), dtype='u1'))
    if original is None:
        answers = session.scores(task, rows)
        accepted = np.array([v is not None for v in answers], dtype=bool)
        scores = np.array([0. if v is None else v for v in answers], dtype='<f8')
        bundle.save(out / path, **expected, accepted=accepted, percent=scores)
    else:
        observed = bundle.read_arrays(original / path)
        scores, accepted = observed['percent'], observed['accepted']
        if (set(observed) != {*expected, 'accepted', 'percent'}
                or any(observed[k].dtype != v.dtype or not np.array_equal(observed[k], v) for k, v in expected.items())
                or scores.shape != (len(ids),) or scores.dtype != np.dtype('<f8')
                or accepted.shape != scores.shape or accepted.dtype != bool or (scores[~accepted] != 0.).any()
                or (task not in engines.GLOBO and not accepted.all()) or not ((scores >= 0) & (scores <= 100)).all()):
            raise ValueError(f'{task}: invalid held-out developer records')
        _copy(original, out, path)
    scores[~accepted] = np.nan
    return scores


@contextmanager
def _oracle(out, phase, roster, original, framingham):
    # Check sources before drawing. Request answers only after fitting. Replay stays offline.
    permitted = ('QRISK3',) if phase == 'smoke' else executable_tasks(PROTOCOL)
    active = [t for t in roster if t in permitted]
    with ExitStack() as stack:
        session = None
        if original is None and active:
            keys = sources.C_FILES if 'QRISK3' in active else ()
            root = stack.enter_context(sources.acquire(keys))
            session = engines.Engines(root, active, framingham=framingham)
        if 'QRISK3' in active:
            for name, key in zip(('LGPL.txt', 'MIT.txt'), sources.C_FILES[2:], strict=True):
                if original is None:
                    shutil.copyfile(root / key, out / name)
                else:
                    if bundle.digest(original / name) != sources.PINS['fixtures'][key]['sha256']:
                        raise ValueError('missing or altered reference notice')
                    _copy(original, out, name)

        def evaluate(task, part, ids, rows):
            if task not in active:
                return None
            return _developer_scores(out, task, part, ids, rows, session, original)

        yield evaluate


def _sample(out, original, settings, roster, inputs, secondary, crossed, part):
    """Reuse the original fits. Additional streams see the same broad and parity rows."""
    first = part == 'train'
    directory = '' if first else f'secondary/{part}/'
    root = out / directory
    src = original / directory if original is not None else None
    models, primary = _fit(root, settings, roster, inputs, src)
    grids, extra = _additional(root, settings, roster, inputs, src, secondary.sizes, primary, subsets=first)
    regressions = baselines.prepare(root, src, inputs['train'], inputs['parity'], secondary.sizes)
    crossed.record(part, directory, primary, extra, read_csv(root / 'baseline-training.csv'))
    original_predictions = {}
    for task in roster:
        data = {'broad': inputs['broad'][task]}
        if first and task in inputs['near']:
            data['near'] = inputs['near'][task]
        results = _outputs(root, task, data, models, src)
        _secondary_outputs(root, src, task, data, models, results, grids, regressions, secondary, crossed, part)
        if first:
            original_predictions[task] = results
    return models, original_predictions


def _study(out, phase, roster, original=None, *, framingham=None):
    if len(roster) < 2:
        return
    settings = PROTOCOL[phase]
    secondary = learning.Analysis(roster, settings, phase)
    crossed = sample_effects.Crossed(roster, settings, phase)
    with _oracle(out, phase, roster, original, framingham) as reference:
        seen = references.exclusions(out / 'references' if phase == 'run' else None)
        summary = []
        inputs = _inputs(out, phase, roster, settings, original, panels.PARTS, seen, summary)
        models, predictions = _sample(out, original, settings, roster, inputs, secondary, crossed, 'train')
        del inputs['train']
        for part, seed in crossed.streams.items():
            if part == 'train':
                continue
            schedule = settings | dict(n=settings['n'] | {part: settings['n']['train']},
                                       seeds=settings['seeds'] | {part: seed})
            inputs['train'] = _inputs(out, phase, roster, schedule, original, [part], seen, summary)[part]
            _sample(out, original, settings, roster, inputs, secondary, crossed, part)
            del inputs['train']
        bundle.write_csv(out / 'coverage.csv', summary)
        del seen
        analysis = diagnostics.Analysis(roster, settings, phase)
        for task in roster:
            for part, values in predictions[task].items():
                panel = inputs[part][task]
                analysis.compare(panel, values, reference(task, part, panel.ids, panel.rows))
        analysis.investigate(models, reference)
    for key, rows in (analysis.finish() | secondary.finish() | crossed.finish()).items():
        bundle.write_csv(out / (key+'.csv'), rows)
    if original is None:
        benchmark.measure(out, roster, settings)
    else:
        for path in ('timing.csv', 'installation.csv'):
            _copy(original, out, path)
    bundle.write_csv(out / 'timing-summary.csv', benchmark.summarize(out, roster, settings, infer=phase == 'run'))
    bundle.write_csv(out / 'sizes.csv', benchmark.sizes(out, settings['fit_seeds']))


def run(out, phase, environment, source, *, framingham=None):
    roster = _references(out, phase, source)
    _study(out, phase, roster, framingham=framingham)
    bundle.write_json(out / 'manifest.json', bundle.receipt(out, phase, roster, environment))


def reconstruct(root, out, manifest):
    phase = manifest['phase']
    roster = _references(out, phase, root / 'references')
    if roster != manifest['roster']:
        raise ValueError('roster differs from reference evidence')
    _study(out, phase, roster, original=root)
    computed = bundle.hashes(out)
    changed = sorted(k for k in computed.keys() | manifest['files'].keys() if computed.get(k) != manifest['files'].get(k))
    if changed:
        raise ValueError('derived data or file grid differs: ' + ', '.join(changed[:4]))
