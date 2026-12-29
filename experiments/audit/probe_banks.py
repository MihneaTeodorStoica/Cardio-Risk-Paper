# SPDX-License-Identifier: MIT
"""Bind common API projections and replay the previously examined development repairs."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import tempfile

from . import bundle, gates, probe_check, probe_factory, probe_plan, repair_banks, repair_sources, sources
from .registry import read_json


def known_panels():
    pins = read_json(repair_banks.SOURCES)
    for role, panels in [('repair', repair_banks.REPAIRS), ('control', repair_banks.CONTROLS)]:
        for name, patch, bank, field in panels:
            task, allowed, omitted = repair_banks.BANKS[bank]
            # Same capabilities on every revision of a given API. Numeric JS
            # forms handle missing values; the Rust type has two diabetes bits.
            stress = ()
            if patch in (*repair_sources.FRS, 'positive-lipids'):
                stress = tuple(k for k in probe_plan.WIRE if k != 'conflict')
            elif patch == 'diabetes-type':
                stress = ('conflict',)
            elif patch == 'age-gap':
                stress = ('fraction',)
            yield name, dict(cohort='known', repository=pins[patch]['repository'], patch=patch,
                             kind=pins[patch]['kind'], role=role, field=field, native=bank,
                             interface=dict(task=task, allowed=allowed, omitted=omitted, stress=stress))


def build(specifications, catalogs=None):
    """Use exactly the same selection code for old and previously unexamined sources."""
    panels, banks = {}, {}
    if catalogs is None:
        catalogs = {}
    for name, item in specifications:
        if name in panels:
            raise ValueError(f'duplicate contrast: {name}')
        task = item['interface']['task']
        if task not in catalogs:
            catalogs[task] = probe_factory.catalog(task)
        menus = {}
        for menu in ('original', 'valid', 'generated'):
            cfg = dict(item['interface'])
            if menu != 'generated':
                cfg['stress'] = ()
            key = task + ':' + ('original' if menu == 'original' else 'auto') + ':' + gates.fingerprint(cfg)[:16]
            if key not in banks:
                if menu == 'original':
                    cfg.pop('stress')
                    pool = probe_plan.baseline(**cfg)
                else:
                    pool = probe_plan.project(cases=catalogs[task], **cfg)
                banks[key] = pool
            menus[menu] = key
        panels[name] = item | dict(menus=menus)
    return dict(panels=panels, banks=banks, budgets=probe_plan.BUDGETS)


def requests(data, panel):
    rows = {}
    for name in panel['menus'].values():
        bank = data['banks'][name]
        for r in bank['calls']:
            k = r['call']
            p = bank['requests'][k]
            if rows.setdefault(k, p) != p:
                raise ValueError('conflicting input ID')
    return rows


def _arguments(panel, p, stage):
    patch = panel['patch']
    if patch in (*repair_sources.FRS, 'positive-lipids'):
        wire = {'age': 'age', 'sbp': 'sbp', 'total_chol': 'totalChol', 'hdl_chol': 'hdl'}
        q = dict.fromkeys(wire) | p
        args = repair_sources._arguments(patch, panel['native'], panel['field'], q, stage)
        for key in wire.keys()-p.keys():
            del args[wire[key]]
        return args
    return repair_sources._arguments(patch, panel['native'], panel['field'], p, stage)


def batches(data, arguments):
    for name, panel in sorted(data['panels'].items()):
        rows = requests(data, panel)
        for stage in repair_sources.STAGES:
            distinct, index, lookup = [], {}, {}
            for k, p in sorted(rows.items()):
                args = arguments(panel, p, stage)
                sig = gates.fingerprint(args)
                if sig not in lookup:
                    lookup[sig] = len(distinct)
                    distinct.append(args)
                index[k] = lookup[sig]
            for bank in panel['menus'].values():
                keys = data['banks'][bank]['requests']
                if len({index[k] for k in keys}) != len(keys):
                    raise ValueError(f'{name}: duplicate API calls within one menu')
            yield name, stage, distinct, index


def certificate(data, arguments):
    return dict(selection=probe_check.selection(data),
                arguments_sha256=gates.fingerprint(list(batches(data, arguments))))


def fetch(root, pins):
    files = {}
    for spec in pins.values():
        for stage in repair_sources.STAGES:
            for key, pair in spec['files'].items():
                digest = pair[stage]['sha256']
                identity = spec[stage], key
                if identity in files and files[identity][0] != digest:
                    raise ValueError('conflicting scientific source pins')
                files[identity] = digest, spec, stage
    with ThreadPoolExecutor(5) as pool:
        jobs = [pool.submit(repair_sources._fetch, root, spec, stage, key)
                for (_, key), (_, spec, stage) in files.items()]
        for job in jobs:
            job.result()


def paired(data, arguments, run):
    observations = {name: {} for name in data['panels']}
    for name, stage, distinct, index in batches(data, arguments):
        results = run(data['panels'][name], stage, distinct)
        if len(results) != len(distinct):
            raise ValueError(f'{name}: incomplete native response')
        for k, i in index.items():
            observations[name].setdefault(k, []).append(results[i])
    return observations


def known_replay(data, root):
    pins = read_json(repair_banks.SOURCES)
    fetch(root, pins)

    def run(panel, stage, rows):
        patch, field = panel['patch'], panel['field']
        entry = repair_sources._entry(patch, panel['native'], field)
        scores = repair_sources._run(root / pins[patch][stage], entry, field, rows)
        return ['nonfinite display' if isinstance(v, str) and v.startswith('NaN with band: ') else v for v in scores]

    observed = paired(data, _arguments, run)
    earlier = read_json(repair_banks.REPLAY)['outcomes']
    for name, answers in earlier.items():
        if {k: observed[name][k] for k in answers} != answers:
            raise ValueError(f'{name}: original paired observations changed')
    return observed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--replay', type=Path, help='verify the input-only certificate before fetching reviewed code')
    args = parser.parse_args()
    sources.environment()
    data = build(known_panels())
    receipt = certificate(data, _arguments)
    with bundle.stage(args.output) as out:
        if args.replay is None:
            bundle.write_json(out / 'probe-known-selection.json', receipt)
            return
        if read_json(args.replay) != receipt:
            raise ValueError('earlier input or native argument choice changed')
        with tempfile.TemporaryDirectory() as td:
            observed = known_replay(data, Path(td))
        tables = probe_check.evaluate(data, observed, receipt['selection'])
        bundle.write_json(out / 'probe-known.json', dict(selection_sha256=gates.fingerprint(receipt), outcomes=observed))
        for key, rows in tables.items():
            bundle.write_csv(out / (key+'.csv'), rows)


if __name__ == '__main__':
    main()
