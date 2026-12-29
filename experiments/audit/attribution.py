# SPDX-License-Identifier: MIT
"""Join editorial attributions to the existing ledger, never to prospective pairs."""

from collections import defaultdict
import re

from . import bundle, sources
from .registry import HERE, INVENTORY, read_csv, unique

BASE = 'https://github.com/m-aljasem/PyCVDRisk/blob/' + sources.PINS['commit'] + '/reference/'


def _claims(reports, out):
    used = set()
    claims = unique((r['claim'], r) for r in read_csv(HERE / 'fixtures/contributions.csv'))
    for key, row in claims.items():
        if not (key and row['previously_reported'] and row['unresolved'] and
                (row['reproduced_here'] or row['added_explanation'] or row['additional_observation'])):
            raise ValueError(f'{key}: incomplete attribution')
        for cite in row['upstream'].split(';'):
            path, anchor = cite.split('#')
            lines = re.fullmatch(r'L(\d+)(?:-L(\d+))?', anchor)
            if not lines or not 1 <= int(lines[1]) <= int(lines[2] or lines[1]) <= reports.get(path, 0):
                raise ValueError(f'{key}: missing report or invalid lines: {cite}')
            used.add(path)
        for name in row['local_evidence'].split(';'):
            folder, rel = name.split('/', 1)
            base = {'fixtures': HERE / 'fixtures', 'development': out}[folder]
            if not bundle.member(base, rel).is_file():
                raise ValueError(f'{key}: missing supporting evidence: {name}')
    if used != reports.keys():
        raise ValueError('unused verification report')
    return claims


class Index:
    """Keep case identifiers for exceptions, not copies of external grids or scores."""

    def __init__(self):
        self.counts = defaultdict(int)
        self.exceptions = defaultdict(list)

    def add(self, row):
        if row['origin'] not in ('known', 'constructed'):
            raise ValueError('prospective evidence cannot be attributed as prior work')
        if row['source'] in ('unit pair', 'boundary'):
            return
        key = tuple(row[k] for k in ('task', 'source', 'same_version', 'authority', 'precision', 'outcome'))
        self.counts[key] += 1
        # All rows of a large stratum remain addressable by the six columns above.
        if row['outcome'] not in ('agree', 'compatible') and self.counts[key] <= 256:
            self.exceptions[key].append(row['case'])

    def rows(self, reports, out, totals):
        claims = _claims(reports, out)
        assigned = {}
        for claim, r in claims.items():
            scope = r['scope']
            tasks = [scope] if scope in INVENTORY else [t for t, spec in INVENTORY.items() if spec['family'] == scope]
            for source in r['sources'].split(';'):
                keys = [(t, source) for t in tasks if (t, source) in totals]
                if not keys or any(key in assigned for key in keys):
                    raise ValueError(f'{claim}: absent or overlapping scope for {source}')
                assigned.update(dict.fromkeys(keys, claim))
        if {k[:2] for k in self.counts} != assigned.keys() or {t for t, _ in assigned} != INVENTORY.keys():
            raise ValueError('unmapped task or comparison source in contribution register')
        for key, n in sorted(self.counts.items()):
            task, source, same, authority, precision, outcome = key
            claim = assigned[task, source]
            total = totals[task, source].total()
            ids = self.exceptions.get(key, ())
            cases = 'all' if n == total else ';'.join(ids) if len(ids) == n else 'filter by outcome'
            yield dict(claim=claim, task=task, source=source, same_version=same, authority=authority,
                       precision=precision, outcome=outcome, n=n, source_n=total, case_ids=cases,
                       reports=';'.join(BASE + x for x in claims[claim]['upstream'].split(';')))
