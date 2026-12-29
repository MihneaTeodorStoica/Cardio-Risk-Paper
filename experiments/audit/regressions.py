# SPDX-License-Identifier: MIT
"""Which known changes are visible to different checks? Never use a source contrast as a defect."""

from collections import Counter, defaultdict
from math import comb, prod

from . import adapters, bundle, pooled, transfer, versions, worked
from .comparisons import TOL, compare
from .registry import HERE, SPECS, decode, read_csv, unique

SIGNALS = HERE / 'fixtures/preventr-signals.csv'
STAGES = ('correction', 'post')
BRANCHES = (('female', 0), ('female', 1), ('male', 0), ('male', 1))


def signal(before, after, public_before, public_after):
    internal = abs(after-before) > TOL
    public = public_before != public_after
    return ('quiet', 'public', 'internal', 'both')[2*internal+public]


def uniform(branches, alarms):
    """Four IDs without replacement. Covering four branches requires one alarm per branch."""
    flagged = Counter(branches[k] for k in alarms)
    n = len(branches)
    return dict(subsets=comb(n, 4), any_alarm=comb(n, 4)-comb(n-len(alarms), 4),
                all_branches=prod(flagged[k] for k in BRANCHES))


def _selections(model, profiles):
    decile = '5' if model in ('sdi', 'full') else 'None'
    choices = {'age extremes': transfer._extremes(profiles),
               'measured': {('boundary', f'{sex}:addon:{dm}:{decile}') for sex in (0, 1) for dm in (0, 1)},
               'absent': {('boundary', f'{sex}:absent:{dm}') for sex in (0, 1) for dm in (0, 1)}}
    for name, keys in choices.items():
        if len(keys) != 4 or not keys <= profiles.keys():
            raise ValueError(f'{model}: incomplete {name} selection')
        if name != 'age extremes':
            for k in keys:
                p = profiles[k]
                optional = [p[f] for f in ('hba1c', 'uacr', 'sdi') if f in p]
                if any((v is None) != (name == 'absent') for v in optional):
                    raise ValueError(f'{model}: wrong optional inputs')
    return choices


def _check_replay(task, observations, prior):
    """Reconcile the case-level signals with the original aggregate R replay."""
    if len(observations) != int(prior['n']):
        raise ValueError(f'{task}: incomplete change series')
    for stage in STAGES:
        if set(r[stage] for r in observations.values()) - {'both', 'public', 'internal', 'quiet', 'refused'}:
            raise ValueError(f'{task}: unrecognized release status')
    fields = Counter(r['reason'] for r in observations.values() if r['reason'])
    if (any((r[stage] == 'refused') != bool(r['reason']) for r in observations.values() for stage in STAGES)
            or ';'.join(f'{k}:{v}' for k, v in sorted(fields.items())) != prior['port_only_fields']
            or sum(r['correction'] in ('both', 'internal') for r in observations.values()) != int(prior['version_changes'])
            or sum(r['correction'] in ('both', 'public') for r in observations.values()) != int(prior['visible_changes'])
            or sum(r['post'] not in ('quiet', 'refused') for r in observations.values()) != int(prior['post_changes'])):
        raise ValueError(f'{task}: release changes do not reconcile with the prior R run')


def _summarize(task, profiles, observations, totals, subsets):
    opts = SPECS[task]['options']
    branches = {k: (p['sex'], p['diabetes']) for k, p in profiles.items()}
    if set(branches.values()) != set(BRANCHES):
        raise ValueError(f'{task}: incomplete branch coverage')
    choices = _selections(opts['model'], profiles)
    for stage in STAGES:
        refused = {k for k, r in observations.items() if r[stage] == 'refused'}
        for mode in ('internal', 'public'):
            alarms = {k for k, r in observations.items() if r[stage] in ('both', mode)}
            tag = dict(task=task, comparison=stage, resolution=mode)
            subsets.append(tag | dict(pool=len(profiles)) | uniform(branches, alarms))
            for name, keys in [('all', profiles.keys()), *choices.items()]:
                flagged = keys & alarms
                totals.append(tag | dict(strategy=name, calls=len(keys), both_refused=len(keys & refused),
                    paired=len(keys-refused), changes=len(flagged),
                    exercised=len({branches[k] for k in keys-refused}),
                    flagged_branches=len({branches[k] for k in flagged}),
                    cases='' if name == 'all' else ';'.join(f'{s}:{i}' for s, i in profiles if (s, i) in keys)))


class History:
    def __init__(self):
        self.profiles = defaultdict(dict)
        self.requests = defaultdict(dict)
        self.previous = defaultdict(dict)
        self.observed = defaultdict(dict)
        self.signals = unique(((r['model'], r['source'], r['case']), r) for r in read_csv(SIGNALS))
        self.contrasts = []

    def add(self, row):
        task = row['task']
        if not task.startswith('PREVENT-') or row['wrapper'] != 'accepted':
            return
        opts = SPECS[task]['options']
        key = row['source'], row['case']
        model, outcome = opts['model'], opts['outcome']
        p = decode(row['inputs'])
        if self.profiles[model].setdefault(key, p) != p or key in self.observed[task]:
            raise ValueError('unpaired historical inputs')
        result = self.signals[model, *key]
        if outcome == 'ascvd':
            self.requests[model][key] = row
        reports = {s: result[s+'_'+outcome] for s in STAGES}
        if not result['reason']:
            norm = adapters.normalize(task, adapters.entered(task, p, decode(row['units'])))
            current = row['actual_pp']
            old = versions.old_prevent(task, [norm], [current])[0]
            if outcome == 'ascvd':
                self.previous[model][key] = norm, old
            if signal(old, current, versions.rounded(old), versions.rounded(current)) != reports['correction']:
                raise ValueError(f'{task}/{key}: local version reconstruction and R change disagree')
        self.observed[task][key] = reports | dict(reason=result['reason'])

    def _contrast(self, task, source, resolution, profiles, outcomes):
        for rule in ('all', 'age extremes'):
            if rule == 'all':
                keys = profiles.keys()
            elif len(profiles) >= 4:
                keys = transfer._extremes(profiles)
            else:
                continue
            c = Counter(outcomes[k] for k in keys)
            self.contrasts.append(dict(task=task, sources=source, resolution=resolution, strategy=rule,
                                       n=len(keys), differences=c['disagree'], indeterminate=c['indeterminate'],
                                       selected_ids='' if rule == 'all' else ';'.join(str(k) for k in profiles if k in keys)))

    def pce(self, cases, scores, accepted):
        profiles, numerical, shown = {}, {}, {}
        for (i, p, right), left, within in zip(cases, scores, accepted, strict=True):
            if within:
                profiles[i] = p
                numerical[i] = compare(left, right, 'full')[0]
                shown[i] = 'disagree' if versions.rounded(left) != versions.rounded(right) else 'agree'
        for name, results in [('numerical', numerical), ('simulated 0.1 pp', shown)]:
            self._contrast('PCE-2013', 'printed vs Estimator Plus', name, profiles, results)

    def write(self, out, data):
        prior = unique((r['task'], r) for r in read_csv(HERE / 'fixtures/preventr.csv') if r['scope'] == 'accepted')
        if self.observed.keys() != prior.keys() or len(self.signals) != sum(map(len, self.profiles.values())):
            raise ValueError('incomplete PREVENT release series')
        totals, subsets = [], []
        for task, r in prior.items():
            group = self.profiles[SPECS[task]['options']['model']]
            if self.observed[task].keys() != group.keys():
                raise ValueError('PREVENT endpoints are not paired')
            _check_replay(task, self.observed[task], r)
            _summarize(task, group, self.observed[task], totals, subsets)
        bundle.write_csv(out / 'release-tests.csv', totals)
        bundle.write_csv(out / 'release-subsets.csv', subsets)
        bundle.write_csv(out / 'bmi-tests.csv', pooled.summaries())
        for t in ('SCORE2', 'SCORE2-OP'):
            cases, _, article = data[t, 'ESC chart']
            self._contrast(t, 'article vs guideline', 'chart labels', {i: p for i, p, _ in cases},
                           {i: 'disagree' if article[i] != y else 'agree' for i, p, y in cases})
        for t in ('MESA-CHD', 'MESA-CHD-CAC'):
            for src in ('MESA Figure 2', 'MESA Figure 6'):
                cases = data[t, src][0]
                self._contrast(t, 'Table 2 vs '+src, 'published 0.1 pp', {i: p for i, p, _ in cases},
                               {i: compare(worked.mesa(t, p), y, '0.1')[0] for i, p, y in cases})
        bundle.write_csv(out / 'source-tests.csv', self.contrasts)
