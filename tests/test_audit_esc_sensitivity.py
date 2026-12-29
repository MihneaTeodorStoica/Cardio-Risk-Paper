# SPDX-License-Identifier: MIT
from decimal import Decimal, ROUND_HALF_UP
from itertools import product
import unittest

import numpy as np

from experiments.audit import esc_cells, esc_sensitivity as esc
from experiments.audit.registry import HERE, read_csv


class RoundingSensitivity(unittest.TestCase):
    def test_integer_display_at_half_integer_cut_and_inclusive_decimal_ties(self):
        # Whole rounding preserves a 2.5 cut, not a 5 cut. On an off-grid
        # 5.2 cut it can move a score down rather than up.
        values = [2.449, 2.45, 2.494, 2.495, 2.5, 4.5, 4.95, 4.995, 5., 5.2, 5.49, 5.5] + [6.]*68
        for cuts in ((2.5, 5.), (5.2, 7.5)):
            actual = esc.first_indices(lambda b: values[b-100], esc._targets(cuts))
            expected = []
            for quantum in (None, '1', '0.1', '0.01'):
                scores = [Decimal(str(x)) for x in values]
                if quantum:
                    scores = [x.quantize(Decimal(quantum), rounding=ROUND_HALF_UP) for x in scores]
                expected.extend(sum(x < Decimal(str(c)) for x in scores) for c in cuts)
            self.assertEqual(actual, expected)

    def test_full_line_recovers_crossings_split_by_printed_cells(self):
        # The first three pairs straddle a seam or cross on the seam itself.
        # The next two touch the ends of the full 100–179 support.
        raw = np.array([21, 21, 20, 1, 80, 78, 35, 0, 80])
        shown = np.array([19, 20, 19, 0, 79, 78, 37, 0, 80])
        summary = esc.boundary_counts(raw, shown)
        self.assertEqual((summary['raw_split_only'], summary['raw_recovered']), (3, 2))
        self.assertEqual((summary['rounded_split_only'], summary['rounded_recovered']), (3, 2))
        self.assertEqual((summary['same'], summary['earlier'], summary['later']), (1, 3, 1))
        self.assertEqual((summary['raw_only'], summary['rounded_only']), (1, 1))
        self.assertEqual((summary['up'], summary['down'], summary['max_shift']), (6, 2, 2))

    def test_one_input_is_not_two_pressure_intervals(self):
        p = dict(age=42, sex='female', diabetes=0, smoker=0, region='high', hdl_chol=1.4, total_chol=5.9)
        targets = esc._targets((2.5, 7.5))
        first = esc.first_indices(lambda b: esc_cells.printed_score('SCORE2', p | dict(sbp=b)), targets)
        raw, shown = np.array([first[:2]]), np.array([first[4:6]])
        counts = esc.profile_counts(esc._bands(raw), esc._bands(shown))
        self.assertEqual((counts['inputs'], counts['same'], counts['up'], counts['down']), (80, 79, 1, 0))
        self.assertEqual(counts['band_0_to_1'], 1)
        intervals = {(r['step_mmhg'], r['start_mod']): r for r in esc.interval_counts(raw, shown)
                     if r['span'] == 'within'}
        self.assertEqual((intervals[1, 'all']['hidden'], intervals[1, 'all']['created']), (1, 1))
        self.assertEqual((intervals[2, 0]['retained'], intervals[2, 1]['retained']), (0, 1))

    def test_every_spacing_and_start_offset_matches_literal_cutoff_pairs(self):
        raw = np.array([[0, 21], [10, 80], [20, 60], [1, 79], [15, 17], [40, 42]])
        shown = np.array([[0, 19], [8, 79], [20, 62], [0, 80], [10, 19], [38, 40]])
        a, b = [np.array([[sum(j >= c for c in row) for j in range(80)] for row in ends])
                for ends in (raw, shown)]
        observed = esc.profile_counts(esc._bands(raw), esc._bands(shown))
        for i, j in product(range(3), repeat=2):
            self.assertEqual(observed[f'band_{i}_to_{j}'], np.count_nonzero((a == i) & (b == j)))
        got = {(r['step_mmhg'], r['span'], r['start_mod']): r for r in esc.interval_counts(raw, shown)}
        for h, span in product((1, 2, 5, 10), ('within', 'joined')):
            for phase in (['all', *range(h)] if h > 1 else ['all']):
                starts = [p for p in range(100, 180-h) if (span == 'joined' or p//20 == (p+h)//20)
                          and (phase == 'all' or p % h == phase)]
                def events(bands):
                    return {(line, p, k) for line, row in enumerate(bands) for p in starts
                            for k in (1, 2) if row[p-100] < k <= row[p+h-100]}
                before, after = events(a), events(b)
                r = got[h, span, phase]
                self.assertEqual((r['pairs'], r['raw'], r['rounded'], r['retained'], r['hidden'], r['created']),
                                 (len(starts)*len(a), len(before), len(after), len(before & after),
                                  len(before-after), len(after-before)), (h, span, phase))

    def test_cholesterol_sensitivity_keeps_identical_non_hdl_support(self):
        for task, ages in [('SCORE2', (40, 49)), ('SCORE2', (50, 69)), ('SCORE2-OP', (70, 89))]:
            for sex, baseline in [('female', 14), ('male', 12)]:
                original, common = esc._lipids(task, ages, sex)
                # Independently apply the 319 mg/dL ceiling to every HDL assumption.
                allowed = lambda h: {n for n in range(30, 70) if (n+h)/10 <= 319*.02586}
                self.assertEqual(set(original), allowed(baseline))
                self.assertEqual(common, set.intersection(*(allowed(baseline+x) for x in (-4, -2, 0, 2, 4))))

    def test_original_cell_analysis_and_individual_input_denominators(self):
        dev = HERE / 'development'
        def default(row):
            return row['support'] == 'original' and row['decimals'] == '1'
        def key(row):
            return row['task'], row['scope'], row['parameters']
        previous = {key(r): r for r in read_csv(dev / 'esc-pressure-steps.csv')}
        profiles = {key(r): r for r in read_csv(dev / 'esc-profile-bands.csv') if default(r)}
        steps = {key(r): r for r in read_csv(dev / 'esc-step-sensitivity.csv') if default(r)
                 and r['span'] == 'within' and r['step_mmhg'] == '1' and r['start_mod'] == 'all'}
        shifts = [r for r in read_csv(dev / 'esc-boundary-shifts.csv') if default(r)]
        for k, row in previous.items():
            self.assertEqual([steps[k][field] for field in ('pairs', 'raw', 'rounded', 'retained', 'hidden', 'created')],
                             [row[field] for field in ('pairs', 'raw', 'tenth', 'retained', 'hidden', 'created')])
            self.assertEqual(int(profiles[k]['inputs']), int(row['lines']) * 20)
            for direction in ('up', 'down'):
                self.assertEqual(int(profiles[k][direction]), sum(int(r[direction]) for r in shifts if key(r) == k))
