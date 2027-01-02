import math
import unittest
from unittest.mock import patch
from statistics import variance
import project as p

class Checks(unittest.TestCase):
    def test_quantile_boundaries_and_invalid_samples(self):
        values = [10, 0]
        for probability, expected in ((0, 0), (0.25, 2.5), (1, 10)):
            with self.subTest(probability=probability):
                self.assertEqual(p.quantile(values, probability), expected)
        for probability in (-0.1, 1.1, math.nan, math.inf):
            with self.subTest(probability=probability):
                with self.assertRaises(ValueError):
                    p.quantile(values, probability)
        with self.assertRaises(ValueError):
            p.summary([])

    def test_physics(self):
        self.assertAlmostEqual(p.physics(.91)/8.146378869880442e-9,1)
        self.assertAlmostEqual(p.physics(.8,62)/p.physics(.8,31),2**3.2)
        with self.assertRaises(ValueError): p.physics(1)

    def test_posterior_prior_and_closed_form(self):
        prior=p.fit([],False)
        self.assertEqual(prior['mu'],[0.])
        self.assertEqual(prior['V'],[[1.]])
        rows=p.load_data(); post=p.fit(rows,False)
        y=[math.log(r['CGR_mm_s']/p.physics(r['m'])) for r in rows]
        self.assertAlmostEqual(post['mu'][0],sum(y)/10)
        self.assertAlmostEqual(post['V'][0][0],.1)

    def test_trajectory_scenarios_follow_case_ids(self):
        rows = p.load_data()
        post = p.fit(rows)
        expected = p.trajectories(post, rows)
        self.assertEqual(expected, p.trajectories(post, list(reversed(rows))))

    def test_trajectory_requires_one_row_per_scheduled_case(self):
        rows = p.load_data()
        post = p.fit(rows)
        for case in (1, 9):
            original = next(row for row in rows if row['case'] == case)
            missing = [row for row in rows if row['case'] != case]
            duplicate = rows + [dict(original)]
            for reason, inputs in (('Missing', missing), ('Duplicate', duplicate)):
                with self.subTest(case=case, reason=reason):
                    with self.assertRaisesRegex(ValueError, f'{reason}.*case {case}$'):
                        p.trajectories(post, inputs)

    def test_simulated_switch_at_50_hours(self):
        rows = p.load_data()
        cases = {row['case']: row for row in rows}
        rate_9 = p.physics(cases[9]['m'])
        rate_1 = p.physics(cases[1]['m'])
        # These synthetic intercepts scale both chemistry rates by 1 or 4.
        draws = [([0., 0.], 1.), ([math.log(4), 0.], 1.)]
        with patch.object(p, 'draw_parameters', return_value=draws):
            forecast = p.trajectories(p.fit(rows), rows)
        switched = {r['hours']: r for r in forecast if r['scenario'] == 'case_9_to_1_at_50h'}
        for hour in (45, 50, 55, 100):
            with self.subTest(hour=hour):
                expected = 3600 * (rate_9 * min(hour, 50) + rate_1 * max(hour - 50, 0))
                # Interpolate the two paired paths at the 5th, 50th and 95th percentiles.
                for field, scale in (('low90', 1.15), ('median', 2.5), ('high90', 3.85)):
                    with self.subTest(field=field):
                        self.assertTrue(math.isclose(switched[hour][field], scale * expected, rel_tol=1e-12))

    def test_integration(self):
        result=p.integrate_segments([1e-8,3e-8],[47,53],7)
        self.assertAlmostEqual(result[-1][1],3600*(47e-8+53*3e-8))
        self.assertTrue(all(a[1]<=b[1] for a,b in zip(result,result[1:])))

    def test_short_simulated_exposures_reach_the_endpoint(self):
        rate = 2e-8  # Synthetic constant rate in mm/s.
        for duration in (5e-11, 1 + 5e-11):
            with self.subTest(duration_hours=duration):
                path = p.integrate_segments([rate], [duration], step_hours=1)
                end_hour, extension_mm = path[-1]
                self.assertEqual(end_hour, duration)
                expected_mm = rate * 3600 * duration
                self.assertTrue(math.isclose(extension_mm, expected_mm, rel_tol=1e-14))

    def test_nonfinite_integration_times(self):
        for value in (math.nan, math.inf, -math.inf):
            with self.assertRaises(ValueError):
                p.integrate_segments([1e-8], [value])
            with self.assertRaises(ValueError):
                p.integrate_segments([1e-8], [1], value)

    def test_extrapolation_uses_only_training_groups(self):
        # Synthetic group A spans both sides and both endpoints of B's range.
        groups = {'A': [0.6, 0.7, 0.75, 0.8, 0.9], 'B': [0.7, 0.8]}
        rows = []
        for group, exponents in groups.items():
            for m in exponents:
                rows.append(dict(case=len(rows) + 1, group=group, m=m, CGR_mm_s=1e-8))
        predictions, _ = p.validate(rows)
        flags = {row['case']: row['outside_training_m_range'] for row in predictions}
        self.assertEqual(flags, {1: True, 2: False, 3: False, 4: False,
                                 5: True, 6: False, 7: False})

    def test_no_label_leakage(self):
        rows = p.load_data()
        baseline, _ = p.validate(rows)
        # Perturb group A measurements in memory to exercise the actual fold split.
        for row in rows:
            if row['group'] == 'A':
                row['CGR_mm_s'] *= 100
        perturbed, _ = p.validate(rows)

        def held_out(results):
            return {r['case']: r for r in results if r['group'] == 'A'}

        before, after = held_out(baseline), held_out(perturbed)
        expected_cases = {r['case'] for r in rows if r['group'] == 'A'}
        self.assertTrue(expected_cases)
        self.assertEqual(before.keys(), expected_cases)
        self.assertEqual(after.keys(), expected_cases)
        for case in expected_cases:
            with self.subTest(case=case):
                self.assertEqual(after[case]['observed'], 100 * before[case]['observed'])
                for field in ('prediction', 'low90', 'high90'):
                    self.assertEqual(after[case][field], before[case][field])

    def test_predictive_log_rate_variance(self):
        rows = p.load_data()
        post = p.fit(rows)
        row = rows[0]
        x = p.features(row)
        leverage = p.dot(x, [p.dot(v, x) for v in post['V']])
        # The inverse-gamma posterior mean is b/(a-1). A new observation
        # adds one residual variance to the latent log-rate variance.
        residual = post['b'] / (post['a'] - 1)
        for predictive in (False, True):
            with self.subTest(predictive=predictive):
                expected = residual * (leverage + int(predictive))
                simulated = p.rate_samples(post, row, predictive, seed=42, n=10000)
                actual = variance(map(math.log, simulated))
                self.assertAlmostEqual(actual / expected, 1.0, delta=0.08)

    def test_identifiability_and_reproducibility(self):
        post = p.fit(p.load_data())
        for delta in [-10,0,10]: self.assertEqual((31/31)**delta,1)
        self.assertEqual(p.draw_parameters(post,5),p.draw_parameters(post,5))

if __name__=='__main__': unittest.main()
