import json
import unittest
from pathlib import Path

import numpy as np

from submission.target40.invsqrt.screen_boundary import SPEC, boundary_xs, evaluate, screen

PUBLIC = Path(__file__).resolve().parents[2] / 'strategy-round/invsqrt/public'


class TestBoundaryPoints(unittest.TestCase):
    def test_groups_cover_plan_points_and_are_distinct(self):
        groups = boundary_xs(8)
        self.assertEqual(groups['x957'].tolist(), [957])
        self.assertEqual(groups['max_x'].tolist(), sorted([SPEC.max_x - d for d in range(4)]))
        stride = 1 << (SPEC.width - 1 - 8)
        interval = groups['interval_start'].tolist()
        self.assertIn(1 << 20, interval)  # delta = 0 of the first radix-4 row
        self.assertIn((1 << 20) + stride - 1, interval)  # last delta of that row
        self.assertIn((1 << 20) + stride, interval)  # first delta of the next row
        self.assertIn((1 << 20) - 1, interval)  # radix-4 scale change below the first row
        self.assertIn(3 * (1 << 19), interval)  # radix-4 scale change at 1.5 * 2^(2k)
        self.assertIn((1 << 21), groups['parity_switch'].tolist())  # upper radix-4 scale, alignment switch
        exponent = groups['exponent_switch'].tolist()
        parity = groups['parity_switch'].tolist()
        for k in range(SPEC.width):
            self.assertIn(1 << k, exponent)
            if 2 * k + 1 < SPEC.width:
                self.assertIn(1 << (2 * k + 1), parity)
        for xs in groups.values():
            self.assertEqual(len(xs), len(np.unique(xs)))
            self.assertTrue(np.all((xs >= 1) & (xs <= SPEC.max_x)))
            self.assertTrue(np.all(np.diff(xs) > 0))


class TestEvaluator(unittest.TestCase):
    def test_known_bad_phase_fails_with_official_tolerance(self):
        import kickmix as km
        builder = km.CircuitBuilder()
        x = builder.create_quantum_register(SPEC.width, name='x')
        builder.z_pow(x[0], 0.25)  # Constant 1/4 turn: wrong for every x.
        with self.assertRaises(AssertionError):
            evaluate(builder.finish_circuit(), SPEC, np.array([1], np.uint64),
                     shots=1, batch_size=256, seed=0)

    def test_public_receipt_matches_short_screen(self):
        result = screen(PUBLIC / 'invsqrt.kmb', max_workers=2, shots=1, batch_size=256, seed=0)
        receipt = json.loads((PUBLIC / 'verify-full.json').read_text())
        self.assertEqual(result['circuit_sha256'], receipt['circuit_sha256'])
        self.assertEqual(result['status'], 'PASS')
        self.assertEqual(sum(g['points'] for g in result['groups'].values()), 212)
        # The known worst point of the public solution is inside its tolerance.
        self.assertEqual(result['groups']['x957']['worst_x'], 957)
        self.assertLessEqual(result['groups']['x957']['worst_error_over_tolerance'], 1)
        # This public circuit's sampled gate counts are close to the official receipt.
        for group in result['groups'].values():
            self.assertGreaterEqual(group['sample_cost_estimate'], 49000)

            self.assertLessEqual(abs(group['toffoli_count'] - receipt['toffoli_count']),
                                 0.01 * receipt['toffoli_count'])



if __name__ == '__main__':
    unittest.main()
