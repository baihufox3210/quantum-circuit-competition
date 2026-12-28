import json
from pathlib import Path
import unittest

from submission.target40.invsqrt.screen_cost import bound, screen, unconditional_counts


class TestScreen(unittest.TestCase):
    def test_conditionals_and_phase_classes(self):
        counts = unconditional_counts("""
CCX q0 q1 q2
CCZ q0 q1 q2 if b0
PUSH_CONDITION if b0
CSWAP q0 q1 q2
PUSH_CONDITION if b1
Z_POW q0 0.125
POP_CONDITION
CCX q0 q1 q2
POP_CONDITION
Z_POW q0 0.5
Z_POW q0 0.25
Z_POW q0 0.125
""".splitlines())
        self.assertEqual(counts, {'CCX': 1, 'clifford': 1, 't': 1, 'rotation': 1})
        self.assertGreater(bound(counts, 36, 49000)['score_floor'], 45)

    def test_empty_and_malformed(self):
        self.assertEqual(bound(unconditional_counts([]), 22, 49000)['score_floor'], 0)
        for op in ['POP_CONDITION', 'PUSH_CONDITION if b0']:
            with self.assertRaises(ValueError):
                unconditional_counts([op])

    def test_public_receipt(self):
        directory = Path(__file__).resolve().parents[2] / 'strategy-round/invsqrt/public'
        receipt = json.loads((directory / 'verify-full.json').read_text())
        result = screen(directory / 'invsqrt.kmb', 49000.)
        self.assertEqual(result['sha256'], receipt['circuit_sha256'])
        self.assertEqual(result['static_toffoli_like'], receipt['max_toffoli_count'])
        self.assertLessEqual(result['score_floor'], receipt['score'])
        self.assertGreater(result['score_floor'], 49000)


if __name__ == '__main__':
    unittest.main()
