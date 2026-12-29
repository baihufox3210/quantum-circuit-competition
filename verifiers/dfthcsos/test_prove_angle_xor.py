"""Small positive and adversarial cases for the independent ANGLE proof."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import kickmix as km

from .example_submission.angle_k_reference_circuit import (
    build_angle_k_family,
    write_kmx_family,
)
from .prove_angle_xor import prove_angle_xor, prove_slot
from .scoreinfra.circuits import InvalidCircuits

# Deliberately reverse the target qubit order relative to the physical ids.
REGISTERS = """APPEND_TO_REGISTER q2 r0
REGISTER r0 "selection"
APPEND_TO_REGISTER q1 r1
APPEND_TO_REGISTER q0 r1
REGISTER r1 "word_0"
"""


class TestAngleProof(unittest.TestCase):
    def test_target_product_and_reused_outcome(self):
        # Measure (z0 + z1) z0 = z0 + z1 z0, then reuse b0 to measure 1.
        circuit = km.Circuit(REGISTERS + """CX q1 q0
CCX q0 q1 q3
HMR q3 b0
CX q1 q0
CZ q0 q1 if b0
Z q1 if b0
X q3
HMR q3 b0
NEG if b0
CX q2 q1
X q0
""")
        self.assertEqual(prove_slot(circuit, np.array([[2], [3]])), 2)

    def test_rejects_faults_invisible_on_the_zero_target(self):
        for gate, error in [
            ("CX q1 q0", "incorrect final q0"),
            ("CX q1 q2", "incorrect final q2"),
            ("CCX q0 q1 q3", "incorrect final q3"),
            ("CCX q0 q1 q3\nHMR q3 b0", "uncorrected phase"),
            ("CX q0 q3\nR q3", "reset on nonzero"),
        ]:
            with self.subTest(gate=gate), self.assertRaisesRegex(InvalidCircuits, error):
                prove_slot(km.Circuit(REGISTERS + gate), np.zeros((2, 1), dtype=int))

    def test_overwritten_outcomes_do_not_cancel(self):
        circuit = km.Circuit(REGISTERS + "X q3\nHMR q3 b0\nX q3\nHMR q3 b0")
        with self.assertRaisesRegex(InvalidCircuits, "uncorrected phase"):
            prove_slot(circuit, np.zeros((2, 1), dtype=int))

    def test_rejects_unsupported_instructions(self):
        for gate in ["Z_POW q0 0.125", "X q0 if b0", "Z q0 if b0"]:
            with self.subTest(gate=gate), self.assertRaises(InvalidCircuits):
                prove_slot(km.Circuit(REGISTERS + gate), np.zeros((2, 1), dtype=int))

    def test_reference_table_and_padding(self):
        # Five valid addresses and three angles, with a fourth padding word.
        words = np.array([[0, 2, 1], [1, 3, 2], [0, 1, 2], [1, 0, 1], [3, 3, 0]])
        circuits = build_angle_k_family(words, brot=2, batch_size=2)
        with TemporaryDirectory() as tmp:
            root = Path(tmp)

            def save():
                np.savez(root / "submission.npz", U=np.ones((1, 1, 4)), W=np.ones((1, 1, 1)),
                         H1_I=0, H2_I=np.zeros((1, 1)), Hsym_lower=np.zeros(10),
                         angle_words=words, tree_edges=np.array([[0, 1], [0, 2], [0, 3]]))

            save()
            write_kmx_family(circuits, root, format="kmb")
            self.assertEqual(prove_angle_xor(root)["status"], "PASS")
            words[4, 2] ^= 1
            save()
            with self.assertRaisesRegex(InvalidCircuits, "ANGLE_1: .*address 4"):
                prove_angle_xor(root)
            words[4, 2] ^= 1
            save()
            pad = circuits[-1].register_data["word_1"][0].id
            bad = km.Circuit(str(circuits[-1]) + f"\nX q{pad}")
            write_kmx_family((circuits[0], bad), root, format="kmb", overwrite=True)
            with self.assertRaisesRegex(InvalidCircuits, f"ANGLE_1: incorrect final q{pad}"):
                prove_angle_xor(root)


if __name__ == "__main__":
    unittest.main()
