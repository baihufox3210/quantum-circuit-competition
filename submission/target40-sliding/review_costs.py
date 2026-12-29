"""Measure mixed ranks and crossover costs without rebuilding the circuits."""

import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from verifiers.dfthcsos.example_submission.angle_k_reference_circuit import batch_deltas
from verifiers.dfthcsos.example_submission.sliding_angle_k_circuit import Echelon

BASE = Path(__file__).resolve().parent


def rank(matrix):
    rows = np.packbits(matrix, axis=1)
    return len(Echelon([int.from_bytes(row, "little") for row in rows]))


def mixed(words, low):
    """Zero-address row/column subtraction on complete blocks only."""
    n = len(words) // low * low
    table = ((words[:n, :, None] >> np.arange(7)) & 1).reshape(n // low, low, -1)
    return (table ^ table[:, :1] ^ table[:1] ^ table[:1, :1])[1:, 1:]


def width(words):
    t = mixed(words, 16)
    return rank(t.reshape(-1, t.shape[-1]).T)


def main():
    with (
        ZipFile(BASE / "submission.zip") as z,
        z.open("dfthcsos/submission.npz") as stream,
        np.load(stream) as data,
    ):
        words = data["angle_words"]
    report = json.loads((BASE / "verify/chemistry.json").read_text())
    scores = json.loads((BASE / "manifest.json").read_text())["estimated_scores"]
    t = report["toffoli_count"]
    q = report["num_qubits"]
    fixed = report["resources"]["heuristic_toffoli"]
    base_q = q - report["resources"]["angles_persistent_qubits"]
    print("Joint low-four mixed rank on the first 1216 addresses:", width(words))
    for j in (4, 5, 6, 7, 8, 10, 15):
        deltas = batch_deltas(words, j)
        costs = [width(delta) for delta in deltas]
        high = [rank(mixed(delta, 8).reshape(151, -1)) for delta in deltas]
        ceiling = int(np.ceil((t * q / (base_q + 7 * j) - fixed) / 2) - 1)
        print(
            f"J={j} slots={len(deltas)} sum_width={sum(costs)} "
            f"min_high_rank={min(high)} max_pass_to_improve={ceiling}"
        )
        if j == 5:
            print("Slot widths:", costs)
    for target in [3553, 3537, 3517, 3507, 3506, 3468, 3415, 3379]:
        total = fixed + 2 * target
        print(
            target,
            round(report["lambda_eff"] * q * total),
            round(scores["default"] * (t / total) ** (1 / 3), 6),
        )


if __name__ == "__main__":
    main()
