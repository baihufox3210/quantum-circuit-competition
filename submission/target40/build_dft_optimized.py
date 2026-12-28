#!/usr/bin/env python3
"""Build and compare DFTHCSOS paired-ANF ANGLE families for different batches.

Run from the data directory with PYTHONPATH=kickmix:. Use --factorization
with an NPZ containing both a refit and the angle words it uses.
"""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path

from verifiers.dfthcsos.example_submission.angle_k_reference_circuit import (
    batch_deltas,
    load_angle_words,
    write_kmx_family,
)
from verifiers.dfthcsos.example_submission.paired_anf_angle_k_circuit import (
    build_paired_anf_circuit,
)
from verifiers.dfthcsos.verify import (
    QUBIT_CAP,
    evaluate_words,
    load_inputs,
    load_tree_edges,
    rejection_reason,
    resource_costs,
    score_from_metrics,
)


def main() -> None:
    target_dir = Path(__file__).resolve().parent
    default_factorization = (
        target_dir.parent / "strategy-round/dfthcsos/c45-final/submission.npz"
    )
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch", type=int, nargs="+", default=[3, 4])
    parser.add_argument("--factorization", type=Path, default=default_factorization)
    parser.add_argument("--output-base", type=Path, default=target_dir / "dfthcsos")
    parser.add_argument("--brot", type=int, default=7)
    parser.add_argument("--low-bits", type=int, default=4)
    parser.add_argument(
        "--compress-outputs", action=argparse.BooleanOptionalAction, default=True
    )
    parser.add_argument("--only-report", action="store_true",
                        help="Compute static costs without writing circuit files.")
    args = parser.parse_args()

    words = load_angle_words(args.factorization)
    inputs = load_inputs(args.factorization)
    if not 1 <= args.brot <= 63 or words.min() < 0 or int(words.max()) >= 1 << args.brot:
        parser.error("Angle words must fit in the requested brot (1–63).")
    if any(not 1 <= batch <= words.shape[1] for batch in args.batch):
        parser.error(f"Batch sizes must be between 1 and {words.shape[1]}.")
    edges = load_tree_edges(args.factorization, ())
    metrics = evaluate_words(inputs, words, edges, args.brot)

    for batch in sorted(set(args.batch)):
        circuits = [
            build_paired_anf_circuit(
                delta, args.brot, low_bits=args.low_bits, qubit_cap=QUBIT_CAP,
                compress_outputs=args.compress_outputs,
            )
            for delta in batch_deltas(words, batch)
        ]
        per_pass = sum(c.operation_statistics().num_toffoli_like for c in circuits)
        resources = resource_costs(inputs, circuits, args.brot, 2 * per_pass)
        reason = rejection_reason(metrics, resources)
        if reason is not None:
            parser.exit(1, f"Batch {batch} rejected: {reason}\n")
        score = score_from_metrics(metrics, resources)
        print(
            f"Batch {batch}: {len(circuits)} circuits, {resources['angles_qubits']} ANGLE qubits, "
            f"{resources['qubits']} total qubits, {per_pass} ANGLE Toffolis/pass, "
            f"{resources['toffoli']:.0f} total Toffolis, static score {score:,.2f}",
            flush=True,
        )
        if not args.only_report:
            output_dir = args.output_base / f"batch{batch}"
            destination = output_dir / "submission.npz"
            if destination.exists():
                raise FileExistsError(destination)
            write_kmx_family(circuits, output_dir, format="kmb")
            shutil.copyfile(args.factorization, destination)


if __name__ == "__main__":
    main()
