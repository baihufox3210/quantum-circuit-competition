"""Explore bath_size = 3, 4, 5 and compare qubit/Toffoli counts.

Builds the paired ANF angle_k circuits for each batch size and reports
circuit resources: qubits, Toffolis, and number of circuits. This helps
determine whether a smaller batch_size can trade off fewer qubits
against more circuits (higher Toffoli overhead per pass).

Usage:
    PYTHONPATH=kickmix:. ../.venv/bin/python \
        submission/target40/dfthcsos/build_batch.py \
        <factorization.npz> <output_base_dir> --brot 7 --batch-sizes 3 4 5

Or from the repository root:
    OPENBLAS_NUM_THREADS=2 PYTHONPATH=kickmix:. ../.venv/bin/python \
        submission/target40/dfthcsos/build_batch.py \
        submission/strategy-round/dfthcsos/c45-margin.npz \
        /tmp/batch-explore --brot 7 --batch-sizes 3 4 5
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from verifiers.dfthcsos.verify import SubmissionInputs, evaluate_words, load_inputs

from verifiers.dfthcsos.example_submission.paired_anf_angle_k_circuit import (
    build_paired_anf_circuit,
)
from verifiers.dfthcsos.example_submission.angle_k_reference_circuit import (
    batch_deltas, load_angle_words,
)


def compute_score(metrics: dict, resources: dict) -> float:
    """Compute lambda_eff * T_total * Q_total."""
    return float(metrics["lambda_eff"]) * float(resources["toffoli"]) * int(resources["qubits"])


def estimate_circuit_costs(
    factorization: Path, brot: int, batch_size: int, low_bits: int,
) -> dict:
    """Return resource estimates for a given batch_size using the paired ANF loader."""
    words = load_angle_words(factorization)
    deltas = batch_deltas(words, batch_size)
    circuits = []
    for i, delta in enumerate(deltas):
        try:
            circuit = build_paired_anf_circuit(
                delta, brot, low_bits=low_bits, compress_outputs=True,
            )
        except ValueError as e:
            print(f"  ERROR building circuit {i}: {e}", flush=True)
            return None
        circuits.append(circuit)

    qubits_list = [c.num_qubits for c in circuits]
    stats = [c.operation_statistics() for c in circuits]
    toffoli_list = [s.num_toffoli_like for s in stats]

    max_qubits = max(qubits_list)
    # Two passes (U_T and U_T^dagger)
    angles_toffoli = 2 * sum(toffoli_list)

    # Estimate full resource costs using the verifier's cost model
    # We need the state-prep costs which depend on R, B, C, N, brot, keep_bits
    inputs = load_inputs(factorization)
    num_vectors = inputs.num_vectors
    num_orbitals = inputs.num_orbitals

    # Use SpinFreeData_V1 cost model (matching heuristic_costs in verify.py)
    from verifiers.dfthcsos.scoreinfra.costs_prepare import SpinFreeData_V1
    from verifiers.dfthcsos.verify import KEEP_BITS
    rank, bases, copies = inputs.w.shape
    keep_bits = KEEP_BITS
    # heuristic_costs passes rank, bases, copies, N, brot to SpinFreeData_V1
    model = SpinFreeData_V1(rank, bases, copies, num_orbitals, keep_bits, brot)

    outer_qubits = model.outer_state_prep_qubit_cost()
    inner_qubits = model.inner_state_prep_qubit_cost()
    outer_prep_toffoli = int(model.outer_state_prep())
    inner_prep_toffoli = int(model.inner_state_prep())
    givens_toffoli = int(model.givens_rotations())
    outer_persistent = int(outer_qubits["persistent"])
    outer_temporary = int(outer_qubits["temporary"])
    inner_persistent = int(inner_qubits["persistent"])
    inner_temporary = int(inner_qubits["temporary"])

    # Compute heuristic cost
    angles_persistent = brot * batch_size
    num_circuits = len(circuits)
    # selection bits from num_vectors = N+R*B
    selection_bits = (num_vectors - 1).bit_length()
    angles_temporary = max(qubits_list) - selection_bits - angles_persistent

    # Persistent: outer persistent + inner persistent + angles persistent
    persistent = outer_persistent + inner_persistent + angles_persistent
    # Temporary: max of outer temp, inner temp, angles temp
    temporary = max(
        outer_temporary,
        inner_temporary,
        angles_temporary,
    )
    total_qubits = persistent + temporary

    angles_toffoli_per_pass = angles_toffoli / 2
    heuristic_toffoli = outer_prep_toffoli + inner_prep_toffoli + givens_toffoli

    total_toffoli = angles_toffoli + heuristic_toffoli

    return {
        "batch_size": batch_size,
        "num_circuits": len(circuits),
        "angles_qubits": max_qubits,
        "angles_persistent": angles_persistent,
        "angles_temporary": angles_temporary,
        "selection_bits": selection_bits,
        "angles_toffoli_per_pass": angles_toffoli_per_pass,
        "angles_toffoli": angles_toffoli,
        "heuristic_toffoli": heuristic_toffoli,
        "heuristic_qubits": total_qubits,
        "givens_toffoli": givens_toffoli,
        "outer_prep_toffoli": outer_prep_toffoli,
        "inner_prep_toffoli": inner_prep_toffoli,
        "persistent_qubits": persistent,
        "temporary_qubits": temporary,
        "toffoli": total_toffoli,
        "qubits": total_qubits,
        "qubits_list": qubits_list,
        "toffoli_list": toffoli_list,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("factorization", type=Path,
                        help="Input factorization .npz")
    parser.add_argument("output_base", type=Path,
                        help="Base directory for output circuits")
    parser.add_argument("--brot", type=int, default=7)
    parser.add_argument("--batch-sizes", type=int, nargs="+",
                        default=[3, 4, 5, 6],
                        help="Batch sizes to explore (default: 3 4 5 6)")
    parser.add_argument("--low-bits", type=int, default=4,
                        help="Number of low address bits for paired ANF (default: 4)")
    parser.add_argument("--build", action="store_true",
                        help="Actually build and write circuit files (default: estimate only)")
    args = parser.parse_args()
    if not args.factorization.is_file():
        parser.error(f"Factorization file {args.factorization} does not exist.")

    # Load metrics for baseline comparison
    inputs = load_inputs(args.factorization)
    with np.load(args.factorization, allow_pickle=False) as data:
        edges = data["tree_edges"]
        words = data["angle_words"]
    metrics = evaluate_words(inputs, words, edges, args.brot)
    lambda_eff = metrics["lambda_eff"]

    print(f"Factorization: {args.factorization}")
    print(f"lambda_eff = {lambda_eff:.6f}, Lambda = {metrics['Lambda']:.6f}")
    print(f"brot = {args.brot}, low_bits = {args.low_bits}")
    print()

    header = (f"{'BS':>3} {'Cirs':>4} {'Q_ang':>6} {'T_per_pass':>10} "
              f"{'T_total':>10} {'Q_total':>8} {'Score/1e6':>12} {'AngCap':>6}")
    print(header)
    print("-" * len(header))

    results = []
    for bs in args.batch_sizes:
        cost = estimate_circuit_costs(args.factorization, args.brot, bs, args.low_bits)
        if cost is None:
            print(f"{bs:>3}  FAILED")
            continue
        results.append(cost)

        score = lambda_eff * cost["toffoli"] * cost["qubits"]
        ang_cap = "OK" if cost["angles_qubits"] <= 128 else "FAIL"
        print(f"{bs:>3} {cost['num_circuits']:>4} {cost['angles_qubits']:>6} "
              f"{cost['angles_toffoli_per_pass']:>10.0f} {cost['toffoli']:>10.0f} "
              f"{cost['qubits']:>8} {score/1e6:>12.2f} {ang_cap:>6}")

    print()
    print("--- Detailed per-batch-size breakdown ---")
    for cost in results:
        print(f"\nbatch_size={cost['batch_size']}:")
        print(f"  ANGLE circuits: {cost['num_circuits']}, "
              f"max qubits={cost['angles_qubits']}")
        print(f"    persistent (word regs): {cost['angles_persistent']}")
        print(f"    temporary (workspace):  {cost['angles_temporary']}")
        print(f"    selection bits:         {cost['selection_bits']}")
        print(f"  Toffolis per pass: {cost['angles_toffoli_per_pass']:.0f}")
        print(f"  Toffolis total (2×): {cost['angles_toffoli']:.0f}")
        print(f"    each circuit: {cost['toffoli_list']}")
        print(f"  Qubits each circuit: {cost['qubits_list']}")
        print(f"  Heuristic toffoli: {cost['heuristic_toffoli']:.0f}")
        print(f"  Heuristic qubits:  {cost['heuristic_qubits']}")
        print(f"  Persistent: {cost['persistent_qubits']}")
        print(f"  Temporary:  {cost['temporary_qubits']}")

    if args.build:
        # Actually write circuits for each batch size
        for bs in args.batch_sizes:
            out_dir = args.output_base / f"batch_{bs}"
            out_dir.mkdir(parents=True, exist_ok=True)
            words = load_angle_words(args.factorization)
            deltas = batch_deltas(words, bs)
            for i, delta in enumerate(deltas):
                circuit = build_paired_anf_circuit(
                    delta, args.brot, low_bits=args.low_bits,
                    compress_outputs=True,
                )
                circuit.to_file(out_dir / f"angle_k_{i}.kmb", format="kmb")
            import shutil
            shutil.copyfile(args.factorization, out_dir / "submission.npz")
            print(f"\nWrote {len(deltas)} circuits to {out_dir}")


if __name__ == "__main__":
    main()
