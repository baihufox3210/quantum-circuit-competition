"""Run bounded local schedule trials and retain verified improvements."""

import argparse
import ctypes
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic

from verifiers.dfthcsos.example_submission.angle_k_reference_circuit import (
    batch_deltas,
    load_angle_words,
)
from verifiers.dfthcsos.example_submission.sliding_angle_k_circuit import bits, generate
from verifiers.dfthcsos.prove_angle_xor import prove_slot


def first_controls(library, limit, recorded, workers=1):
    find = ctypes.CDLL(str(library.resolve())).findx
    find.argtypes = [ctypes.c_int, ctypes.c_char_p, ctypes.c_uint64, ctypes.c_uint]
    find.restype = ctypes.c_uint64

    def search(matrix, rng):
        n = len(matrix)
        if n >= 61:
            return rng.getrandbits(n - 1) << 1
        coordinates = sorted(
            {i for row in matrix for value in row for i in bits(value)}
        )
        encoded = b"".join(
            sum(((value >> i) & 1) << j for j, i in enumerate(coordinates)).to_bytes(
                16, "little"
            )
            for row in matrix
            for value in row
        )
        seed = rng.getrandbits(64)
        if workers == 1:
            control = find(n, encoded, seed, limit)
        else:
            # One RNG draw per attempted first control keeps schedule replay
            # identical. Worker order breaks ties reproducibly.
            seeds = [
                (seed + i * 0x9E3779B97F4A7C15) % (1 << 64) for i in range(workers)
            ]
            with ThreadPoolExecutor(max_workers=workers) as pool:
                values = pool.map(lambda s: find(n, encoded, s, limit), seeds)
                control = next((v for v in values if v), 0)
        if not control:
            raise RuntimeError("native control search exhausted")
        recorded.append(control)
        return control

    return search


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("factorization", type=Path)
    parser.add_argument("solver", type=Path)
    parser.add_argument("schedule", type=Path)
    parser.add_argument("--slots", type=int, nargs="+", default=[1, 5, 7, 11])
    parser.add_argument("--initial-dimension", type=int, choices=(85, 87), default=87)
    parser.add_argument("--early", type=int, default=42)
    parser.add_argument("--core", type=int, default=6)
    parser.add_argument("--seed", type=int, default=11000)
    parser.add_argument("--trials", type=int, default=1)
    parser.add_argument("--workers", type=int, choices=(1, 2, 3), default=1)
    parser.add_argument("--control-limit", type=int, default=10_000_000)
    args = parser.parse_args()
    if not 1 <= args.control_limit <= 2**31 - 1 or args.trials < 1:
        parser.error("control limit and trial count must be positive")
    if not set(args.slots) <= {1, 5, 7, 11}:
        parser.error("this scan targets the four rank-30 delta slots")
    if (
        args.early % 2
        or args.core % 2
        or not 4 <= args.core <= 12
        or not 24 <= args.early <= 44
    ):
        parser.error("expected even early/core counts in 24..44 and 4..12")
    words = load_angle_words(args.factorization)
    deltas = batch_deltas(words, 5)
    digest = hashlib.sha256(words.astype("<i8").tobytes()).hexdigest()
    saved = {"angle_words_sha256": digest, "slots": {}}
    if args.schedule.exists():
        saved = json.loads(args.schedule.read_text())
        if saved["angle_words_sha256"] != digest:
            parser.error("saved schedule uses a different angle table")
    for slot in args.slots:
        old = saved["slots"].get(str(slot), {})
        best = old.get("toffoli", 254)
        for seed in range(args.seed, args.seed + args.trials):
            start = monotonic()
            recorded = []
            try:
                circuit = generate(
                    deltas[slot],
                    e=args.early,
                    k=args.core,
                    seedval=seed,
                    initial_dim=args.initial_dimension,
                    search_control=first_controls(
                        args.solver, args.control_limit, recorded, args.workers
                    ),
                )
                count = circuit.operation_statistics().num_toffoli_like
                if count < best and circuit.num_qubits <= 128:
                    prove_slot(circuit, deltas[slot])
                    best = count
                    saved["slots"][str(slot)] = {
                        "early_count": args.early,
                        "initial_dimension": args.initial_dimension,
                        "core_count": args.core,
                        "seed": seed,
                        "first_controls": recorded,
                        "toffoli": count,
                    }
                    temporary = args.schedule.with_suffix(".tmp")
                    temporary.write_text(
                        json.dumps(saved, separators=(",", ":")) + "\n"
                    )
                    temporary.replace(args.schedule)
                print(slot, seed, count, round(monotonic() - start, 2), flush=True)
            except (ValueError, RuntimeError) as error:
                print(slot, seed, str(error), round(monotonic() - start, 2), flush=True)


if __name__ == "__main__":
    main()
