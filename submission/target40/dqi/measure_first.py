"""Bounded-memory KMX screen for the public measure-first identity.

Identity credited to Kirill Tymchishin and Md. Hamid Hosen, documented by
James Barlow's Apache-2.0 vqcc-tools (scripts/qhdl_measure_first.py).
"""
import argparse
import json
from pathlib import Path


def scan(path: Path) -> tuple[dict[int, tuple[list[tuple[int, str]], str]], int]:
    writes: dict[str, list[tuple[int, str]]] = {}
    plan = {}
    toffolis = 0
    depth = 0
    with path.open() as source:
        for index, line in enumerate(source):
            op, _, operands = line.partition(" ")
            if op.startswith(("INFO_TAG", "APPEND_TO_REGISTER", "REGISTER", "BIT_", "NEG")):
                continue
            if op.startswith("PUSH_CONDITION"):
                depth += 1
                continue
            if op.startswith("POP_CONDITION"):
                depth -= 1
                continue
            args = operands.split()
            if not depth and "if" not in args:
                if op in ("X", "CX", "CCX"):
                    for control in args[:-1]:
                        writes.pop(control, None)
                    writes.setdefault(args[-1], []).append((index, op))
                    continue
                if op == "HMR":
                    word, bit = args
                    run = writes.pop(word, ())
                    count = sum(gate == "CCX" for _, gate in run)
                    if count:
                        plan[index] = (run, bit)
                        toffolis += count
                    continue
            for operand in args:
                if operand.startswith("q"):
                    writes.pop(operand, None)
    if depth:
        raise ValueError("Unbalanced classical condition blocks.")
    return plan, toffolis


def rewrite(src: Path, dst: Path, runs, first_fresh_bit: int) -> None:
    writes = {}
    ends = {}
    for offset, (end, (run, original_bit)) in enumerate(runs.items()):
        scratch = f"b{first_fresh_bit + offset}"
        ends[end] = (original_bit, scratch)
        for i, (index, op) in enumerate(run):
            writes[index] = (i == 0, op, scratch)
    with src.open() as source, dst.open("x") as target:
        for index, line in enumerate(source):
            if index in writes:
                first, op, scratch = writes[index]
                args = line.split()[1:]
                if first:
                    target.write(f"HMR {args[-1]} {scratch}\n")
                phase = {"CCX": "CZ", "CX": "Z", "X": "NEG"}[op]
                target.write(" ".join([phase, *args[:-1], "if", scratch]) + "\n")
            elif index in ends:
                original, scratch = ends[index]
                target.write(f"BIT_STORE0 {original}\nBIT_INVERT {original} if {scratch}\n")
            else:
                target.write(line)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--first-fresh-bit", type=int)
    args = parser.parse_args()
    if args.out and args.first_fresh_bit is None:
        parser.error("--out requires --first-fresh-bit from the source circuit's num_bits")
    runs, toffolis = scan(args.source)
    print(json.dumps({"runs": len(runs), "unconditional_toffolis_removed": toffolis}), flush=True)
    if runs and args.out:
        rewrite(args.source, args.out, runs, args.first_fresh_bit)


if __name__ == "__main__":
    main()
