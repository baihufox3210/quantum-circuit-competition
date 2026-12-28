"""Short InvSqrt boundary screening with official verifier semantics.

Chosen `x` values are simulated through `km.Simulator`, then judged with the
official formulas: exact `reference_values` targets and tolerances in 2^-64
turns, `_dyadic_half_turns_to_units` for the tracked phase, the same tolerance
leftover rule for rotation synthesis (`rotation_t_count`), and the tracked cost
`Q * (toffoli_like + (t_like + n_rot * rotation_t_count(eps)) / 4)`.

This is a short screen. Passing it does not establish correctness for every
`x` in `[1, max_x]`. Repeated shots sample measurement branches but do not
reproduce the full verifier. The cost estimate describes the sampled, padded
batch; it is neither an upper nor a lower bound on the full score.

Points screened (plan P3: x=957, piecewise boundaries, exponent switches):
    k                exponent change words 2^k and 2^k +/- 1
    parity           mantissa alignment at 2^(2k+1) and neighbours
    interval-start   delta = 0 of each address row (delta is the low
                     MANTISSA_BITS - INTERVAL_BITS fraction bits), 1, and end
    max_x            max_x and its neighbours

Usage (from the data/ directory):
    ~/.local/bin/qvcc-run env PYTHONPATH=kickmix:. ../.venv/bin/python \\
      -m submission.target40.invsqrt.screen_boundary submission/strategy-round/invsqrt/public/invsqrt.kmb \\
      --max-workers 2 --out ../.qvcc-scratch/boundary.json
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import kickmix as km
import numpy as np

from verifiers.invsqrt import verify_submission_invsqrt as rules

SPEC = rules.ProblemSpecInvSqrt.for_n_p(10)
EXPONENT_BITS = 10  # Binary shift register width used by the phase circuits.
MANTISSA_BITS = SPEC.width - 1
INTERVAL_BITS = 8  # phase_split_quadratic_circuit row width.


def boundary_xs(interval_bits: int = INTERVAL_BITS) -> dict[str, np.ndarray]:
    """Named boundary points, each as a sorted uint64 array of distinct `x`."""
    stride = 1 << (MANTISSA_BITS - interval_bits)
    row_end = stride - 1  # Last delta of a row: the low fraction bits.
    groups = {'x957': np.array([957], dtype=np.uint64)}
    exponent, parity, interval = [], [], []
    for k in range(SPEC.width):
        for word in (1 << k, 2**k - 1, 2**k + 1):
            if 0 < word <= SPEC.max_x:
                exponent.append(word)
        # Normalization: the low 2^(k+1) bits vanish when the leading-zero pair
        # count is k, so the radix-4 scale changes at 2^(2k) and 1.5 * 2^(2k).
        rows = [1 << (2 * k)] + ([3 * (1 << (2 * k - 1))] if k else [])
        for row in rows:
            interval += [row + d for d in (0, 1, stride, row_end, row_end + 1)]
            interval += [row - 1]
        if 2 * k + 1 < SPEC.width:
            half = 1 << (2 * k + 1)
            parity += [half + d for d in (-1, 0, 1, 2)]
    groups['exponent_switch'] = np.array(exponent, np.uint64)
    groups['parity_switch'] = np.array(parity, np.uint64)
    groups['interval_start'] = np.array(interval, np.uint64)
    groups['max_x'] = np.array([SPEC.max_x - d for d in range(4)], np.uint64)
    out = {}
    for name, xs in groups.items():
        xs = np.unique(xs[(xs >= 1) & (xs <= SPEC.max_x)])
        if len(xs):
            out[name] = xs
    return out


def evaluate(circuit: km.Circuit, spec: rules.ProblemSpecInvSqrt, xs: np.ndarray, *, shots: int,
             batch_size: int, seed: int) -> dict:
    """Simulate `shots` repeats of each `x` and apply the official pass/cost rules."""
    if shots <= 0 or batch_size <= 0:
        raise ValueError('shots and batch_size must be positive')
    if len(xs) > batch_size:
        raise ValueError(f'{len(xs)} points exceed batch_size={batch_size}')
    x_reg, scratch = rules.validate_registers(circuit, spec)
    target, tol = rules.reference_values(spec, xs)
    padding = batch_size - len(xs)
    index = np.r_[np.arange(len(xs)), np.zeros(padding, dtype=int)]  # Pad with x[0].
    batch_value = np.where(index < len(xs), xs[index], xs[0]).astype(np.uint64)
    # Padding repeats x[0], so only the first len(xs) lanes say anything about
    # the margin. Report the true minimum over real lanes in units of 2^-64 turns.
    margin_units = 1 << 64
    sim = km.Simulator(batch_size=batch_size, debug_print=False, counting_operations=True, seed=seed)
    worst_ratio, worst_x = -1.0, None
    for _ in range(shots):
        sim.clear_for_shot()
        sim.write_across_shots(x_reg, rules.to_bits(batch_value, spec.width))
        sim.do(circuit)
        if not np.array_equal(rules.from_bits(sim.read_across_shots(x_reg)), batch_value):
            raise AssertionError('x was not restored.')
        if len(scratch) and sim.read_across_shots(scratch).any():
            raise AssertionError('Scratch did not return to |0>.')
        theta = np.fromiter((rules._dyadic_half_turns_to_units(sim.read_shot_phase(i))
                             for i in range(batch_size)), dtype=np.uint64, count=batch_size)
        error = (theta - target[index]).view(np.int64)
        used = np.abs(error).view(np.uint64)
        allowed = tol[index]
        if (used > allowed).any():
            bad = int(np.flatnonzero(used > allowed)[0])
            raise AssertionError(f'x={int(batch_value[bad])}: phase error {error[bad] / 2**64:.3e} '
                                 f'turns exceeds tolerance {allowed[bad] / 2**64:.3e}.')
        ratio = np.divide(used, allowed, out=np.zeros(batch_size), where=allowed > 0)
        top = float(ratio.max())
        if top > worst_ratio:
            worst_ratio, worst_x = top, int(batch_value[int(np.argmax(ratio))])
        margin_units = min(margin_units, int((allowed - used)[:len(xs)].min()))
    stats = sim.operation_statistics()
    shots_run = shots * batch_size
    toffoli_count = stats.num_toffoli_like / shots_run
    t_base = stats.num_t_like / shots_run
    n_rot = stats.num_z_pow(min_clifford_hierarchy_level=4) / shots_run
    eps = math.pi * margin_units / 2**64 / n_rot if n_rot else None
    if eps is not None and eps <= 0:
        raise AssertionError('No tolerance left for rotation synthesis error.')
    equivalent = toffoli_count + (t_base + (n_rot * rules.rotation_t_count(eps) if eps is not None else 0)) / rules.T_PER_TOFFOLI
    return {
        'status': 'PASS', 'points': len(xs), 'shots_per_x': shots, 'shots': shots * len(xs),
        'batch_size': batch_size,
        'num_qubits': circuit.num_qubits, 'toffoli_count': toffoli_count, 't_count': t_base,
        'rotation_count': n_rot, 'rotation_eps': eps, 'toffoli_equivalent': equivalent,
        'sample_cost_estimate': circuit.num_qubits * equivalent,
        'min_margin_turns': margin_units / 2**64,
        'worst_error_over_tolerance': worst_ratio, 'worst_x': worst_x,
    }


def screen(path: Path, *, max_workers: int, shots: int, batch_size: int, seed: int) -> dict:
    if not 1 <= max_workers <= 2:
        raise ValueError('max_workers must be 1 or 2 on this workstation')
    circuit = km.Circuit.from_file(str(path), format='auto')
    groups = list(boundary_xs().items())

    def run(task: tuple[int, str, np.ndarray]) -> dict:
        index, name, xs = task
        try:
            return {'group': name, **evaluate(circuit, SPEC, xs, shots=shots,
                                              batch_size=batch_size, seed=seed + index)}
        except AssertionError as ex:
            return {'group': name, 'status': 'FAIL', 'points': len(xs), 'error': str(ex)}

    results = rules._run_parallel(run, [(i, name, xs) for i, (name, xs) in enumerate(groups)], max_workers)
    failed = [r for r in results if r['status'] != 'PASS']
    return {'file': str(path), 'circuit_sha256': rules._circuit_sha256(circuit),
            'interval_bits': INTERVAL_BITS, 'status': 'FAIL' if failed else 'PASS',
            'groups': {r.pop('group'): r for r in results}}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('circuit', type=Path)
    parser.add_argument('--max-workers', type=int, default=2)
    parser.add_argument('--shots', type=int, default=1, help='Repeats per x (default 1).')
    parser.add_argument('--batch-size', type=int, default=256,
                        help='Shots per simulation call; must cover the largest group (default 256).')
    parser.add_argument('--seed', type=int, default=0, help='Per-group seeds are seed + group index.')
    parser.add_argument('--out', type=Path, default=None)
    args = parser.parse_args()
    try:
        summary = screen(args.circuit, max_workers=args.max_workers, shots=args.shots,
                         batch_size=args.batch_size, seed=args.seed)
    except (AssertionError, ValueError, RuntimeError, OSError) as ex:
        print(json.dumps({'status': 'ERROR', 'error': str(ex)}, indent=2))
        sys.exit(1)
    text = json.dumps(summary, indent=2)
    if args.out:
        args.out.write_text(text + '\n')
    print(text)
    if summary['status'] != 'PASS':
        sys.exit(1)


if __name__ == '__main__':
    main()
