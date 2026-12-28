# InvSqrt Sequential QROM Circuit

The sequential QROM design replaces parallel coefficient and correction registers with a shared accumulator and slope register. The initial design targeted 36–50 qubits by dropping the quadratic term. The circuit's live arithmetic registers exceed that target, so use measured resource counts when comparing it with the public candidate.

## Design

The default quadratic mode uses a single phase for `c0 - delta * (c1 - delta * c2)`. The accumulator temporarily holds `c2` while the circuit updates the slope. The circuit then clears `c2`, loads `c0` into the accumulator, and subtracts the correction in place. It uses no separate correction register.

### Architecture

1. Normalize `x` by a power of four and align the leading mantissa bit.
2. Select the coefficient row by the top mantissa fraction bits and exponent parity.
3. Compute the corrected slope in quadratic mode, then load the constant into the accumulator.
4. Subtract the column-truncated product of the slope and offset from the accumulator.
5. Apply one shifted phase and uncompute the registers to restore `x` and clear scratch.

### Precision compensation

`--linear-only` drops the curvature coefficient. Its table uses 2,048 intervals per parity, compared with 256 intervals per parity in the default quadratic mode. The linear table uses secant slopes and centers each constant over the full interval after truncating the product.

The quadratic table uses the existing quadratic interpolants. The coefficient widths are derived from the fitted integers. The highest address bit is the exponent parity. It selects the extra `1/sqrt(2)` factor for mantissas that originally occupied the upper half of the radix-4 range.

## Usage

Run these commands from the `data/` directory. Add `--linear-only` to select the linear table and `--measured-normalization` to use measurement-based uncomputation of the exponent shift.

```sh
mkdir -p ../.qvcc-scratch/invsqrt-sequential
~/.local/bin/qvcc-run env PYTHONPATH=kickmix:. ../.venv/bin/python \
  -m verifiers.invsqrt.sequential_qrom_circuit \
  ../.qvcc-scratch/invsqrt-sequential/circuit.kmb
```

## Verification

```sh
~/.local/bin/qvcc-run env PYTHONPATH=kickmix:. ../.venv/bin/python \
  -m verifiers.invsqrt.verify_submission_invsqrt \
  ../.qvcc-scratch/invsqrt-sequential/circuit.kmb --max-workers 2
```

The default verifier uses a 22-bit input register and checks 64 shots per input across 3,133,452 inputs.

The submission comparison uses the public 36-qubit circuit with verified cost 58,535.568. Its artifact, license, and verifier receipt are in `submission/strategy-round/invsqrt/public/`.

## File structure

- `verifiers/invsqrt/sequential_qrom_circuit.py` is the circuit entry point shown above.
- `submission/target40/invsqrt/sequential_qrom_circuit.py` contains the earlier linear prototype.
