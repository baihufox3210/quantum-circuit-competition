# Loader round

This round starts from the strategy-round [public comparison archive](../strategy-round/public-comparison/submission.zip)
(Kaggle submission 60601185). It keeps that InvSqrt and DQI circuit byte for byte and replaces only the
15 DFTHCSOS angle loaders. The archive for this round is `submission.zip`,
SHA-256 `90f612547a3ef8c6303015c27e91d8d7144075fe22ce200a04ccecf661bd9614`.

**The binaries are not in Git.** The sandbox that built this round could push Git objects but not Git LFS uploads,
so the 15 `.kmb` loaders, `dfthcsos/submission.npz` and `submission.zip` are left out of this branch. The commands
below rebuild all of them byte for byte; [SHA256SUMS](SHA256SUMS) lists the expected hashes. Copies were also left
in the project's shared files under `quantum-circuit/loader-round/`. To store them here, rebuild and then run
`git add submission/loader-round/dfthcsos submission/loader-round/submission.zip` from a machine with LFS access.

## Verified results

| Task | Previous cost | New cost | Qubits | Verification |
| --- | ---: | ---: | ---: | --- |
| InvSqrt | 58,535.57 | 58,535.57 (unchanged) | 36 | 200,540,928 shots, worst error 99.874% of tolerance |
| DQI | 313,736,244,888 – 317,508,715,032 | unchanged | 889 | 102,400 shots each at the default seed (3 value errors) and seed 571 (0 value errors), no phase errors |
| DFTHCSOS | 304,200,395.29 | **277,135,897.93** | 405 | 78,016 verifier shots; 969,105 arbitrary-target XOR checks |

For DFTHCSOS the loaders drop from 4,803 to 4,090 Toffolis per pass, so `T_total` falls from 16,028 to 14,602.
`lambda_eff` (46.86249608) and `Q_total` (405) are unchanged: the factorization and its 7-bit angle words are the same
[`c45-margin.npz`](../strategy-round/dfthcsos/c45-margin.npz), and the loaders' 82 workspace qubits stay under the shared
287-qubit temporary workspace of the inner state preparation. Every loader uses exactly 128 qubits, the cap.

The combined estimate rises from **31.1152–31.2394** to **32.0967–32.2249** (range over the two DQI runs).
`estimate_score.py` computes it from the verifier reports with the sample-submission costs as references.

| Loader | Previous | New | Qubits (previous / new) |
| ---: | ---: | ---: | ---: |
| 0 | 351 | 305 | 120 / 128 |
| 1 | 346 | 305 | 120 / 128 |
| 2 | 311 | 260 | 120 / 128 |
| 3 | 303 | 253 | 120 / 128 |
| 4 | 311 | 260 | 120 / 128 |
| 5 | 346 | 305 | 120 / 128 |
| 6 | 311 | 260 | 120 / 128 |
| 7 | 346 | 305 | 120 / 128 |
| 8 | 310 | 260 | 120 / 128 |
| 9 | 303 | 253 | 120 / 128 |
| 10 | 303 | 253 | 120 / 128 |
| 11 | 346 | 305 | 120 / 128 |
| 12 | 311 | 260 | 120 / 128 |
| 13 | 303 | 253 | 120 / 128 |
| 14 | 302 | 253 | 120 / 128 |
| Total | 4,803 | 4,090 | |

## The new loader

[`cached_pair_angle_k_circuit.py`](../../verifiers/dfthcsos/example_submission/cached_pair_angle_k_circuit.py)
writes full-XOR loaders. The address splits into 4 low and 7 high bits.

- **Both monomial caches.** All 69 high monomials and all 11 low monomials are computed once (80 ANDs) and erased by
  measurement at the end. Terms that depend only on the high bits or only on the low bits then become CNOT fan-outs.
  The previous paired loader recomputed each low monomial for every pair and loaded the pure low terms with a unary
  iteration.
- **Paired products.** Each Toffoli acts on two XOR-combined controls `(a.lo + x.hi)(a'.lo + y.hi)`, whose mixed part
  covers two low features of one output direction. The output direction may be any GF(2) combination of word bits,
  applied by CNOT conjugation, so a pair of low features costs the GF(2) rank of their joint slice. The pure parts of
  each product are folded into the free fan-outs.
- **Shared outputs for the odd low feature.** With 15 low features one is left over. The last three features share
  output directions: one product in direction `c1 + c2` clears one feature of output `c1` and another of `c2`, leaving
  two features per output. That costs 1.5 products per output instead of 2.
- **Don't-care rows.** The 13 unused addresses at the last high value are chosen so that the last high monomial only
  multiplies two low monomials.
- A seeded local search chooses the low-feature basis and its pairing (seed = loader index; 2,000 steps).

The generator checks every plan classically against the table before it emits a circuit. The paired mixed-product
identity is the one in wahyurahmaniar's
[ANGLE loader write-up](https://github.com/wahyurahmaniar/Verifiable-Quantum-Circuit-Compilation/tree/b3a4ce70a669aa859218a68ee8231cabde85e36c/chemistry),
already credited for the previous loader. The code and the other steps are new. The factorization credits are in
[C45_INPUT.md](../strategy-round/dfthcsos/C45_INPUT.md). The InvSqrt and DQI circuits keep their
[InvSqrt notice](../strategy-round/invsqrt/public/NOTICE) and [DQI credits](../strategy-round/dqi/README.md).

## Rebuild and verify

Run from the data directory, as in the earlier rounds. The build takes about two minutes and reproduces the committed
files byte for byte.

```sh
export PYTHONPATH=kickmix:verifiers
export OPENBLAS_NUM_THREADS=1
../.venv/bin/python -m dfthcsos.example_submission.cached_pair_angle_k_circuit submission/strategy-round/dfthcsos/c45-margin.npz submission/loader-round/dfthcsos --brot 7 --batch-size 5 --low-bits 4 --search-steps 2000
../.venv/bin/python -m dfthcsos.verify submission/loader-round/dfthcsos --salt strategy-round
../.venv/bin/python -m dfthcsos.validate_angle_xor submission/loader-round/dfthcsos
```

Package the archive with the unchanged InvSqrt and DQI circuits from the public comparison archive.

```sh
mkdir -p /tmp/loader-round-candidates
unzip -o submission/strategy-round/public-comparison/submission.zip invsqrt.kmb dqi.kmb -d /tmp/loader-round-candidates
ln -sfn "$PWD/submission/loader-round/dfthcsos" /tmp/loader-round-candidates/dfthcsos
../.venv/bin/python submission/package_candidates.py --candidates /tmp/loader-round-candidates --output-dir submission/loader-round
(cd submission/loader-round && sha256sum -c SHA256SUMS)
```

ZIP compression can differ between zlib versions. If only the `submission.zip` line fails, compare the member files
instead.

Check the other two circuits and compute the estimate.

```sh
export PYTHONPATH=kickmix:.
../.venv/bin/python -m verifiers.invsqrt.verify_submission_invsqrt /tmp/loader-round-candidates/invsqrt.kmb --batch-size 4088 --max-workers 2
../.venv/bin/python -m verifiers.dqi.verify_submission_dqi /tmp/loader-round-candidates/dqi.kmb --max-workers 2
../.venv/bin/python -m verifiers.dqi.verify_submission_dqi /tmp/loader-round-candidates/dqi.kmb --seed 571 --max-workers 4
../.venv/bin/python submission/loader-round/estimate_score.py --invsqrt submission/loader-round/verify-invsqrt.json --dqi submission/loader-round/verify-dqi-default.json submission/loader-round/verify-dqi-seed571.json --dfthcsos submission/loader-round/verify-final.json
```

The JSON files in this folder are the verifier outputs. The chemistry family also passed with the empty salt and
the salt `loader-round-check` at the same cost, and a second XOR check with 64 random target patterns per address
(1,846,785 checks).

**Environment note.** The sandbox that produced these numbers had no access to PyPI, so SciPy was missing. The
chemistry verifier only uses `scipy.optimize.linear_sum_assignment`, which was replaced by an exact Hungarian
algorithm on the import path. The unchanged baseline family reproduced its recorded cost, 304,200,395.29378587,
to every digit with it. Rerunning the commands above with the real SciPy is recommended.

## What did not help

- **Three low address bits.** Splitting 3 low / 8 high bits would need about 3.5 products per output instead of 7.5,
  but all 144 high monomials would have to be live at once, while the 128-qubit cap leaves 82 workspace qubits.
  Splitting the high cache into two live halves doubles the products and loses to the 4 / 7 split.
- **Five or more low bits.** Fewer cached high monomials, but 31 low features per output cost far more.
- **Other batch sizes.** J = 6 leaves only 75 workspace qubits, too few for the 80-wire caches. J = 4 lowers
  `Q_total` by 1.7% but adds four loaders and their caches, about 4% more Toffolis.
- **Local search beyond the shared-output step.** Further seeds and longer searches did not lower any loader. In
  this slice-by-slice model, 7.5 products per output direction is the floor. Going lower needs a real GF(2) tensor
  decomposition of each loader's mixed table.
- **InvSqrt rotation budget.** The 33 rotations cost about 239 of the 1,626 Toffoli equivalents. Even with zero
  arithmetic error, the tolerance at the largest `x` allows only about 3.8 more bits of rotation error, worth at
  most about 1.1% of the InvSqrt cost. This circuit was left unchanged.
- **DQI.** The QV2 m4 generator is a stack of pinned patches with many interacting flags, and the earlier cutoff
  experiments raised the gate count. No DQI change was made.
