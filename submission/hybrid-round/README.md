# Hybrid round

This round keeps the loader-round family and swaps in one public loader that is cheaper and still satisfies the
full XOR contract in [SCORING_README](../../verifiers/dfthcsos/SCORING_README.md):
`ANGLE_k: |a>|z> -> |a>|z XOR delta[k, a]>` for every target `z`, not only for the streamed one.

**The binaries are not in Git**, for the same reason as in the [loader round](../loader-round/README.md): this sandbox
cannot upload Git LFS objects. [SHA256SUMS](SHA256SUMS) lists every file, and copies were left in the project's
shared files under `quantum-circuit/hybrid-round/`.

## Verified results

| Task | Loader round | Hybrid round | Qubits | Verification |
| --- | ---: | ---: | ---: | --- |
| InvSqrt | 58,535.57 | unchanged | 36 | as in the loader round |
| DQI | 313,736,244,888 – 317,508,715,032 | unchanged | 889 | as in the loader round |
| DFTHCSOS | 277,135,897.93 | **274,782,463.38** | 405 | 78,016 verifier shots; 969,105 arbitrary-target XOR checks |

Loaders fall from 4,090 to 4,028 Toffolis per pass, so `T_total` falls from 14,602 to 14,478. `lambda_eff` and
`Q_total` are unchanged. The combined estimate rises from 32.0967–32.2249 to **32.1881–32.3166**.

## What changed

Only `angle_k_0.kmb`. Loader 0 now comes from the public chemistry family `f705b0f6df67` (243 Toffolis, 128 qubits,
SHA-256 `9c835fd678aecd02b4055638922da1ac2ddd64024981ee3af6bb75d8c0ca459a`), published under Apache-2.0 in
すて's notebook [How to Hit 33.98432 Verified](https://www.kaggle.com/code/dosssi4nzk/how-to-hit-33-98432-verified-quantum-portfolio)
(version 11) and archived unchanged in
[manwithacat/vqcc-apache-public-circuits](https://www.kaggle.com/datasets/manwithacat/vqcc-apache-public-circuits).
Its loader lineage, as that archive records it: Kirill Tymchishin (exact gauge and 5-word QROM), the ThemBones /
Danish Ali table lineage, Moran Zavdi and others for the loaders, with later edits by Borrun, Kaliden Aiarys,
Kydyrbek Kozykorpesh and youich wada. The file is used unchanged; see [NOTICE](NOTICE).

Loaders 1–14 stay as built by
[`cached_pair_angle_k_circuit.py`](../../verifiers/dfthcsos/example_submission/cached_pair_angle_k_circuit.py).

### Why only loader 0

Every public family screened here (eight bundles, 120 loaders) was tested loader by loader against the full XOR
contract with random target patterns. Only loader 0 passes in all of them. Loaders 1–14 of the public frontier read
the previous batch, which is already in the word register during sequential streaming, as extra input: they return
the right words when the register holds `batch[k-1]`, and wrong ones for any other target. The Kaggle grader only
checks sequential streaming, so they score there, but they do not implement the documented `ANGLE_k` oracle.
For loader 0 the streamed target is zero and the public loader does not read the register, so it is a genuine XOR
loader. It needs 243 Toffolis where the cached-pair loader needs 305.

## Rebuild and verify

Run from the data directory, as in the earlier rounds.

```sh
export PYTHONPATH=kickmix:verifiers
export OPENBLAS_NUM_THREADS=1
../.venv/bin/python -m dfthcsos.example_submission.cached_pair_angle_k_circuit submission/strategy-round/dfthcsos/c45-margin.npz submission/hybrid-round/dfthcsos --brot 7 --batch-size 5 --low-bits 4 --search-steps 2000
cp /path/to/f705b0f6df67/angle_k_0.kmb submission/hybrid-round/dfthcsos/angle_k_0.kmb
(cd submission/hybrid-round && sha256sum -c SHA256SUMS --ignore-missing)
../.venv/bin/python -m dfthcsos.verify submission/hybrid-round/dfthcsos --salt strategy-round
../.venv/bin/python -m dfthcsos.validate_angle_xor submission/hybrid-round/dfthcsos
```

`/path/to/f705b0f6df67/angle_k_0.kmb` is the loader 0 file from the public bundle above (for example
`circuits/chemistry/f705b0f6df67/angle_k_0.kmb` in the archive dataset); `sha256sum -c` checks it.

Package and estimate as in the loader round, with `submission/hybrid-round` in place of `submission/loader-round`.

```sh
mkdir -p /tmp/hybrid-round-candidates
unzip -o submission/strategy-round/public-comparison/submission.zip invsqrt.kmb dqi.kmb -d /tmp/hybrid-round-candidates
ln -sfn "$PWD/submission/hybrid-round/dfthcsos" /tmp/hybrid-round-candidates/dfthcsos
../.venv/bin/python submission/package_candidates.py --candidates /tmp/hybrid-round-candidates --output-dir submission/hybrid-round
../.venv/bin/python submission/loader-round/estimate_score.py --invsqrt submission/loader-round/verify-invsqrt.json --dqi submission/loader-round/verify-dqi-default.json submission/loader-round/verify-dqi-seed571.json --dfthcsos submission/hybrid-round/verify-chem.json
```

The environment note of the loader round applies (SciPy replaced by an exact Hungarian solver on the import path).
