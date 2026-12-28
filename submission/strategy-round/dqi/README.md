# DQI strategy round

The QV2 m4 source implements bounded-distance Reed–Solomon correction as an in-place continued fraction on public quadratic places. It stores the working coefficients in the syndrome bank, combines phase contributions during the scan, and uncomputes the syndrome bank afterwards. This reduces width from the existing divsteps candidate’s 1,811 qubits to 889. The decoder is approximate and every comparison uses the competition’s repetition factor.

The implementation is Matt Liston’s QV2 m4 compiler, building on Syed Asad Ali’s v12 decoder and the work named in the full [credits](CREDITS.md) and [notice](NOTICE). The Apache 2.0 source and nested licenses are at the pinned [Acceleratorer repository commit](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/tree/bea7741062990884cca83106f4b3bff8be2d9554/src/dqi/qv2_m4). The original [generator dataset](https://www.kaggle.com/datasets/mliston/vqcc-milestone-generators-32-30740) contains the attribution and build inputs.

The reciprocal-carry cutoff is the only local generator change in the two parameter experiments. The wrapper checks every file in the upstream manifest before copying the kit into a temporary directory, changes the cutoff in the working copy, and invokes the compiler with its bubblewrap isolation.

```sh
git clone https://github.com/Acceleratorer/quantum-circuit-compilation-clean.git /tmp/strategy-dqi-accel
git -C /tmp/strategy-dqi-accel checkout --detach bea7741062990884cca83106f4b3bff8be2d9554
../.venv/bin/python submission/strategy-round/dqi/rebuild_qv2.py \
  --upstream /tmp/strategy-dqi-accel --official "$PWD" \
  --out "$PWD/submission/strategy-round/dqi/rebuilt-m4" --cut 15
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dqi.verify_submission_dqi \
  submission/strategy-round/dqi/rebuilt-m4/build/dqi.kmb --max-workers 3
```

The upstream-cutoff output is pinned to SHA-256 `3c03fa53dd86be8e2ea3caa5d37597d371bc49426605a57a6ae8d31adc3c2ef3`. The official verifier and SDK are read from the competition’s data directory.

| Decoder | Qubits | Mean Toffolis | DQI cost |
| --- | ---: | ---: | ---: |
| Prior MIT divsteps | 1,811 | 966,683.94 | 3,867,482,606,407.43 |
| QV2 m4 source rebuild | 889 | 333,238.01 | 317,508,715,032.39 |
| Published M15 compiled benchmark | 900 | 315,701.10 | 304,626,614,249.26 |

The QV2 m4 default run passed 102,400 shots with three value errors and zero phase errors. The cost is 12.18 times smaller than the recorded MIT divsteps cost. The public M15 reproduction uses a pinned compiled file because its generator bundle is missing modules. [M15 verification and generator dependency record](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/bea7741062990884cca83106f4b3bff8be2d9554/experiments/exp-f182/README.md)
