#!/bin/sh
# Run from data/. Pass a new work directory to keep previous results intact.
set -eu
work=${1:?supply a new scratch directory}
mkdir "$work"
export PYTHONPATH=kickmix:.
qvcc_python() {
    "$HOME/.local/bin/qvcc-run" ../.venv/bin/python -B "$@"
}
qvcc_python submission/strategy-round/dfthcsos/minimize_fixed_lcu.py \
    submission/strategy-round/dfthcsos/c45-margin.npz "$work/refit.npz"
qvcc_python -m verifiers.dfthcsos.example_submission.sliding_angle_k_circuit \
    "$work/refit.npz" "$work/dfthcsos" \
    --public-zero submission/hybrid-round/dfthcsos/angle_k_0.kmb
qvcc_python submission/target40-sliding/package.py "$work/dfthcsos" "$work/bundle"
cmp submission/target40-sliding/manifest.json "$work/bundle/manifest.json"
cmp submission/target40-sliding/submission.zip "$work/bundle/submission.zip"
