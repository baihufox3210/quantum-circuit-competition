#!/bin/sh
# Run from data/. Pass a saved schedule and a new scratch directory.
set -eu
schedule=${1:?supply the schedule JSON}
work=${2:?supply a new scratch directory}
mkdir "$work"
export PYTHONPATH=kickmix:.
qvcc_python() {
    "$HOME/.local/bin/qvcc-run" ../.venv/bin/python -B "$@"
}
qvcc_python submission/strategy-round/dfthcsos/minimize_fixed_lcu.py \
    submission/strategy-round/dfthcsos/c45-margin.npz "$work/refit.npz"
qvcc_python -m verifiers.dfthcsos.example_submission.sliding_angle_k_circuit \
    "$work/refit.npz" "$work/dfthcsos" --schedule "$schedule" --preserve-depth --workers 3 \
    --public-zero submission/hybrid-round/dfthcsos/angle_k_0.kmb
qvcc_python submission/target40-sliding/package.py "$work/dfthcsos" "$work/bundle"
cp -r submission/target40-sliding/licenses "$work/bundle/"
