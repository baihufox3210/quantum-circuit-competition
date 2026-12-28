"""Rebuild the pinned QV2 m4 DQI generator and vary its reciprocal-carry cutoff."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

PINNED_CHECKOUT = "bea7741062990884cca83106f4b3bff8be2d9554"
FROZEN_ENTRY = Path(
    "repo/runs/20261119T035200Z-dqi-split-finish/jet_terminal17_kit/frozen_entry.py"
)


def verify_sources(checkout: Path, source: Path) -> None:
    revision = subprocess.check_output(["git", "-C", checkout, "rev-parse", "HEAD"], text=True)
    if revision.strip() != PINNED_CHECKOUT:
        raise SystemExit(f"Expected source commit {PINNED_CHECKOUT}.")
    manifest = json.loads((source / "MANIFEST.json").read_text())
    for relative, expected in manifest["files"].items():
        if hashlib.sha256((source / relative).read_bytes()).hexdigest() != expected:
            raise SystemExit(f"Source hash mismatch for {relative}.")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream", required=True, type=Path)
    parser.add_argument("--official", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--cpu", default="0")
    parser.add_argument("--cut", type=int, choices=(14, 15, 16), default=15)
    args = parser.parse_args()
    source = args.upstream / "src/dqi/qv2_m4"
    verify_sources(args.upstream, source)
    with tempfile.TemporaryDirectory(prefix="qv2-dqi-cutoff-") as temp:
        kit = Path(temp) / "kit"
        shutil.copytree(source / "kit", kit)
        if args.cut != 15:
            entry = kit / FROZEN_ENTRY
            original = entry.read_text()
            if original.count("--cut 15 ") != 1:
                raise SystemExit("Expected one reciprocal-carry cutoff in the frozen entry.")
            entry.write_text(original.replace("--cut 15 ", f"--cut {args.cut} "))
        result = subprocess.run([
            sys.executable, kit / "rebuild.py", "--official", args.official,
            "--python", sys.executable, "--out", args.out, "--cpu", args.cpu,
        ])
    record = json.loads((args.out / "rebuild.json").read_text())
    record["source_commit"] = PINNED_CHECKOUT
    record["reciprocal_carry_cutoff"] = args.cut
    (args.out / "rebuild.json").write_text(json.dumps(record, indent=2) + "\n")
    if record["exit_code"] != 0 or not record.get("dqi_sha256"):
        raise SystemExit(result.returncode or 1)
    if args.cut == 15 and not record["match"]:
        raise SystemExit("Pinned production cutoff did not reproduce the upstream hash.")
    print(json.dumps({"cut": args.cut, "sha256": record["dqi_sha256"]}))


if __name__ == "__main__":
    main()
