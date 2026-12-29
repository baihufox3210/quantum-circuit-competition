"""Package a proven chemistry family with SHA-pinned Shared-v2 components."""

import argparse
import hashlib
import json
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from verifiers.dfthcsos.prove_angle_xor import prove_angle_xor
from verifiers.dfthcsos.validate_angle_xor import validate_angle_xor
from verifiers.dfthcsos.verify import verify

BASE = Path(__file__).resolve().parent.parent / "target40-shared-v2"
REFERENCE = (2076774.233715282, 24439463583672.93, 3355599588.3155375)


def digest(stream):
    with stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n")


def package(folder, out):
    baseline = json.loads((BASE / "manifest.json").read_text())
    archive = BASE / "submission1.zip"
    if digest(archive.open("rb")) != baseline["sha256"]:
        raise ValueError("Check the Shared-v2 LFS archive")
    proof = prove_angle_xor(folder)
    xor = validate_angle_xor(folder)
    chem = verify(folder, salt="chemistry-v3")
    if (
        chem["status"] != "PASS"
        or chem["verified_shots"] != 78016
        or chem["submission_sha256"] != proof["submission_sha256"]
        or xor["verified_shots"] != 969105
    ):
        raise ValueError("Chemistry verification incomplete")
    reports = {"chemistry": chem, "proof": proof, "xor": xor}
    for key, file, shots in [
        ("invsqrt", "invsqrt.kmb", 200540928),
        ("dqi-qv2-default", "dqi.kmb", 102400),
        ("dqi-qv2-seed571", "dqi.kmb", 102400),
    ]:
        r = json.loads((BASE / "verify" / f"{key}.json").read_text())
        if (
            r["status"] != "PASS"
            or r["verified_shots"] != shots
            or r["circuit_sha256"] != baseline["members"][file]
        ):
            raise ValueError(f"Bad receipt for {key}")
        reports[key] = r
    scores = {}
    for seed in ("default", "seed571"):
        scores[seed] = (
            REFERENCE[0]
            / reports["invsqrt"]["score"]
            * REFERENCE[1]
            / reports["dqi-qv2-" + seed]["score"]
            * REFERENCE[2]
            / chem["score"]
        ) ** (1 / 3)
        if scores[seed] <= baseline["estimated_scores"][seed]:
            raise ValueError("No improvement over Shared-v2")
    files = {
        f"dfthcsos/angle_k_{i}.kmb": folder / f"angle_k_{i}.kmb" for i in range(15)
    }
    files["dfthcsos/submission.npz"] = folder / "submission.npz"
    hashes = {name: baseline["members"][name] for name in ("invsqrt.kmb", "dqi.kmb")}
    hashes.update({name: digest(p.open("rb")) for name, p in files.items()})
    out.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=out) as tmp:
        z = Path(tmp) / "submission.zip"
        with ZipFile(archive) as src, ZipFile(z, "w") as dest:
            for name in hashes:
                info = ZipInfo(name)
                info.compress_type = ZIP_DEFLATED
                with (
                    files[name].open("rb") if name in files else src.open(name) as f,
                    dest.open(info, "w") as w,
                ):
                    shutil.copyfileobj(f, w, 1024 * 1024)
        with ZipFile(z) as check:
            if check.namelist() != list(hashes) or any(
                digest(check.open(name)) != h for name, h in hashes.items()
            ):
                raise ValueError("Submission member mismatch")
        result = {
            "estimated_scores": scores,
            "sha256": digest(z.open("rb")),
            "members": hashes,
            "dfthcsos_submission_sha256": proof["submission_sha256"],
        }
        (out / "verify").mkdir(exist_ok=True)
        for key, r in reports.items():
            write_json(out / "verify" / (key + ".json"), r)
        write_json(out / "manifest.json", result)
        z.replace(out / z.name)
        print(
            chem["resources"]["angles_toffoli_per_pass"],
            chem["score"],
            scores,
            result["sha256"],
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chemistry", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    package(args.chemistry, args.output)
