"""Assemble a local portfolio from existing artifacts and full verification receipts."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from submission.package_candidates import package_candidates

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'submission/strategy-round'
P = ROOT.parent / '.qvcc-scratch/portfolio336'


def sha(stream):
    return hashlib.file_digest(stream, 'sha256').hexdigest()


def digest(path):
    with path.open('rb') as stream:
        return sha(stream)


def receipt(path, shots):
    data = json.loads(path.read_text())
    if data['status'] != 'PASS' or data['verified_shots'] != shots:
        raise ValueError(f'Incomplete verification: {path}')
    return data


def chemistry_digest(folder, count):
    h = hashlib.sha256()
    for i in range(count):
        h.update((folder / f'angle_k_{i}.kmb').read_bytes())
    with ZipFile(folder / 'submission.npz') as npz:
        for key in 'U W H2_I H1_I Hsym_lower tree_edges'.split():
            h.update(npz.read(key + '.npy'))
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--chem', choices=['f229', 'c45'], default='f229')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    inv = BASE / 'invsqrt/public'
    dqi = BASE / 'dqi/qv2-m4'
    prefix = 'chem' if args.chem == 'f229' else 'c45'
    chem = P / ('repo/experiments/exp-f229/out/dfthcsos' if prefix == 'chem' else 'c45')
    receipts = {
        'invsqrt': receipt(inv / 'verify-full.json', 200540928),
        'default': receipt(dqi / 'verify-default.json', 102400),
        'seed571': receipt(dqi / 'verify-seed571.json', 102400),
        'chem': receipt(P / f'logs/{prefix}-verify.json', 78016),
        'xor': receipt(P / f'logs/{prefix}-xor.json', 969105),
    }
    count = receipts['chem']['num_circuits']
    if (count != receipts['xor']['circuits'] or count != len(list(chem.glob('angle_k_*.kmb')))
            or chemistry_digest(chem, count) != receipts['chem']['submission_sha256']):
        raise ValueError('Chemistry artifacts differ from verified submission')
    files = {'invsqrt.kmb': inv / 'invsqrt.kmb', 'dqi.kmb': dqi / 'build/dqi.kmb'}
    hashes = {name: digest(path) for name, path in files.items()}
    for key in ['invsqrt', 'default', 'seed571']:
        name = 'invsqrt.kmb' if key == 'invsqrt' else 'dqi.kmb'
        if receipts[key]['circuit_sha256'] != hashes[name]:
            raise ValueError(f'Circuit mismatch: {key}')
    for path in [*chem.glob('angle_k_*.kmb'), chem / 'submission.npz']:
        hashes['dfthcsos/' + path.name] = digest(path)
    scores = {}
    for key in ('default', 'seed571'):
        scores[key] = (2076774.23 / receipts['invsqrt']['score']
                       * 24439e9 / receipts[key]['score']
                       * 3355.5996e6 / receipts['chem']['score']) ** (1/3)
    args.out.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory(dir=args.out) as tmp:
        candidates = Path(tmp) / 'candidates'
        candidates.mkdir()
        for name, path in {**files, 'dfthcsos': chem}.items():
            (candidates / name).symlink_to(path)
        archive = package_candidates(candidates, Path(tmp))
        with ZipFile(archive) as z:
            if sorted(z.namelist()) != sorted(hashes):
                raise ValueError('Archive member mismatch')
            for name, expected in hashes.items():
                with z.open(name) as stream:
                    if sha(stream) != expected:
                        raise ValueError(f'Archive mismatch: {name}')
        report = dict(chemistry=args.chem, estimated_scores=scores, sha256=digest(archive),
                      members=hashes, receipts=receipts)
        (args.out / 'manifest.json').write_text(json.dumps(report, indent=2) + '\n')
        archive.rename(args.out / archive.name)
    print(scores, report['sha256'])


if __name__ == '__main__':
    main()
