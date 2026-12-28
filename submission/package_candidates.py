"""Package all three verified quantum competition candidates."""

import argparse
from pathlib import Path
from tempfile import NamedTemporaryFile
from zipfile import ZIP_DEFLATED, ZipFile


def package_candidates(candidates: Path, output_dir: Path) -> Path:
    chemistry = candidates / 'dfthcsos'
    angles = sorted(
        chemistry.glob('angle_k_*.kmb'),
        key=lambda path: int(path.stem.removeprefix('angle_k_')),
    )
    if not angles or any(path.name != f'angle_k_{index}.kmb'
                         for index, path in enumerate(angles)):
        raise ValueError('DFTHCSOS angle circuits must be numbered consecutively from zero.')

    files = [candidates / 'invsqrt.kmb', candidates / 'dqi.kmb',
             *angles, chemistry / 'submission.npz']
    for path in files:
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f'Missing or empty candidate: {path}')

    output_dir.mkdir(parents=True, exist_ok=True)
    output = output_dir / 'submission.zip'
    with NamedTemporaryFile(dir=output_dir, suffix='.zip', delete=False) as temporary:
        temp_path = Path(temporary.name)
    try:
        with ZipFile(temp_path, 'w', ZIP_DEFLATED) as archive:
            for path in files:
                archive.write(path, path.relative_to(candidates))
        with ZipFile(temp_path) as archive:
            bad_entry = archive.testzip()
            if bad_entry is not None:
                raise ValueError(f'ZIP integrity check failed for {bad_entry}.')
        temp_path.replace(output)
    finally:
        temp_path.unlink(missing_ok=True)
    return output


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parent
    parser.add_argument('--candidates', type=Path, default=root / 'candidates')
    parser.add_argument('--output-dir', type=Path, default=root / 'optimized')
    args = parser.parse_args()
    print(package_candidates(args.candidates, args.output_dir))
