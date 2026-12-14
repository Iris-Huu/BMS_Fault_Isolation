"""Verify the current checkout bytes without raw data or writable Git metadata."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]


def verify(root=ROOT):
    manifest = json.loads((root / 'results/repository_manifest.json').read_text(encoding='utf-8'))
    errors = []
    for relative, expected in manifest['files_git_blob_sha1'].items():
        path = (root / relative).resolve()
        if not path.is_relative_to(root.resolve()) or '.git' in path.relative_to(root.resolve()).parts:
            errors.append(f'Unsafe manifest path: {relative}')
            continue
        if not path.is_file():
            errors.append(f'Missing: {relative}')
            continue
        data = path.read_bytes()
        actual = hashlib.sha1(b'blob ' + str(len(data)).encode('ascii') + b'\0' + data).hexdigest()
        if actual != expected:
            errors.append(f'Changed: {relative}')
    for relative in manifest['removed_paths']:
        if (root / relative).is_file():
            errors.append(f'Obsolete tracked file still present: {relative}')
    return manifest, errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    args = parser.parse_args()
    manifest, errors = verify(args.root.resolve())
    if errors:
        print('\n'.join(errors), file=sys.stderr)
        return 1
    print(f"Verified {len(manifest['files_git_blob_sha1'])} files and absence of {len(manifest['removed_paths'])} obsolete paths.")
    print('Raw data, processed measurements, virtual environments and Git metadata are outside this byte manifest.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
