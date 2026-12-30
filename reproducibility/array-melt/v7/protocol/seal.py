"""Produce a portable SHA256SUMS seal on standard output. Save outside the submitted tree."""
import hashlib
from pathlib import Path
import sys


def seal(root):
    root = Path(root)
    if root.is_symlink() or not root.is_dir() or not (root / 'model.py').is_file():
        raise ValueError('expected a directory containing model.py')
    listing = []
    for path in sorted(root.rglob('*')):
        rel = path.relative_to(root).as_posix()
        if path.is_symlink() or any(c in rel for c in ['\r', '\n', '\\']):
            raise ValueError('links and ambiguous paths are prohibited')
        if path.is_dir():
            continue
        if not path.is_file() or path.suffix in {'.pyc', '.pyo'}:
            raise ValueError('unexpected artifact')
        listing.append(hashlib.sha256(path.read_bytes()).hexdigest() + '  ' + rel)
    return '\n'.join(listing) + '\n'


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('python seal.py SUBMISSION > seal.sha256')
    sys.stdout.write(seal(sys.argv[1]))
