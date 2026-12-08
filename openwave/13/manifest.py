"""Read-only packet verification; --write explicitly binds a reviewed revision.

Manifest paths are relative to this self-contained packet. The manifest itself
is excluded to avoid self-hashing.
SOURCE_INPUTS.json binds research/historical sources separately; none is loaded
by the offline headline.
"""
import argparse
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
TARGET = HERE/'MANIFEST.sha256'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    paths = sorted((p for p in HERE.rglob('*') if p.is_file() and p.name not in
                    ('MANIFEST.sha256',) and p.suffix != '.pyc'),
                   key=lambda p:str(p.relative_to(HERE)))
    content = ''.join(f'{sha256(p.read_bytes()).hexdigest()}  {p.relative_to(HERE)}\n' for p in paths)
    if args.write:
        TARGET.write_text(content)
    elif TARGET.read_text() != content:
        raise ValueError('Manifest differs; review the exact changed files before explicit reconstruction')
    print(f'Packet manifest covers {len(paths)} files.')


if __name__ == '__main__':
    main()
