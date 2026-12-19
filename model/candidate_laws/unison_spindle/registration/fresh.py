"""Fresh Level 2 validation in the standalone Collider, with both deliveries."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess

from ...unison_dwell.read import receive
from .. import clock_trial as trial, trial_booking as booking
from ..paired_signals import standalone

KEYS = [f'L2-{seed}' for seed in range(426093, 474093, 1000)]
RECEIVER_KEYS = [f'L2-{seed}' for seed in range(474093, 522093, 1000)]
ARMS = ('spindle', 'loom')


def deposit(base, arm, ldc, keys=KEYS):
    book = {}
    for key in keys:
        folder = base/'records'/key
        subprocess.run(['node', ldc/'tools/unison.mjs', 'verify', folder, '--law', arm],
                       check=True)
        home = json.loads((folder/'home.json').read_bytes())
        if key != f"L2-{home['seed']}" or home['level'] != 2:
            raise ValueError('wrong preparation')
        info, _, _, receipts = receive(folder)
        book[key] = dict(writes=info['passes'], receipts=receipts,
                         files={f:booking.digest(folder/f) for f in booking.FILES})
        trial.read(base, key, book[key])
    path = base/'manifest.json'
    body = (json.dumps(book, indent=2)+'\n').encode()
    if path.exists() and path.read_bytes() != body:
        raise ValueError('changed standalone manifest')
    if not path.exists():
        path.write_bytes(body)
    return book


def check(books, keys=KEYS):
    if set(books) != set(ARMS):
        raise ValueError('incomplete paired sample')
    for book in books.values():
        if list(book) != keys:
            raise ValueError('changed holdout sample')
    for key in keys:
        for name in ('home.json', 'pass.npz'):
            if len({books[arm][key]['files'][name] for arm in ARMS}) != 1:
                raise ValueError('different repair or field')


def generate(root, ldc, keys=KEYS):
    root.mkdir(exist_ok=False, parents=True)

    def simulate(arm):
        standalone.run(root/arm, ldc, keys, arm=arm)
        return deposit(root/arm, arm, ldc, keys)

    with ThreadPoolExecutor(max_workers=2) as pool:
        books = dict(zip(ARMS, pool.map(simulate, ARMS), strict=True))
    check(books, keys)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('ldc', type=Path)
    parser.add_argument('--receiver', action='store_true', help='use the later receiver test panel')
    args = parser.parse_args()
    generate(args.root, args.ldc, RECEIVER_KEYS if args.receiver else KEYS)
