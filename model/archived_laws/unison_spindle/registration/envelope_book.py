"""Generate exactly the reserved paired panel and authenticate outside the tree."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from .. import clock_trial as trial, trial_booking as booking
from ..paired_signals import standalone
from . import fresh, predict


def reservation():
    plan = json.loads((predict.HERE/'envelope_booking.json').read_bytes())
    if (plan['keys'] != [f'L2-{s}' for s in range(900000093, 900048093, 1000)]
            or plan['kernel'] != standalone.KERNEL or plan['excluded']):
        raise ValueError('inconsistent booking')
    return plan['keys']


def authenticate(root):
    """Independently rebuild file digests from run folders and reopen both seals."""
    keys = reservation()
    books, pins = {}, {}
    for arm in fresh.ARMS:
        base = root/arm
        if sorted(p.name for p in (base/'records').iterdir()) != keys:
            raise ValueError('wrong bookings')
        book = {}
        for key in keys:
            folder = base/'records'/key
            home = json.loads((folder/'home.json').read_bytes())
            if home['level'] != 2 or key != f"L2-{home['seed']}":
                raise ValueError('wrong preparation')
            files = {f:sha256((folder/f).read_bytes()).hexdigest() for f in booking.FILES}
            _, _, _, receipts = fresh.receive(folder)
            book[key] = dict(writes=home['passes'], receipts=receipts, files=files)
            trial.read(base, key, book[key])
        payload = (json.dumps(book, indent=2)+'\n').encode()
        if (base/'manifest.json').read_bytes() != payload:
            raise ValueError('manifest drift')
        pins[arm] = sha256(payload).hexdigest()
        books[arm] = book
    fresh.check(books, keys)
    return dict(keys=keys, manifests=pins)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('pins', type=Path)
    parser.add_argument('--generate', type=Path, metavar='LDC')
    args = parser.parse_args()
    if args.generate:
        fresh.generate(args.root, args.generate, keys=reservation())
    authenticated = authenticate(args.root)
    with args.pins.open('x') as out:
        json.dump(authenticated, out, indent=2)
        out.write('\n')
