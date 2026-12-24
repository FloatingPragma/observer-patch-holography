"""Audit whether the same receivers recover both choices with the standalone Collider."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from ...unison_dwell.read import receive
from .. import clock_trial as trial, trial_booking as booking
from . import choice, read, replica

KERNEL = '5e1371f8276a9b01989c3dbc855c178da660f31d'


def run(out, ldc, selected, *, arm='spindle'):
    if arm not in ('spindle', 'loom'):
        raise ValueError('unknown standalone law')
    head = subprocess.check_output(['git', '-C', ldc, 'rev-parse', 'HEAD'], text=True).strip()
    if head != KERNEL or subprocess.check_output(['git', '-C', ldc, 'status', '--porcelain']):
        raise ValueError('different standalone kernel')
    out.mkdir(parents=True, exist_ok=False)
    for key in selected:
        subprocess.run(['node', ldc/'tools/unison.mjs', 'run', arm, '2',
                        key.split('-')[1], '--out', out/'records'/key], check=True)


def check(original, out, selected):
    book, cases, sample = {}, {}, []
    archive = replica.manifest(original)
    for key, event in selected.items():
        dest, old = (root/'records'/key for root in (out, original))
        if any(booking.digest(old/f) != archive[key]['files'][f] for f in booking.FILES):
            raise ValueError('changed original records')
        if (old/'home.json').read_bytes() != (dest/'home.json').read_bytes():
            raise ValueError('different settlement')
        info, _, _, receipts = receive(dest)
        book[key] = dict(writes=info['passes'], receipts=receipts,
                         files={f:booking.digest(dest/f) for f in booking.FILES})
        info, tape, _ = trial.read(out, key, book[key])
        status, item = choice.measure(info, tape, extended=True)
        if status != 'paired' or item[0] != event['edge'] or item[1] != event['homes']:
            raise ValueError('different pair')
        sample.append(item)
        for actual, expected in zip(item[-1], event['launches'], strict=True):
            if (actual['label'], actual['sign']) != (expected['label'], expected['sign']):
                raise ValueError('different launch')
        with np.load(old/'pass.npz') as prev:
            delta = abs(prev['rate']-tape['rate']).max(axis=(1, 2))
        end = item[-1][1]['label']+choice.LONG
        cases[key] = dict(through=end, prefix_max=float(delta[:end].max()),
                          history_max=float(delta.max()))
    path = out/'manifest.json'
    content = (json.dumps(book, indent=2)+'\n').encode()
    if path.exists() and path.read_bytes() != content:
        raise ValueError('changed standalone archive')
    if not path.exists():
        path.write_bytes(content)
    return dict(kernel=KERNEL, manifest=booking.digest(path), cases=cases,
                **replica.statistics(sample))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--generate', type=Path, metavar='LDC')
    args = parser.parse_args()
    base = args.root/'spindle'
    result = json.loads((read.HERE/'native.json').read_bytes())
    if booking.digest(base/'manifest.json') != result['spindle']:
        raise ValueError('different reference bookings')
    cases = {k:v for k, v in result['cases'].items() if isinstance(v, dict)}
    other = args.root/'javascript'
    if args.generate:
        run(other, args.generate, cases)
    else:
        print(json.dumps(check(base, other, cases), indent=2, allow_nan=False))
