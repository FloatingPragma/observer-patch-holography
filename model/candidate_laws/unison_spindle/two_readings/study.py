"""Check both deliveries and grade the eight-report comparison."""

import argparse
import json
from pathlib import Path

import numpy as np

from .. import trial_booking as booking
from ..paired_signals.standalone import KERNEL
from ..registration import fresh, local_turn
from . import panel, response

RECEIPT = Path(__file__).with_suffix('.json')


def analyse(root, keys, pins):
    geometry, z, y, first, omitted = response.read(root, keys, pins)
    local = geometry.sources(z)
    result = dict(kernel=KERNEL, manifests=pins, complete=len(z), omitted=omitted,
                  local=response.compare(local, y, first, distant=False),
                  distant=response.compare(geometry.distant(local), y, first, distant=True))
    if any(result[k]['status'] != 'graded' for k in ('local', 'distant')):
        return result
    result['fixed_signs'] = response.fixed_signs(geometry, z, y)
    return result


def compare(actual, expected):
    if isinstance(expected, dict):
        if actual.keys() != expected.keys():
            raise ValueError('different comparisons')
        for k in expected:
            compare(actual[k], expected[k])
    elif isinstance(expected, list):
        np.testing.assert_allclose(actual, expected, rtol=1.e-8, atol=1.e-11)
    elif isinstance(expected, float):
        np.testing.assert_allclose(actual, expected, rtol=1.e-8, atol=0.)
    elif actual != expected:
        raise ValueError('different record')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    opt = parser.add_mutually_exclusive_group()
    opt.add_argument('--pilot', action='store_true')
    opt.add_argument('--register', action='store_true')
    args = parser.parse_args()
    if args.register:
        pins = {k:booking.digest(args.root/k/'manifest.json') for k in fresh.ARMS}
    else:
        path = Path(local_turn.__file__).with_suffix('.json') if args.pilot else RECEIPT
        saved = json.loads(path.read_bytes())
        pins = saved['manifests']
    result = analyse(args.root, local_turn.KEYS if args.pilot else panel.KEYS, pins)
    if args.register:
        with RECEIPT.open('x', encoding='utf8', newline='\n') as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write('\n')
    elif not args.pilot:
        compare(result, saved)
    for name in ('local', 'distant'):
        print(name, {k:v for k, v in result[name].items() if k not in ('projections', 'scale')})
    print('complete', result['complete'], 'fixed_signs', result.get('fixed_signs'))


if __name__ == '__main__':
    main()
