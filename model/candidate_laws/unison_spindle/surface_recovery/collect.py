"""Collect field instruments from the two settled Level 2 panels."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from ...unison_loom import reader
from ..contact_echo import crossed, panel
from ..registration import split
from ...chime import sphere

PANELS = ((panel.GROUPS, 'study.json'), (panel.RELAYS, 'relay.json'))
WIDTHS = (1, 2, 4, 8, 16)


def measurements(info, tape):
    """The custodian pairs a signed transfer with its own meter and removes all addresses."""
    grid = reader.layout(info)
    words = sphere._codes(info).reshape(grid.n, -1, 3).astype(int)
    i, j = grid.pair.T
    a, b = grid.slot.T
    gain = words//3 % 3-words//27
    flux = gain[i, :, a].T
    np.testing.assert_array_equal(flux, -gain[j, :, b].T)
    opening = (tape['lo']+tape['hi'])/2
    loop = (2*tape['rate'][:, :, 1]-3*tape['rate'][:, :, 3])/5
    return flux, opening, tape['close'], loop


def project(flux, opening, close, loop, width):
    """Sum force readings on consecutive disjoint windows. Discard only the incomplete tail."""
    n = len(flux)//width
    i = np.arange(1, width+1)
    w = np.minimum(i, width+1-i)
    window = slice(0, n*width)

    def collect(v):
        return np.einsum('t,bte->be', w, v[window].reshape(n, width, v.shape[1]))

    x = collect(flux)+opening[window][::width]-close[window][width-1::width]
    if width > 1:
        interior = (opening[1:]+close[:-1])/2
        for k, delta in enumerate(np.diff(w)):
            x += delta*interior[k:n*width:width]
    return x, collect(loop)


def part(args):
    bank, root, name, out = args
    groups, filename = PANELS[bank]
    receipt = json.loads((crossed.HERE/filename).read_bytes())
    records = split.deliveries(root/name, keys=groups[name], manifests=receipt['manifests'][name])
    rows = {b:[] for b in WIDTHS}
    lengths = []
    for key, info, tape, _, _ in records:
        raw = measurements(info, tape)
        lengths.append(len(raw[0]))
        for width in WIDTHS:
            rows[width].append(project(*raw, width))
    if len(lengths) != 192:
        raise ValueError('incomplete panel')
    products = dict(lengths=lengths)
    for width in WIDTHS:
        x, z = (np.vstack(v) for v in zip(*rows[width], strict=True))
        products[f'g{width}'] = z.T@z
        products[f't{width}'] = z.T@x
        products[f'x{width}'] = (x*x).sum(axis=0)
        products[f'n{width}'] = len(x)
    np.savez(out/f'{bank}-{name}.npz', **products)
    return bank, name, sum(lengths)


def collect(roots, out, workers):
    out.mkdir(exist_ok=False, parents=True)
    jobs = [(b, p, k, out) for b, p in enumerate(roots) for k in PANELS[b][0]]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for record in pool.map(part, jobs):
            print(*record, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first', type=Path)
    parser.add_argument('second', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    collect((args.first, args.second), args.out, args.workers)
