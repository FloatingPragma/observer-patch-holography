"""Collect field instruments from the two settled Level 2 panels."""

from concurrent.futures import ProcessPoolExecutor
import json

import numpy as np

from ...chime import sphere
from ...unison_loom import balance, reader
from ..contact_echo import crossed, panel
from ..registration import split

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


def schedule(bank):
    rng = np.random.default_rng([5931, bank])
    return (rng.permutation(162), rng.choice([-1, 1], 162),
            rng.permutation(480), rng.choice([-1, 1], 480), rng.permutation(320))


def opening(info, tape, spindle, loom, schedule):
    _, _, contacts, side, homes = schedule
    grid = reader.layout(info)
    words = sphere._codes(info).reshape(320, -1, 3)[:, 0].astype(int)
    i, j = grid.pair.T
    a, b = grid.slot.T
    local = np.full((320, 3), -1)
    local[i, a] = local[j, b] = contacts.argsort()
    lower = words[i, a]
    odd = (lower//27 + lower//9 % 3) % 2
    exchange = (odd == 1) & (lower//3 % 3 != lower//27)
    pulse = (tape['lo'][0]-tape['hi'][0])[contacts]*side
    result = np.stack((spindle[0, homes], loom[0, homes]))
    return local[homes], exchange[contacts], pulse, result


def manifests(bank):
    return json.loads((crossed.HERE/PANELS[bank][1]).read_bytes())['manifests']


def part(args):
    """Only the custodian sees the correspondence. Keep the three experiments separate."""
    bank, root, name, out = args
    keys = PANELS[bank][0][name]
    records = split.deliveries(root/name, keys=keys, manifests=manifests(bank)[name])
    layout = schedule(bank)
    corners, ring, contacts, side, homes = layout
    rows = {b: [] for b in WIDTHS}
    addresses, hands, lengths = [], [], []
    for key, info, tape, spindle, loom in records:
        if key == keys[0] and name == 'part0':
            incidence = balance.design(info)[0].astype(int)
            np.savez(out/f'key-{bank}.npz', incidence=incidence,
                     loops=balance.loops(info, incidence).T.astype(int))
        raw = measurements(info, tape)
        lengths.append(len(raw[0]))
        hands.append(opening(info, tape, spindle, loom, layout))
        words = sphere._codes(info).reshape(320, -1, 3).astype(int)
        closing = (words[:, :, -1]//3 % 3).T
        before = (words[:, :, 0]//27).T
        if name != 'part3':
            for width in WIDTHS:
                rows[width].append(project(*raw, width))
            addresses.append(dict(flux=(raw[0][:, contacts]*side).astype(np.int8),
                                  changes=(closing-before)[:, homes].astype(np.int8)))
        else:
            x, z = project(*(v[1:] for v in raw), 4)
            _, delayed = project(*(v[:-1] for v in raw), 4)
            addresses.append(dict(charge=(closing-before[0])[:, homes].astype(np.int8),
                                  before=(before-before[0])[:, homes].astype(np.int8),
                                  closes=raw[2][:, contacts]*side, measured=x[:, contacts]*side,
                                  same=z[:, corners]*ring, earlier=delayed[:, corners]*ring))
    if len(lengths) != 192:
        raise ValueError('incomplete panel')
    slots, swaps, pulses, answers = map(np.stack, zip(*hands, strict=True))
    np.savez(out/f'hands-{bank}-{name}.npz', slots=slots, swaps=swaps,
             pulses=pulses, answers=answers)
    np.savez(out/f'addresses-{bank}-{name}.npz',
             **{k: np.vstack([v[k] for v in addresses]) for k in addresses[0]})
    products = dict(lengths=lengths)
    if name != 'part3':
        for width in WIDTHS:
            x, z = (np.vstack(v) for v in zip(*rows[width], strict=True))
            g, t = z.T@z, z.T@x
            products[f'g{width}'] = g[np.ix_(corners, corners)]*np.outer(ring, ring)
            products[f't{width}'] = t[np.ix_(corners, contacts)]*np.outer(ring, side)
            products[f'x{width}'] = (x*x).sum(axis=0)[contacts]
            products[f'n{width}'] = len(x)
    np.savez(out/f'{bank}-{name}.npz', **products)
    return bank, name, sum(lengths)


def collect(roots, out, workers):
    jobs = [(b, p, k, out) for b, p in enumerate(roots) for k in PANELS[b][0]]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for record in pool.map(part, jobs):
            print(*record, flush=True)
