"""Randomized allocations, neighbouring electric meters and independent loop reports."""

import argparse
import json
from pathlib import Path

import numpy as np

from ...chime import sphere
from ...unison_loom import reader
from ..registration import split
from . import panel, response, study

RECEIPT = Path(__file__).with_suffix('.json')
LIMIT = np.log(2000.)


def appointments(info, tape, grid):
    """Check both copies of every allocation. Return eligible edges in address order."""
    n = grid.n
    a, b = grid.pair.T
    i, j = grid.slot.T
    code = sphere._codes(info).reshape(n, -1, 3).astype(int)
    left, right = code[a, :, i].T, code[b, :, j].T
    before, other = left//27, left//9 % 3
    after, remaining = left//3 % 3, left % 3
    np.testing.assert_array_equal(right, 27*other+9*before+3*remaining+after)
    total = before+other
    np.testing.assert_array_equal(total, after+remaining)
    signs = np.sign(tape['lo']-tape['hi'])
    if not np.all(abs(signs) == 1):
        raise ValueError('missing comparator')
    np.testing.assert_array_equal(after-remaining, signs*(total % 2))
    last = np.flatnonzero((grid.slot == 2).all(axis=1))
    return last, total[:, last] % 2, signs[:, last], after-before


def pairs(c, last):
    """Fix the two faces, their union of edges and the off-contact contrast for each site."""
    sites = np.flatnonzero(c[:, last].T).reshape(len(last), 2) % len(c)
    signs = c[sites, last[:, None]]
    sizes = np.count_nonzero(c, axis=1)[sites]
    rows = c[sites]*signs[:, :, None]
    weights = (rows*(sizes/(2*(sizes-1)))[:, :, None]).sum(axis=1)
    weights[np.arange(len(last)), last] = 0.
    masks = []
    for row in rows:
        mask = sum(1 << int(i) for i in np.flatnonzero(row.any(axis=0)))
        masks.append(mask)
    return sites, signs, weights, masks


def select(eligible, masks):
    """Greedy disjoint circuits within each report. No coin enters this choice."""
    times, chosen = [], []
    for t in range(panel.WIDTH, len(eligible)-1):
        taken = 0
        for e in np.flatnonzero(eligible[t]):
            if masks[e] & taken:
                continue
            taken |= masks[e]
            times.append(t)
            chosen.append(e)
    return np.array(times, int), np.array(chosen, int)


def measure(info, tape):
    grid = reader.layout(info)
    c = response.circuits(grid).turn.sign().toarray()
    last, odd, signs, gains = appointments(info, tape, grid)
    sites, direction, weights, masks = pairs(c, last)
    net = (tape['lo']+tape['hi'])/2-tape['close']+gains
    projected = net@weights.T
    a, ai, b, bi = np.moveaxis(tape['rate'], -1, 0)
    potential = (.4*np.tan(1/18)*a+.6*np.tan(1/12)*b)
    force = .4*ai-.6*bi

    def answers(eligible):
        t, e = select(eligible, masks)
        coin = signs[t, e]

        def read(index):
            x = coin*(direction[e]*force[index[:, None], sites[e]]).sum(axis=1)
            y = coin*projected[index, e]
            return x, y

        p = potential[t[:, None]+1, sites[e]].sum(axis=1)
        return np.column_stack((p, *read(t+1), *read(t)))

    return answers(odd), answers(1-odd)


def boundaries(s, v, rate):
    """Invert both one-sided tests over the declared slope interval."""
    points = [-4., 4.]
    for direction in [-rate, rate]:
        a = -.5*rate**2*v[1, 1]
        b = rate**2*v[0, 1]-direction*s[1]
        c = direction*s[0]-.5*rate**2*v[0, 0]-LIMIT
        for root in np.roots([a, b, c]):
            if np.isreal(root) and -4 < root.real < 4:
                points.append(float(root.real))
    points = sorted(set(points))
    return [[a, b] for a, b in zip(points, points[1:])
            if evidence(s, v, rate, (a+b)/2) < LIMIT]


def evidence(s, v, rate, slope):
    z = np.array([1., -slope])
    return float(rate*abs(z@s)-.5*rate**2*(z@v@z))


def assess(records, column, rate, estimate=False):
    data = records[:, [column, 0]]
    s, v = data.sum(axis=0), data.T@data
    result = dict(rate=rate, sums=s.tolist(), products=v.tolist(),
                  zero=evidence(s, v, rate, 0.))
    if estimate:
        result.update(one=evidence(s, v, rate, 1.),
                      intervals=boundaries(s, v, rate))
    return result


def analyse(root):
    original = json.loads(study.RECEIPT.read_bytes())
    pins = original['manifests']
    odd, even = [], []
    for _, info, tape, _, _ in split.deliveries(root, keys=panel.KEYS, manifests=pins):
        selected, controls = measure(info, tape)
        odd.append(selected)
        even.append(controls)
    result = dict(manifests=pins, starts=len(odd), empty_odd=sum(len(x) == 0 for x in odd),
                  empty_even=sum(len(x) == 0 for x in even))
    odd, even = np.vstack(odd), np.vstack(even)
    result.update(odd=len(odd), even=len(even))
    for k, i, rate, control in [('imaginary', 1, .006, .0015), ('electric', 2, .003, .0008)]:
        result[k] = dict(next=assess(odd, i, rate, True), early=assess(odd, i+2, rate),
                         even=assess(even, i, control))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--register', action='store_true')
    args = parser.parse_args()
    result = analyse(args.root)
    if args.register:
        with RECEIPT.open('x', encoding='utf8', newline='\n') as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write('\n')
    else:
        study.compare(result, json.loads(RECEIPT.read_bytes()))
    print('odd', result['odd'], 'even', result['even'])
    for k in ('imaginary', 'electric'):
        d = result[k]
        print(k, {name:score['zero'] for name, score in d.items()})
        print(d['next'])
