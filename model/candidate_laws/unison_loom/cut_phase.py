"""An electric energy response invisible to loop and electric meters. See HAND_SOURCE.md."""
from itertools import product
import json

import numpy as np

from . import balance, charge_clock, clock_fit
from .law import HERE, BOOKINGS
from .latency import packet
from .score import WINDOW


def scalar(info, gains):
    """Solve the grounded graph equation from contact records alone."""
    D = balance.design(info)[0][:-1]
    charge = (gains @ D.T).cumsum(axis=0)
    potential = np.linalg.solve(D @ D.T, charge.T).T
    return np.column_stack([potential, np.zeros(len(charge))])


def readings(key):
    d, _ = charge_clock.read(key, WINDOW)
    info, _, _, j, *_ = packet(key)
    phi = scalar(info, j[:WINDOW])
    D = balance.design(info)[0]
    excess = (j[:WINDOW] @ D.T).cumsum(axis=0)+info['initial_loads']-1
    # Drift comes after the contacts. Every path within a write telescopes.
    def difference(values):
        total = np.vstack([np.zeros_like(values[:1]), values[:-1].cumsum(axis=0)])
        k = d['write']-1
        return total[k, d['origin']]-total[k, d['end']]
    return d, np.stack([d['age'], difference(phi)*5/6, difference(excess)])


def cells(data, design, boxes):
    """Centred log likelihood and a continuous upper bound on each box."""
    a = np.where(data['plus'], data['offset'], 1-data['offset'])
    z = np.where(data['plus'], data['cross'], -data['cross'])
    centres, widths = np.split(boxes, 2, axis=1)
    phase = centres @ design-design[1]/3
    radius = widths @ abs(design)
    b = z*np.exp(-1j*phase)
    p = a+b.real
    if np.any((p <= 0) | (p >= 1)):
        raise ValueError('boundary sign probability')
    # A tangent to log and a quadratic bound on p. Also bound each p directly.
    tangent = np.maximum(.001, p)
    intercept = np.log(tangent)+p/tangent-1
    gradient = (widths*abs((b.imag/tangent) @ design.T)).sum(axis=1)
    upper = (intercept+.5*abs(z)/tangent*radius**2).sum(1)+gradient
    direct = np.log(np.minimum(1., p+radius*abs(z))).sum(1)
    return np.log(p).sum(1), np.minimum(upper, direct)+1e-8


def split(boxes):
    centres, widths = np.split(boxes, 2, axis=1)
    half = widths/2
    return np.vstack([np.column_stack([centres+half*signs, half])
                      for signs in product([-1, 1], repeat=half.shape[1])])


def profile(data, design, reference, initial=None, depth=4):
    """Outer coordinate ranges. Prune interior cells only after witnessing accepted points."""
    baseline = clock_fit.score(data, reference)
    limit = baseline-np.log(1000.)
    dim = len(design)
    if initial is None:
        initial = [(0., 2*np.pi), (-1., 1.)]
    if len(initial) != dim or not len(data):
        raise ValueError("unmatched clock model")
    start, stop = np.asarray(initial).T
    counts = np.array([32, 32] if dim == 2 else [4, 8, 24])
    widths = (stop-start)/(2*counts)
    centres = np.array(list(product(*(np.arange(n) for n in counts))))
    boxes = np.column_stack([start+widths*(2*centres+1), np.broadcast_to(widths, centres.shape)])
    low, high = np.full(dim, np.inf), np.full(dim, -np.inf)
    for level in range(depth+1):
        p, upper = np.hstack([cells(data, design, boxes[k:k+64]) for k in range(0, len(boxes), 64)])
        accepted = boxes[p >= limit+1.e-8, :dim]
        if len(accepted):
            low = np.minimum(low, accepted.min(0))
            high = np.maximum(high, accepted.max(0))
        c, w = np.split(boxes, 2, axis=1)
        keep = (upper >= limit) & np.any((c-w < low) | (c+w > high), axis=1)
        if not keep.any():
            break
        if level == depth:
            low = np.minimum(low, (c-w)[keep].min(0))
            high = np.maximum(high, (c+w)[keep].max(0))
        else:
            boxes = split(boxes[keep])
    if not np.isfinite(low).all():
        return None
    return np.column_stack([low, high]).tolist()


def fit(data, design, reference):
    # With no local response the two clocks are free. Then allow that response
    # and bound both nuisance clocks using only records where it cancels.
    fixed = profile(data, design[:2], reference)
    blind = design[2] == 0
    nuisance = profile(data[blind], design[:2, blind], reference, depth=3)
    free = None if nuisance is None else profile(
        data, design, reference, initial=nuisance+[[-np.pi, np.pi]], depth=4)
    return dict(n=len(data), blind=int(blind.sum()), fixed=fixed, nuisance=nuisance, free=free)


def run():
    parts = {s: readings(f'L{l}-{s}') for l, s in BOOKINGS if l == 2}
    ref = json.loads((HERE/'clock_fit.json').read_bytes())['calibration']['theta']
    result = {}
    for group, rows in [('all', list(parts.values())),
                        ('shorter', [v for k, v in parts.items() if k != 6093])]:
        d = np.concatenate([a for a, _ in rows])
        design = np.hstack([v for _, v in rows])
        keep = d['survived']
        result[group] = dict(common=fit(d, design, ref), surviving=fit(d[keep], design[:, keep], ref))
    return result


if __name__ == '__main__':
    print(json.dumps(run(), allow_nan=False, indent=2))
