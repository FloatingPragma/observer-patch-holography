"""Contract complete work moments from the short-range hop matrices in real space."""

from dataclasses import dataclass, replace
from math import comb, pi, sqrt

import numpy as np

from .... import guide
from ... import spatial
from .. import T, bench
from . import SPAN, TRIALS

ZERO = (0, 0, 0)


@dataclass(frozen=True)
class Path:
    near: tuple
    far: tuple
    even: tuple
    speed: tuple
    fee: float


def cases():
    a, v = guide.RATE/4, spatial.SLOPE
    law = Path((a,)*8, (2*a,)*7, (a,)*3, (v,)*3, bench.Array().fee/T)
    symmetric = replace(law, speed=(v, v, sqrt(3)*a), fee=0.)
    return {
        "ordinary": law,
        "weaker": Path((.75*a,)*8, (1.5*a,)*7, (.75*a,)*3, law.speed, law.fee),
        "centre": replace(law, far=(2*a,)*3+(1.5*a,)+(2*a,)*3),
        "slow": replace(law, speed=(v, v, .9*v)),
        "flip": replace(law, speed=(v, v, -v)),
        "plus": symmetric,
        "minus": replace(symmetric, near=(2.5*a,)*8, even=(a, a, -a)),
    }


def hops(law):
    """Row at a fixed origin for each displacement on the lifted lattice."""
    n = len(law.near)
    left = min(law.near)+2*sum(min(x, 0) for x in law.even)
    right = max(law.near)+2*sum(max(x, 0) for x in law.even)
    limit = np.hypot(max(abs(left), abs(right))+max(map(abs, law.far)),
                     np.linalg.norm(law.speed))
    if limit+abs(law.fee)+bench.WIDTH/T >= SPAN:
        raise ValueError("Check store reserve and work range")
    ident = np.eye(2*n)
    swap = np.kron(np.array([[0, 1], [1, 0]]), np.eye(n))
    diagonal = np.diag(law.near)+.75*sum(law.even)*np.eye(n)
    link = diagonal-np.diag(law.far, k=-1)
    h = np.zeros_like(ident)
    h[:n, n:], h[n:, :n] = link, link.T
    terms = {ZERO: np.kron(h+law.fee*ident, np.eye(2))}
    axis_sign = np.diag(np.repeat([1, -1], n))
    for j, (u, v) in enumerate(zip(law.even, law.speed, strict=True)):
        kinetic = v*np.kron(axis_sign, guide.SPIN[j])
        correction = u*np.kron(swap, np.eye(2))
        for sign in (-1, 1):
            unit = np.eye(3, dtype=int)[j]*sign
            terms[tuple(unit)] = (-correction-1j*sign*kinetic)/2
            terms[tuple(2*unit)] = correction/8
    return terms


def product(a, b):
    """Compose the two operators keeping every reached offset."""
    out = {}
    for u, first in a.items():
        for v, second in b.items():
            dest = tuple(x+y for x, y in zip(u, v, strict=True))
            block = first @ second
            out[dest] = out[dest]+block if dest in out else block
    return out


def moments(law):
    h = hops(law)
    h2 = product(h, h)
    h3 = product(h2, h)
    # A closed walk through order five cannot wrap the normal period.
    h4 = sum(row @ row.conj().T for row in h2.values())
    h5 = sum(row @ h3[key].conj().T for key, row in h2.items())
    return h, (h[ZERO], h2[ZERO], h3[ZERO], h4, h5)


def settings(n):
    # Entry = positions of input seats, separation, power and spin axis.
    near = [(j, n+j, ZERO, 1, None) for j in range(n)]
    far = [(j+1, n+j, ZERO, 1, None) for j in range(n-1)]
    calibration = [
        (0, 0, ZERO, 1, None),
        (0, n, (1, 0, 0), 1, None), (0, n, (0, 1, 0), 1, None),
        (0, 0, (1, 0, 0), 1, 0), (0, 0, (0, 1, 0), 1, 1),
        (0, 0, ZERO, 2, None),
        (0, n+1, ZERO, 3, None), (0, n+2, ZERO, 5, None),
    ]
    held = [(n-1, n-1, ZERO, 2, None), (0, n, ZERO, 3, None),
            (n-3, 2*n-1, ZERO, 5, None)]
    return dict(near=near, far=far, taps=calibration, held=held)


def expected(blocks, setting, phase=1):
    i, j, delta, power, axis = setting
    hops_here, local = blocks
    h = local[power-1] if delta == ZERO else hops_here[delta]
    matrix = h[2*i:2*i+2, 2*j:2*j+2]
    # A fair relative sign cancels the diagonal terms. On a speed tap,
    # use a relative quarter turn with the positive axis spin.
    if axis is not None:
        spin = np.array([1., 1j**axis])/sqrt(2)
        return float((1j*np.vdot(spin, matrix @ spin)).real)
    return float((phase*matrix[0, 0]).real)


def meter(blocks, setting, phase=1):
    """Include the independent symmetric cosine pointer in the binary tap."""
    i, j, delta, power, axis = setting
    width = bench.WIDTH/T
    variance = width**2*(1/3-2/pi**2)
    fourth = width**4*(1/5-4/pi**2+24/pi**4)
    value = expected(blocks, setting, phase)
    for order, moment in ((2, variance), (4, fourth)):
        if order > power:
            break
        if order == power:
            lower = float(i == j and delta == ZERO)
        else:
            lower = expected(blocks, (i, j, delta, power-order, axis), phase)
        value += comb(power, order)*moment*lower
    return value


def cost(blocks, setting):
    """Bound the mean debit per offer, including neutral disturbances on refusal."""
    i, j, delta, _, axis = setting
    _, (first, second, *_) = blocks
    # Local spin blocks on either bank are scalar after the momentum average.
    square = float((second[2*i, 2*i]+second[2*j, 2*j]).real/2)
    contrast = expected(blocks, (i, j, delta, 1, axis))
    bias = max(abs(first[0, 0]), abs(contrast))
    low, high = square/SPAN, sqrt(square)
    return dict(transfer=[low/2, high/2],
                refusal=[max(0., (low-bias)/2), min(high, (high+bias)/2)])


def sample(value, power, rng):
    # Conditional on transfer, signed work has the spectral measure at
    # the input. The symmetric compact pointer is inside the error margin.
    plus = (1+value/SPAN**power)/2
    if not 0 <= plus <= 1:
        raise ValueError("Meter outside its calibrated range")
    groups = rng.multinomial(TRIALS//16, [.5, .5*(1-plus), .5*plus], size=16)
    return groups.sum(axis=0).tolist()


def release(law, rng, control=None, costs=None):
    blocks = moments(law)
    n = len(law.near)
    panel = settings(n)
    data = {name: [sample(meter(blocks, s), s[3], rng) for s in rows]
            for name, rows in panel.items()}
    if control is not None:
        panel["extra"] = [(0, 0, ZERO, p, None) for p in (3, 4)]+[(0, n, ZERO, 1, None)]
        data["extra"] = [sample(meter(blocks, s, phase), s[3], control)
                         for s, phase in zip(panel["extra"], (1, 1, 1j), strict=True)]
    if costs is not None:
        costs.update({name: [cost(blocks, s) for s in rows] for name, rows in panel.items()})
    return data
