"""Fresh finite work stores for both changes of matching on the charged guide."""

from itertools import product
from math import pi, sqrt

import numpy as np
from scipy.linalg import expm

from . import transfer as t


def ladder(width):
    """Empty guard rungs on both sides. One translation in either direction."""
    if width not in (1, 3, 5):
        raise ValueError("Choose the sharp, check or coherent bank")
    return np.sin(pi*np.arange(width+2)/(width+1))*sqrt(2/(width+1)) * (
        np.arange(width+2) < width+1)


def overlap(width):
    a = ladder(width)
    return float((a[:-1] @ a[1:])**2)


def resolve(h):
    """One controller label per whole price, including equal-price copies."""
    values, u = np.linalg.eigh(h)
    groups = np.split(np.arange(len(h)), np.flatnonzero(np.diff(values) > 1e-10)+1)
    prices = np.array([values[j[0]] for j in groups])
    projectors = np.array([u[:, j] @ u[:, j].conj().T for j in groups])
    if not np.allclose(prices @ projectors.reshape(len(prices), -1),
                       h.ravel(), rtol=0, atol=1e-12):
        raise ValueError("Unresolved active price")
    return prices, projectors


def translate(rho, resolution, width, step):
    """Trace out one bank and return each spent ladder's marginal distribution."""
    prices, projectors = resolution
    pop = np.einsum("ijk,kj->i", projectors, rho).real
    initial = ladder(width)**2
    meters = initial+pop[:, None]*(np.roll(initial, step)-initial)
    delta = (meters-initial) @ np.arange(len(initial))
    dephased = (projectors @ rho @ projectors).sum(axis=0)
    kappa = overlap(width)
    return kappa*rho+(1-kappa)*dephased, float(prices @ delta), meters


def switch(rho, old, new, refund, buy):
    x, gain, _ = translate(rho, old, refund, 1)
    y, loss, _ = translate(x, new, buy, -1)
    return y, -gain-loss


def paid(guide, k, sign, a, b):
    """A and B refer to visits. Lower-case a and b are the two ladder widths."""
    _, basis = guide.meter()
    ray, _ = t.branch(*guide.contact(), k, sign)
    initial = t.release(guide, basis, basis.conj().T @ ray, k)
    start = guide.visit(1, initial)
    rho = np.outer(start, start.conj())
    h, g = (guide.generator(j) for j in (0, 1))
    first, second = resolve(h), resolve(g)
    y, bill_ab = switch(rho, first, second, a, b)
    u = expm(-1j*g)
    z = u @ y @ u.conj().T
    # Final A refund/buy coherence cannot affect any A energy projector.
    last, bill_ba = switch(z, second, first, b, 1)
    deposits = np.zeros((5, 3))
    probs, vectors = np.linalg.eigh(last)
    for weight, vector in zip(probs, vectors.T, strict=True):
        for j in range(5):
            deposits[j] += weight*t.read(guide, basis, vector, j)
    cuts = np.array([[r.diagonal().real[guide.ix[2*j-1:2*j+1]]
                      for r in (y, z)] for j in t.HOMES])
    return dict(cuts=cuts, stores=deposits, bills=np.array([bill_ab, bill_ba]))


def interpolate(grid, a=1., b=1.):
    """From the four settings recover weights a and b, including the ideal limit."""
    out = {}
    for key in ("cuts", "stores", "bills"):
        # Cut records precede the second B bank. The first bill needs no B bank.
        x = a/overlap(5)
        y = b/overlap(5)
        if key != "cuts":
            y = y*y
        out[key] = sum((x if i == 5 else 1-x)*(y if j == 5 else 1-y)*grid[i, j][key]
                       for i, j in product((1, 5), repeat=2))
    return out


def series(guide, k, sign):
    grid = {(i, j): paid(guide, k, sign, i, j) for i, j in product((1, 5), repeat=2)}
    return grid, interpolate(grid), interpolate(grid, overlap(3), overlap(3))


def observe(records, gap):
    """Read each pair independently. Keep the unconditioned cut and store rates."""
    return [dict(velocity=float(2.5*(cut[1, 1]-cut[0, 1])),
                 excess=float(2.5*gap*(records["stores"][j, 1]-records["stores"][j, 0])))
            for j, cut in zip(t.HOMES, records["cuts"], strict=True)]


def run():
    data = []
    links = t.waves.wiring(False)
    for f in (-1, 0):
        guide = t.build(links, f)
        gap = float(np.diff(guide.meter()[0])[0])
        for k in t.PITCHES:
            grid, clean, third = series(guide, k, 1)
            check = paid(guide, k, 1, 3, 3)
            error = max(float(abs(third[key]-check[key]).max()) for key in check)
            data.append(dict(field=f, pitch=k, gap=gap, check_error=error,
                             sharp=observe(grid[1, 1], gap), coherent=observe(grid[5, 5], gap),
                             reconstructed=observe(clean, gap),
                             grid={f"{i},{j}": {key: value.tolist() for key, value in rec.items()}
                                   for (i, j), rec in grid.items()}))
    return dict(manifest_sha256=t.waves.step.PIN, holders=t.waves.PATH, cases=data)


if __name__ == "__main__":
    import json

    print(json.dumps(run(), indent=2, allow_nan=False))
