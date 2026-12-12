"""Accelerate the nine-site rest signal using one transported colour third."""

from functools import cache
import json
from math import log, sqrt

import numpy as np
from scipy.linalg import expm

from ....electric import swap_term
from . import native_arm as source
from .empty_arm import R
from .band_edge import measured_matrix

X = np.arange(-4, 5)
Z = np.array([1., -1.]*4+[1.])
BRIDGES = ((50, 51), (314, 317))
PANELS = ((1, 21, "rest"), (-1, 21, "rest"), (0, 21, "rest"),
          (1, 3, "rest"), (1, 12, "rest"), (1, 30, "rest"),
          (1, 21, "point"), (1, 21, "scrubbed"))
TRIALS = 2**23


@cache
def install(sign, vacant):
    """Apply the voltage before preparing the incident spatial profile."""
    if sign not in (-1, 0, 1):
        raise ValueError("This source has two opposite polarities and idle.")
    path, _ = source.source(True)
    tree, _, original, _, _ = source.plan(True, vacant)
    w = source.fixed.archive()
    edges = (*tree, *BRIDGES)
    for i, j in BRIDGES:
        if j in original or j not in w["peers"][i, w["enrolled"][i]]:
            raise ValueError("An electrode is unavailable.")
    start = {**original, 51: 1, 317: 1}
    selected = source.launches(True, vacant)[0]
    source.sharp(True, vacant, target=0)
    word = {**selected.labels, 51: 1, 317: 1}
    field = source.cuts(edges, start, word)
    if any(field[e] != f for e, f in selected.flux.items()):
        raise ValueError("The parked electrodes changed the loading calibration.")
    before = word.copy(), field.copy()

    def book(i, j):
        direct = (i, j) in field
        prior = field[i, j] if direct else -field[j, i]
        written = swap_term(word[i], word[j], prior)
        word[i], word[j] = written.left, written.right
        if direct:
            field[i, j] = written.flux
        else:
            field[j, i] = -written.flux
        if field != source.cuts(edges, start, word):
            raise ValueError("Unbalanced electric comparison.")
        return (i, j, prior, written.flux, sum(x*x for x in field.values()))

    left = (50, 62, 57)
    right = (315, 314)
    if sign < 0:
        route = (51, *left, *path, *right)
    else:
        route = (317, *right[::-1], *path[::-1], *left[::-1])
    moves = source.transpose(route)
    trace = []
    for i, j in moves:
        if sign:
            trace.append(book(i, j))
        else:
            trace.append((None, None, 0, 0, sum(x*x for x in field.values())))
    if any(word[x] != before[0][x] for x in path):
        raise ValueError("A path stock changed.")
    for cut in zip(path, path[1:]):
        if field[cut]-before[1][cut] != sign:
            raise ValueError("Expected one uniform change across the guide.")
    values = [sum(x*x for x in field.values())]
    for i, j in zip(path, path[1:]):
        values.append(book(i, j)[-1])
    for i, j in reversed(tuple(zip(path, path[1:]))):
        book(j, i)
    if sign:
        for i, j in reversed(moves):
            book(j, i)
    if (word, field) != before:
        raise ValueError("A loading mark remains.")
    shutters = {tuple(sorted((i, int(j)))) for i in word
                for j in w["peers"][i, w["enrolled"][i]]}
    shutters -= {tuple(sorted(e)) for e in edges}
    return tuple(values), tuple(trace), tuple(sorted(shutters))


def instrument(sign, vacant=False):
    """Ignore equal energy offsets using only the measured sharp cut costs."""
    squares, _, _ = install(sign, vacant)
    d, b = measured_matrix(squares, 1)
    h = np.diag(d)+np.diag(b, 1)+np.diag(b, -1)
    return h-np.eye(9)*np.trace(h)/9


def detector(h, records, preparation="rest"):
    """Read each address separately, including the hub and both endpoints."""
    u = expm((-1j*records/3)*h)
    if preparation == "rest":
        return abs(u @ R)**2
    if preparation == "point":
        return abs(u[:, 4])**2
    if preparation == "scrubbed":
        return (abs(u)**2) @ (R**2)
    raise ValueError("Unknown preparation.")


def trial(gap, sign, records, preparation):
    h = np.diag(X*sign/6+Z*gap)-.5*(np.eye(9, k=1)+np.eye(9, k=-1))
    return float(X @ detector(h, records, preparation))


def routes():
    """Branch from 0 to position d by visiting each position exactly twice."""
    paths = []
    for d in range(0, 9, 2):
        route = [0]*2
        for j in range(1, 9):
            route.extend([j]*(2 if j < d or j == 8 else 1))
        route.extend(range(7, d-1, -1))
        if d == 0:
            route = route[1:]
        if (len(route) != 18 or route[-1] != d or any(route.count(j) != 2 for j in range(9))
                or any(abs(i-j) > 1 for i, j in zip((0, *route[:-1]), route))):
            raise ValueError("An unbalanced pulse changes the preparation.")
        paths.append(route)
    return paths


def launch(squares):
    """Five-way coherent route, alternating return hand and four other ports."""
    energies = np.array(squares)/108
    transfer = np.zeros((5, 9), complex)
    for k, route in enumerate(routes()):
        transfer[k, route[-1]] = (-1)**k*np.exp(-1j*sum(energies[route]))/sqrt(5)
    return np.fft.fft(transfer, axis=0, norm="ortho")


def stepped(squares, reverse=False):
    """Control with both exchange layers then a single measured electric step."""
    hfield = np.diag(np.exp(-1j*np.array(squares)/108))
    contact = np.array([[1., -1.], [-1., 1.]])/2
    gate = expm((-1j/3)*contact)
    u = np.eye(9, dtype=complex)
    for start in ((1, 0) if reverse else (0, 1)):
        for i in range(start, 8, 2):
            u[i:i+2] = gate @ u[i:i+2]
    return hfield @ u


def run():
    from . import force_inverse

    rng = np.random.default_rng(2026120113)
    records = []
    for sign, n, prep in PANELS:
        h = instrument(sign, True)
        np.testing.assert_allclose(h, instrument(sign, False), atol=1e-14)
        square = install(sign, True)[0]
        if prep != "point":
            arms = launch(square)
            np.testing.assert_allclose(abs(arms)**2 @ np.ones(9), .2)
            np.testing.assert_allclose(arms[0]/arms[0, 0], R/R[0], atol=1e-13)
        law = detector(h, n, prep)
        counts = rng.multinomial(TRIALS, law)
        records.append(dict(source=sign, duration=n, preparation=prep, law=law.tolist(),
                            counts=counts.tolist(), mean=float(X @ counts/TRIALS)))
    radius = sqrt(32*log(2*len(PANELS)/.01)/TRIALS)
    lo, hi = force_inverse.invert(records[0]["mean"], radius)
    for rec in records[1:]:
        n, sign, prep = rec["duration"], rec["source"], rec["preparation"]
        center = trial((lo+hi)/2, sign, n, prep)
        # Duhamel for two unitaries differing by (m-m') Z, ||X||=4.
        err = 4*(n/3)*(hi-lo)
        if abs(center-rec["mean"]) > err+radius:
            raise ArithmeticError("A held position mean rejects this inference.")
        rec["forecast"] = [center-err, center+err]
    controls = []
    for reverse in (False, True):
        layer = stepped(install(1, True)[0], reverse)
        controls.append(float(X @ abs(np.linalg.matrix_power(layer, 21) @ R)**2))
    return dict(panels=records, radius=radius, edge=[lo, hi], layers=controls,
                certificate=force_inverse.certificate(),
                switches=[dict(sign=s, squares=install(s, True)[0],
                               transfers=install(s, True)[1], shutters=install(s, True)[2])
                          for s in (-1, 0, 1)])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
