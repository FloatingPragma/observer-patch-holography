"""Direct phase comparison of an occupied nine-site arm with its empty reference."""

from fractions import Fraction as F
import json
from math import asin, log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from .phase_consistency import doubled_errors
from ....electric import swap_term
from . import arm_copies, native_arm as source
from .band_edge import measured_matrix

# Two static paths connect the three detectors into one tree.
LINKS = ((39, 38, 44, 33, 35, 32, 224, 144, 352, 355, 353, 146, 158),
         (292, 295, 294, 537, 539, 538, 541, 533, 535, 532, 564, 552, 740, 743, 741, 749, 746, 747))
SHOTS = 2**15
DELAYS = np.array([2**i for i in range(19)])
CONFIGS = ((1,), (2,), (3,), (1, 1), (1, 1, 1), (1, 2, 3))
R = np.array([1., 0, -1, 0, 1, 0, -1, 0, 1])/sqrt(5)


def connection():
    """Each copy touches the others only along enrolled, unevolved returns."""
    w = source.fixed.archive()
    edges, owners = [], set()
    for path, branches, spare in arm_copies.verify():
        owners.update(path+sum(branches, ())+spare)
        edges.extend(source.fixed.links(path, branches))
        edges.extend(zip((path[0], *spare[:-1]), spare, strict=True))
    for route in LINKS:
        if not {route[0], route[-1]} <= owners or owners.intersection(route[1:-1]):
            raise ValueError("A connector crosses another detector.")
        owners.update(route)
        edges.extend(zip(route, route[1:]))
    if len(edges)+1 != len(owners):
        raise ValueError("Expected a single tree.")
    registered = {tuple(sorted((i, int(j)))) for i in owners
                  for j in w["peers"][i, w["enrolled"][i]]}
    kept = {tuple(sorted(e)) for e in edges}
    if not kept <= registered:
        raise ValueError("No such contact.")
    return tuple(edges), sorted(registered-kept)


def park(index, length, vacant=False):
    """Move the actual tag to storage. Preserve every other stock and every cut."""
    if index not in range(3) or length not in (1, 2, 3) or (index and vacant):
        raise ValueError("Unregistered storage route.")
    path, arms, spare = arm_copies.verify()[index]
    old_path, old_arms = source.source(True)
    rename = dict(zip(old_path+sum(old_arms, ()), path+sum(arms, ()), strict=True))
    if vacant:
        spare += (4, 1032)
        rename.update({i: i for i in spare})
        w = source.fixed.archive()
        for i, j in zip(spare, spare[1:]):
            if j not in w["peers"][i, w["enrolled"][i]]:
                raise ValueError("Missing extra neutral store.")
    # Both original assignments are accepted after one swap or equal wait.
    source.sharp(True, vacant, target=0)
    launch = source.launches(True, vacant)[0]
    start = source.plan(True, vacant)[2]
    edges = (*source.fixed.links(path, arms), *zip((path[0], *spare[:-1]), spare, strict=True))
    extra = dict.fromkeys(spare, 0 if vacant else source.U)
    origin = {**extra, **{rename[i]: v for i, v in start.items()}}
    word = {**extra, **{rename[i]: v for i, v in launch.labels.items()}}
    measured = source.cuts(edges, origin, word)

    def transfer(route):
        for i, j in source.transpose(route):
            forward = (i, j) in measured
            prior = measured[i, j] if forward else -measured[j, i]
            write = swap_term(word[i], word[j], prior)
            word[i], word[j] = write.left, write.right
            if forward:
                measured[i, j] = write.flux
            else:
                measured[j, i] = -write.flux
            if measured != source.cuts(edges, origin, word):
                raise ValueError("The reciprocal current does not pay for this displacement.")

    if vacant:
        # Relocate the two neutral custody stocks so 13, 5 and 7 are vacant.
        transfer(spare[:4])
        transfer(spare[1:])
    active = word.copy()
    charged = measured.copy()
    transfer((path[0], *spare[:length]))
    if (any(word[s] != (0 if vacant else source.U) for s in path)
            or word[spare[length-1]] != source.L):
        raise ValueError("The measurement region is still occupied by the tag.")
    changed = {e for e in edges if measured[e] != charged[e]}
    route = (path[0], *spare[:length])
    if changed != set(zip(route, route[1:])) or any(abs(measured[e]) != 3 for e in changed):
        raise ValueError("An unmetered contact changed.")
    square = sum(f*f for f in measured.values())
    transfer(route)
    if active != word or charged != measured:
        raise ValueError("Storage did not reverse.")
    return square, tuple(sorted(changed))

def scale(index, length, vacant=False):
    """The same registered path operator in both arms of the phase comparison."""
    blank, changed = park(index, length, vacant)
    squares = source.squares(True, vacant)
    d, b = measured_matrix(squares, 1)
    h = np.diag(d)+np.diag(b, 1)+np.diag(b, -1)
    h += float(F(squares[0]-blank, 36))*np.eye(9)
    # Check every signed amplitude, including the four dark positions.
    x = np.rint(R*sqrt(5)).astype(int)
    a = np.rint(36*h).astype(int)
    if not np.allclose(a, 36*h) or not np.array_equal(a @ x, (18-9*length)*x):
        raise ValueError("The chosen rest signal is not stationary.")
    return h, blank, changed


def disturb(h):
    """Open the first storage link during exposure and count actual departures."""
    joined = np.zeros((10, 10))
    joined[1:, 1:] = h
    joined[:2, :2] += np.array([[.5, -.5], [-.5, .5]])
    return [float(abs((expm(-1j*n*joined/3) @ np.r_[0., R])[0])**2)
            for n in (1, 3, 6, 12)]


def acquire(devices, rng):
    """Ramsey comparison after unpreparing all the selected arms."""
    phases = np.ones(len(DELAYS), complex)
    for h in devices:
        eig, vectors = np.linalg.eigh(h)
        phases *= np.exp(-1j*np.outer(DELAYS/3, eig)) @ ((vectors.T @ R)**2)
    axes = np.stack((phases.real, phases.imag), axis=1)
    return rng.binomial(SHOTS, np.clip((1+axes)/2, 0, 1))


def timed(counts):
    if (counts.shape != (len(DELAYS), 2) or np.any(counts < 0)
            or np.any(counts > SHOTS)):
        raise ValueError("Expected complete independent quadrature banks.")
    radius = 2*sqrt(log(4*len(DELAYS)*len(CONFIGS)/.01)/SHOTS)
    x, y = (2*counts/SHOTS-1).T
    hand = x+1j*y
    if np.max(abs(abs(hand)-1)) > radius:
        raise ValueError("The rest arm lost visibility.")
    eps = asin(radius)
    errors = (-eps, eps)
    theta = 0.
    for i, t in enumerate(-np.angle(hand)):
        if not i and abs(t)+eps >= pi:
            raise ValueError("Initial frequency out of range.")
        if i:
            t += 2*pi*round((2*theta-t)/(2*pi))
            errors = doubled_errors(errors, t-2*theta, eps, "Incompatible dwell phases.")
        theta = t
    return tuple(float(3*(theta+s*eps)/DELAYS[-1]) for s in (-1, 1))


def run():
    edges, closed = connection()
    rng = np.random.default_rng(2026120113)
    records = []
    for lengths in CONFIGS:
        systems = [scale(i, n) for i, n in enumerate(lengths)]
        matrices = [s[0] for s in systems]
        counts = acquire(matrices, rng)
        low, high = timed(counts)
        predicted = sum(F(2-n, 4) for n in lengths)
        if not low <= predicted <= high:
            raise ArithmeticError("Frame comparison failed.")
        records.append(dict(lengths=lengths, blank_squares=[s[1] for s in systems],
                            predicted=str(predicted), interval=(low, high),
                            counts=counts.tolist()))
    h, _, _ = scale(0, 1)
    return dict(connections=LINKS, links=len(edges), shutters=closed, records=records,
                lines=np.linalg.eigvalsh(h).tolist(), open_gate=disturb(h),
                vacancy_blanks=[scale(0, n, True)[1] for n in (1, 2, 3)])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
