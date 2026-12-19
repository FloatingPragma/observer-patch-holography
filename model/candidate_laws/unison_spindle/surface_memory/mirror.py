"""What reaches two reflected detectors after the two loads rejoin?"""

from collections import defaultdict
from dataclasses import dataclass, replace
from itertools import combinations

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ...chime import ports, sphere
from ...unison_loom import balance, connection, later, reader
from ..paired_signals.choice import gains

HORIZON = 48


@dataclass(frozen=True)
class Detector:
    image: np.ndarray
    sign: np.ndarray
    distance: np.ndarray

    def split(self, values):
        mapped = values[..., self.image, :]*self.sign
        return (values+mapped)/2, (values-mapped)/2


@dataclass(frozen=True)
class Mirror:
    ring: Detector
    electric: Detector


def reflection(thirds, x, y, n):
    """Exchange x and y, fixing each incident triangle as a set."""
    image = {x: y, y: x}
    image.update({z: z for z in thirds[x, y]})
    todo = [(x, y, z) for z in thirds[x, y]]
    seen = set()
    while todo:
        face = todo.pop()
        key = tuple(sorted(face))
        if key in seen:
            continue
        seen.add(key)
        for a, b in combinations(face, 2):
            c = sum(face)-a-b
            p, q = sorted((image[a], image[b]))
            d = sum(thirds[min(a, b), max(a, b)])-c
            target = sum(thirds[p, q])-image[c]
            if image.setdefault(d, target) != target:
                return None
            todo.append((a, b, d))
    perm = np.array([image[i] for i in range(n)])
    if not np.array_equal(perm[perm], np.arange(n)):
        raise ValueError('failed involution')
    return perm


def mirrors(info):
    """All sources with a reflection that fixes both reporting homes."""
    thirds = defaultdict(list)
    for face in info['faces']:
        for a, b in combinations(sorted(face), 2):
            thirds[a, b].append(sum(face)-a-b)
    c = balance.loops(info, balance.design(info)[0]).astype(int)
    # Ring addresses use their actual reporting orientations.
    incidence = abs(c)
    dist = shortest_path(incidence.T@incidence > 0, directed=False, unweighted=True)
    table = {tuple(np.flatnonzero(row)): e for e, row in enumerate(c)}
    faces = {tuple(sorted(face)): i for i, face in enumerate(info['faces'])}
    grid = reader.layout(info)
    ends = np.array(list(table))
    out = {}
    for (x, y), e in table.items():
        perm = reflection(thirds, x, y, c.shape[1])
        if perm is None:
            continue
        # Determine ring reversal from the order of the adjacent homes.
        homes = np.array([faces[tuple(sorted(perm[face]))] for face in info['faces']])
        np.testing.assert_array_equal(homes[grid.pair[e]], grid.pair[e])
        pairs = homes[grid.pair]
        order = np.where(pairs[:, 0] < pairs[:, 1], 1, -1)
        edges = np.array([table[tuple(sorted(pair))] for pair in perm[ends]])
        np.testing.assert_array_equal(np.sort(pairs, axis=1), grid.pair[edges])
        mapped = c[edges][:, perm]*order[:, None]
        reversal = (mapped*c).sum(axis=0)//incidence.sum(axis=0)
        np.testing.assert_array_equal(c*reversal, mapped)
        direction = np.ones((len(perm), 4))
        direction[:, 1::2] = reversal[:, None]
        distance = dist[[x, y]].min(axis=0)
        out[e] = Mirror(Detector(perm, direction, distance),
                        Detector(edges, order[:, None], distance[ends].min(axis=1)))
    return out


@dataclass(frozen=True)
class Launch:
    t: int
    e: int
    ledger: np.ndarray
    initial: np.ndarray

    def until_return(self):
        """Only the first two launch rows are known. Forecast the entire window."""
        prefix = self.ledger[:self.t+2]
        return replace(self, ledger=np.pad(prefix, ((0, HORIZON-1), (0, 0))))


def select(info, tape, available):
    """One sign per settlement. Only comparator settings and shared repairs enter."""
    grid = reader.layout(info)
    words = sphere._codes(info).reshape(grid.n, -1, 3)
    for t, e, bit, compensated in later.splits(info, tape):
        if not compensated or e not in available:
            continue
        after = (words[:, t, -1]//3 % 3).astype(int)
        after[grid.pair[e]] += (1-2*bit)*np.array([1, -1])
        if not ((after == 0).any() and (after == 2).any()):
            return None
        ledger = gains(grid, words)
        ledger[t:t+2, e] -= bit*np.array([1, -1])
        return Launch(t, e, ledger, tape['lo'][0]-tape['hi'][0])
    return None


def templates(grid, mesh, launch):
    """From the common ledger, predict both alternatives in the whole law."""
    drives = launch.ledger[launch.t:launch.t+HORIZON+1]
    branches = np.stack((drives, drives))
    branches[1, :2, launch.e] += [1, -1]
    return field_means(grid, mesh, launch.initial, launch.ledger[:launch.t], branches[:, :-1])


def field_means(grid, mesh, initial, prefix, branches):
    """Share only the geometry, opening contrasts and drive before the launch."""
    np.testing.assert_array_equal(mesh.ends, grid.pair)
    z = np.sqrt(connection.S)*initial/2
    link = reader.pulses(ports.H[grid.port], z)
    electric = np.zeros_like(link)
    for gain in prefix:
        link, electric = mesh.step(link, electric, gain)
    rings, readings = [], []
    for branch in branches:
        field, value = link, electric
        rows, closes = [], []
        for gain in branch:
            field, value = mesh.step(field, value, gain)
            rows.append(connection.channels(mesh.loops(field)))
            closes.append(connection.central(value))
        rings.append(rows)
        readings.append(closes)
    return np.array(rings), np.array(readings)[..., None]


def observe(tape, t, count):
    rows = slice(t+1, t+count+1)
    opening = (tape['lo'][rows]+tape['hi'][rows])/2
    electric = (tape['close'][t:t+count]+opening)/2
    return tape['rate'][rows], electric[..., None]


def decision(predictions, answers, keep):
    """One sign per start, regardless of the number of reports or detectors."""
    d = (predictions[1]-predictions[0])/2
    residual = answers-predictions.mean(axis=0)
    score = np.sum(d[:, keep]*residual[:, keep])
    return int(np.sign(score))


def classify(detector, full, cut, readings):
    n = full.shape[1]
    even, odd = detector.split(full)
    plus, minus = detector.split(readings)
    blind = detector.split(cut[:, :n])[1]
    far = detector.distance >= 7
    near = (detector.distance >= 1) & (detector.distance <= 3)
    m = min(7, max(0, n-30))
    return dict(far_sum=decision(even[:, 1:], plus[1:], far),
                far_difference=decision(odd[:, 1:], minus[1:], far),
                until_return=decision(blind[:, 1:], minus[1:], far),
                early=decision(odd[:, 30:30+m], minus[:m], far),
                near=decision(odd[:, 1:], minus[1:], near))
