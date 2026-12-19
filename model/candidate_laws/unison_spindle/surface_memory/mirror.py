"""What reaches two reflected detectors after the two loads rejoin?"""

from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ...chime import ports, sphere
from ...unison_loom import balance, connection, later, reader
from ..paired_signals.choice import gains

HORIZON = 48


@dataclass(frozen=True)
class Mirror:
    corners: np.ndarray
    reversal: np.ndarray
    distance: np.ndarray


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
    out = {}
    for (x, y), e in table.items():
        perm = reflection(thirds, x, y, c.shape[1])
        if perm is None:
            continue
        # Determine ring reversal from the order of the adjacent homes.
        faces = {tuple(sorted(face)): i for i, face in enumerate(info['faces'])}
        homes = np.array([faces[tuple(sorted(perm[face]))] for face in info['faces']])
        grid = reader.layout(info)
        np.testing.assert_array_equal(homes[grid.pair[e]], grid.pair[e])
        pairs = homes[grid.pair]
        order = np.where(pairs[:, 0] < pairs[:, 1], 1, -1)
        edges = [table[tuple(sorted(perm[[i, j]]))] for i, j in table]
        mapped = c[edges][:, perm]*order[:, None]
        reversal = (mapped*c).sum(axis=0)//incidence.sum(axis=0)
        np.testing.assert_array_equal(c*reversal, mapped)
        out[e] = Mirror(perm, reversal, dist[[x, y]].min(axis=0))
    return out


@dataclass(frozen=True)
class Launch:
    t: int
    e: int
    ledger: np.ndarray
    initial: np.ndarray


def select(info, tape, available):
    """One sign per settlement. Only comparator settings and shared repairs enter."""
    bits = tape['lo'] > tape['hi']
    _, events = later.marked(info, dict(lo=bits, hi=0))
    grid = reader.layout(info)
    words = sphere._codes(info).reshape(grid.n, -1, 3)
    for t, e, bit in events:
        if e not in available:
            continue
        after = (words[:, t, -1]//3 % 3).astype(int)
        after[grid.pair[e]] += (1-2*bit)*np.array([1, -1])
        if not ((after == 0).any() and (after == 2).any()):
            return None
        ledger = gains(grid, words)
        ledger[t:t+2, e] -= bit*np.array([1, -1])
        return Launch(t, e, ledger, tape['lo'][0]-tape['hi'][0])
    return None


def templates(info, launch):
    """From the common ledger, predict both alternatives in the whole law."""
    grid = reader.layout(info)
    mesh = connection.Mesh(info)
    np.testing.assert_array_equal(mesh.ends, grid.pair)
    z = np.sqrt(connection.S)*launch.initial/2
    link = reader.pulses(ports.H[grid.port], z)
    electric = np.zeros_like(link)
    for gain in launch.ledger[:launch.t]:
        link, electric = mesh.step(link, electric, gain)
    gains_to_use = launch.ledger[launch.t:launch.t+HORIZON+1]
    result = []
    for bit in (0, 1):
        field, value = link, electric
        branch = gains_to_use.copy()
        branch[:2, launch.e] += bit*np.array([1, -1])
        rows = []
        for gain in branch[:-1]:
            field, value = mesh.step(field, value, gain)
            rows.append(connection.channels(mesh.loops(field)))
        result.append(rows)
    return np.array(result)


def decompose(values, mirror):
    direction = np.ones(values.shape[-2:])
    direction[:, 1::2] = mirror.reversal[:, None]
    mapped = values[..., mirror.corners, :]*direction
    return (values+mapped)/2, (values-mapped)/2


def scores(predictions, observed, mirror):
    """Each y is a log likelihood ratio divided by two for ideal Gaussian meters."""
    d = (predictions[1]-predictions[0])/2
    residual = observed-predictions.mean(axis=0)
    return [(connection.S*(u*v).sum(axis=-1), connection.S*(u*u).sum(axis=-1))
            for u, v in zip(decompose(d, mirror), decompose(residual, mirror), strict=True)]
