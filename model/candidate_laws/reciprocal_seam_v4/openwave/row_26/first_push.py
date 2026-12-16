"""A compact signed pulse and a mobile lower on the same untouched v4 guide."""

from functools import cache
from itertools import pairwise
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ..row_30 import waves
from . import single_stop as solo

OUT = Path(__file__).with_suffix(".json")
E = (1939, 1937, 1948, 1942, 1943, 1941, 1949, 1946, 1969, 1980, 1974)
D = (1207, 1204, 1192, 1236)
PARK = {0: -3, 1: -3, 2: -3, 3: -3, 4: 1}
N = solo.d.N
COUNTS = 10
TAP = solo.d.marks.shape(1 / N, N)
AMPLITUDE = float(np.sqrt(np.pi) * TAP[1][1])


@cache
def wiring():
    links = waves.wiring(False)
    g = nx.Graph(sorted(links))
    g.remove_edges_from([*pairwise(E), *pairwise(D)])
    assert nx.is_connected(g)
    required = dict.fromkeys(g, 0) | dict.fromkeys(E + D, 1) | PARK
    required[E[0]] = required[E[-1]] = -1
    boundary = required.copy()
    fixed = {}
    for a, b in reversed(list(nx.bfs_edges(g, 0, sort_neighbors=sorted))):
        if required[b]:
            fixed[b, a] = required[b]
            required[a] += required[b]
            required[b] = 0
    assert not any(required.values())
    net = dict.fromkeys(g, 0)
    for (a, b), v in fixed.items():
        assert links[a, b] == links[b, a] > 0
        net[a] += v
        net[b] -= v
    assert net == boundary
    return links, boundary, sorted([a, b, x] for (a, b), x in fixed.items())


@cache
def guide(path, marked):
    links, boundary, _ = wiring()
    bonds = tuple(pairwise(path))
    order = sorted(bonds, key=links.__getitem__)
    labels = dict.fromkeys(path, 1)
    if marked:
        labels[path[0]] = 2
    if path == E:
        labels[path[8]] = 5
    raw = {k: (2 if i < 8 else -2) if path == E else 0 for i, k in enumerate(bonds)}
    s = Sector(order, labels, [raw[k] for k in order])
    assert [{order[k] for k in layer} for layer in s.layers] == [
        set(bonds[::2]),
        set(bonds[1::2]),
    ]
    assert dict(zip(s.owners, s.exterior, strict=True)) == {
        a: boundary[a] for a in path
    }
    for word, flux in zip(s.words, s.fluxes, strict=True):
        net = {a: boundary[a] for a in path}
        for (a, b), x in zip(order, flux, strict=True):
            net[a] += x
            net[b] -= x
            assert abs(x) == (2 if path == E else 0)
        assert [net[a] for a in s.owners] == [
            -3 if letter == 5 else 1 for letter in word
        ]
    return s


@cache
def basis(path, marked):
    s = guide(path, marked)
    keys = []
    for w in s.words:
        keys.append(tuple(path.index(s.owners[w.index(i)]) for i in (5, 2) if i in w))
    return {x: i for i, x in enumerate(keys)}


@cache
def turns(path, marked):
    s = guide(path, marked)
    return [expm(-1j * s._generator(layer)) for layer in s.layers]


def history(path, marked, components):
    ix = basis(path, marked)
    x = np.zeros(len(ix), complex)
    for key, v in components.items():
        x[ix[key]] = v
    out = [x]
    u = turns(path, marked)
    for t in range(COUNTS):
        out.append(u[t % 2] @ out[-1])
    assert np.allclose(np.linalg.norm(out, axis=1), 1, rtol=0, atol=4e-14)
    return np.stack(out)


def traces(source, probe, L, R):
    """Post-A L,R on the source-facing and trailing probe ends, respectively."""
    rev = source > probe
    sites = [probe + int(rev), probe + int(not rev)]
    start = np.array([L, R])
    a = (1 + 1j) / 2
    v0 = a * start + a.conjugate() * start[::-1]
    blank = history(E, False, {(i,): z for i, z in zip(sites, v0, strict=True)})
    occupied = history(
        E,
        True,
        {
            (i, j): z / np.sqrt(2)
            for i, z in zip(sites, v0, strict=True)
            for j in (source, source + 1)
        },
    )
    low = np.array([k[0] for k in basis(E, True)])
    mark = np.array([k[1] for k in basis(E, True)])
    # Sum over unobserved D and the companion names.
    addr = np.array([basis(E, False)[i,] for i in range(len(E))])
    pi0 = abs(blank[:, addr]) ** 2
    pi1 = abs(occupied) ** 2 @ (low[:, None] == np.arange(len(E)))
    tip = source + int(not rev)
    prob = abs(occupied[1, mark == tip]) ** 2
    return pi0, pi1, prob.sum(), (blank[2, addr], occupied[2], low, mark)


def read(z, t):
    """One E and one random D sign at the end of B. Other labels have fair reports."""
    pilot = np.array([1, 1, -1, -1]) / 2
    d = history(D, True, {(i,): x for i, x in enumerate(pilot)})
    amp = d[2, [basis(D, True)[i,] for i in range(4)]]
    c = 1 / (1 + t * t)
    v, y, low = z
    joint = np.zeros((2, 4))
    # Average the chosen D sign times its tap polarity with the E sign.
    for j in range(4):
        for h, sigma in enumerate((1, -1)):
            joint[h, j] = (
                2
                * c
                * t
                * sigma
                * np.sign(pilot[j])
                * np.imag(np.vdot(v[low], y) * amp[j])
            )
    return joint


def unpack(record):
    c = record["blank"]
    q = (
        np.mean(record["pair_means"], axis=1)
        @ np.mean(record["pair_means"], axis=1)
        / 2
    )
    return dict(product=q, E=2 * N * q / c**2, p=4 * q / c)


def trial(source, probe=8, ray="+", scale=1.0):
    phase = {"+": 1, "-": -1, "i": 1j, "-i": -1j}[ray]
    L, R = np.array([1, phase]) / np.sqrt(2)
    a, b, tip, (v, y, low, mark) = traces(source, probe, L, R)
    t = AMPLITUDE * scale
    c = 1 / (1 + t * t)
    live = c * a + (1 - c) * b
    far = source + int(source > probe)
    keep = mark == far
    record = dict(blank=c, pair_means=read((v, y[keep], low[keep]), t).tolist())
    direction = 1 if probe > source else -1
    return dict(
        source=source,
        probe=probe,
        ray=ray,
        scale=scale,
        calibration=record,
        inferred=unpack(record),
        edge_rate=(1 - c) * tip,
        blank=a.tolist(),
        live=live.tolist(),
        away=(direction * (live - a) @ np.arange(len(E))).tolist(),
    )


def report():
    step = waves.step
    runs = [
        trial(8 - 2 * d, ray=ray) for ray in ("+", "-", "i", "-i") for d in (1, 2, 3, 4)
    ]
    runs.extend(trial(i, j) for i, j in ((4, 6), (8, 6), (0, 6), (8, 2)))
    runs.extend(trial(2, scale=t) for t in (0.5, 2))
    return dict(
        scope="Matched E,D releases. Supplied settings. Both guides evolve without intervening operations.",
        release=step.s.RELEASE,
        level=4,
        seed=step.s.SEED,
        manifest=step.PIN,
        archive=step.DIGEST,
        E=E,
        D=D,
        priorities=[[wiring()[0][e] for e in pairwise(path)] for path in (E, D)],
        fixed=wiring()[2],
        sweeps_per_unit=N,
        signed_reference=solo.signs(*TAP).tolist(),
        trials=runs,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
