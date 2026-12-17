"""Calibrate colour transport from signed returns without common chart labels."""

import argparse
import json
from collections import OrderedDict
from itertools import pairwise
from math import log, pi, sqrt

import networkx as nx
import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from ... import charts
from . import axis_words as w
from . import dial_field as d

NAMES = d.NAMES
EDGES = (*d.SLOTS, (7, 9))
TREE = nx.Graph(EDGES[:-1])
HUB = 2
A = tuple(i for i in range(10) if nx.shortest_path_length(TREE, HUB, i) % 2 == 0)
FIRST = (2, 5, 1)  # 34, 3X, 32
N = 2**26
EPS = sqrt(2 * log(2 * 512 / 0.001) / N) + 1e-10


def path(i, j):
    return nx.shortest_path(TREE, i, j)


def wiring(mounted=False):
    source = w.apparatus(mounted)[0]
    names = d.more(source["holders"])
    rows = {r[1]: r for r in json.loads(d.guide_scale.OUT.read_bytes())["rows"]["1235"]}
    ports = {}
    for i, j in EDGES:
        assert (i in A) != (j in A)
        for a, b in ((i, j), (j, i)):
            r = rows[names[a]]
            peer = rows[names[b]]
            k = r[6:9].index(peer[0])
            assert r[12 + k] != -128 and peer[6 + r[9 + k]] == r[0]
            ports[a, b] = r[3 + k]
    return source, names, ports


def exchange(route):
    """Deliver a visitor from X and undo all bookings after the comparison."""
    stock = [*w.guide.WORDS[0], 1, 0, 0, 0]
    initial = stock.copy()
    assert route[0] == 6
    flux = dict.fromkeys(EDGES, 0)
    loop = []
    for trip in (route, route[::-1]):
        for a, b in pairwise(trip):
            i, j = (a, b) if (a, b) in flux else (b, a)
            assert stock[a] == 1
            x = swap_term(stock[i], stock[j], flux[i, j])
            assert x.amplitude == 1
            stock[i], stock[j], flux[i, j] = x.left, x.right, x.flux
            divergence = np.eye(10, dtype=int)[6]
            for (u, v), e in flux.items():
                divergence[u] += e
                divergence[v] -= e
            assert np.array_equal(divergence, [CHARGE_THIRDS[c] for c in stock])
        loop.append(list(flux.values()))
    assert stock == initial and not any(flux.values())
    return loop[0]


def private_frames(private):
    if not private:
        return np.broadcast_to(np.eye(3, dtype=complex), (10, 3, 3))
    # An independent change of basis at each holder, not a physical pulse.
    f = np.fft.fft(np.eye(3)) / sqrt(3)
    return np.stack(
        [
            np.linalg.matrix_power(f @ np.diag(np.exp(1j * np.sqrt([2, 3, 5]))), j + 1)
            for j in range(10)
        ]
    )


def adj(x):
    return x.conj().swapaxes(-1, -2)


def transport(frames, route):
    m = np.eye(3, dtype=complex)
    for a, b in pairwise(route):
        m = (frames[b] @ adj(frames[a])) @ m
    return m


def mouth_rays(ports, private=True):
    frames = private_frames(private)
    p = charts.booked_generators()[:, :3, :3]
    # Only local orthogonality is used for the companion filter.
    overlaps = np.einsum("aij,bji->ab", p, p).real
    assert np.all((abs(overlaps) < 1e-12).sum(1) == 1)
    opp = overlaps.argmin(1)
    rays = []
    for side in (True, False):
        for a, b in EDGES:
            i, j = (a, b) if (a in A) == side else (b, a)
            slot = ports[i, j]
            z = frames[i] @ p[[slot, opp[slot]]] @ adj(frames[i])
            v = transport(frames, path(i, HUB))
            rays.append(v @ z @ adj(v))
    return np.array(rays), frames[HUB]


def compare(x, y):
    """Equiprobable local ray and companion. Score that sign times the response."""
    f = np.einsum("...aij,...bji->...ab", x, y).real
    return (f[..., 0, 0] - f[..., 1, 0] - f[..., 0, 1] + f[..., 1, 1]) / 2


def chirality(rays):
    x, y, z = rays[list(FIRST)]
    out = []
    for t in (pi / 2, pi / 4):
        row = []
        for s in (1, -1):
            u = (
                np.eye(3)
                + (np.exp(1j * s * t) - 1) * y[0]
                + (np.exp(-1j * s * t) - 1) * y[1]
            )
            row.append(float(compare(u @ x @ adj(u), z)))
        out.append(row)
    means = np.round(out, 12)
    grad = float(np.array([1 - sqrt(2), 2]) @ (means[:, 0] - means[:, 1]) / 2)
    return {"means": means.tolist(), "derivative": grad}


def rotations():
    bank = {}
    for perm, word, u in charts.lifts():
        if perm not in bank or len(word) < len(bank[perm][0]):
            bank[perm] = word, u[:3, :3]
    assert len(bank) == 60
    return sorted(bank.values(), key=lambda x: (len(x[0]), x[0]))


def align(rays, frame):
    a, b = rays[:10], rays[10:]
    words, rot = zip(*rotations(), strict=True)
    local = frame @ np.stack(rot) @ adj(frame)
    fit = list(FIRST[:2])
    transformed = local[:, None, None] @ a[fit] @ adj(local[:, None, None])
    scores = compare(transformed, b[fit]).round(12)
    answers = {}
    for label, sgn in [("equal", 1), ("opposite", -1)]:
        accept = (sgn * scores > 0.8).all(1)
        assert accept.sum() == 1
        pick = int(accept.argmax())
        answers[label] = {
            "word_at_3": list(words[pick]),
            "all_links": compare(local[pick] @ a @ adj(local[pick]), b)
            .round(12)
            .tolist(),
        }
    return {**answers, "trials_34_3X": scores.tolist()}


def paths():
    x = np.zeros((10, 10), int)
    for k, (i, j) in enumerate(EDGES[:-1]):
        x[j] = x[i]
        x[j, k] = 1
    return x


def metric(table, side):
    # A directed measurement uses one end. Reverse the sign if it is the arrival.
    selected = np.arange(10) + 10 * np.array(side, int)
    flips = np.array([1 if i in A else -1 for i, j in EDGES]) * (
        1 - 2 * np.array(side, int)
    )
    g = table[np.ix_(selected, selected)] * flips[:, None] * flips
    x = paths()
    delta = x[9] - x[7]
    delta[9] = -1
    z = x @ g @ x.T
    m = np.diag(z)
    dist = m[:, None] + m[None, :] - 2 * z
    assert np.allclose(np.diag(g), 1, atol=1e-12)
    return g, dist, float(delta @ g @ delta)


def return_test(rays, ports, private):
    frames = private_frames(private)
    vec = rays[list(FIRST), 0]
    trip = [2, 3, 4, 9, 7, 1, 2]
    walk = transport(frames, trip)
    with_vertex = walk @ frames[2] @ charts.vertex(ports[2, 3])[:3, :3] @ adj(frames[2])

    def survival(u):
        s = u @ vec @ adj(u)
        return np.einsum("aij,aji->a", s, vec).real.round(12).tolist()

    cross = np.einsum("aij,bji->ab", vec, vec).real[np.triu_indices(3, 1)]
    assert min(cross) > 0.07 and max(cross) < 0.08
    assert min(survival(walk)) == 1.0
    assert min(survival(with_vertex)) < 0.9
    return {
        "path": "".join(NAMES[i] for i in trip),
        "cross_pass": cross.round(12).tolist(),
        "returned": survival(walk),
        "extra_vertex_34": survival(with_vertex),
    }


def shortest(rays, frame):
    # Only the two calibration pairs are read. Explore local vertex words
    # using the native turn at this one hub as the primitive.
    generators = [frame @ charts.vertex(j)[:3, :3] @ adj(frame) for j in range(12)]
    a = rays[list(FIRST[:2])]
    b = rays[np.array(FIRST[:2]) + 10]
    found = OrderedDict([((), np.eye(3))])
    seen = set()
    candidates = []
    while found:
        word, u = found.popitem(last=False)
        key = tuple(np.round(u, 9).ravel())
        if key in seen:
            continue
        seen.add(key)
        if np.min(compare(u @ a @ adj(u), b)) > 0.8:
            candidates.append(word)
        for j, h in enumerate(generators):
            found[(*word, j)] = h @ u
    assert len(seen) == 60 and len(candidates) == 1
    return list(candidates[0])


def make(mounted=False, private=True):
    src, names, ports = wiring(mounted)
    rays, frame = mouth_rays(ports, private)
    table = compare(rays[:, None], rays[None, :]).round(12)
    matched = align(rays, frame)
    ga, da, ca = metric(table, [0] * 10)
    gb, db, cb = metric(table, [1] * 10)
    _, raw, bad = metric(table, [int(i not in A) for i, j in EDGES])
    assert np.array_equal(ga, gb) and np.array_equal(da, db)
    quick = shortest(rays, frame)
    u = np.eye(3)
    for j in quick:
        u = charts.vertex(j)[:3, :3] @ u
    u = frame @ u @ adj(frame)
    np.testing.assert_allclose(u @ rays[:10] @ adj(u), rays[10:], atol=1e-12, rtol=0)
    assert abs(ca) + abs(cb) < 1e-10 and bad > 1
    assert np.min(matched["equal"]["all_links"]) == 1
    # Test routes with real charge bookkeeping. Use detours to the
    # common hub for the word and a local filter at the target.
    for i in range(10):
        for j in range(10):
            exchange(path(6, i) + path(i, HUB)[1:] + path(HUB, j)[1:])
    circuit = exchange(path(6, HUB) + [3, 4, 9, 7, 1, 2])
    return {
        "source": src,
        "names": dict(zip(NAMES, names, strict=True)),
        "scope": "Calculated booked comparisons on fresh balanced copies. Local sign bases, common repeatable transport and matched endpoints. Prospective sampling only.",
        "edges": [NAMES[i] + NAMES[j] for i, j in EDGES],
        "side_A": [NAMES[i] for i in A],
        "trials_per_mean": N,
        "allowance": EPS,
        "oriented_mouth_table": table.tolist(),
        "calibration": matched,
        "handedness": [chirality(rays[:10]), chirality(rays[10:])],
        "common_gram": ga.tolist(),
        "squares": da.tolist(),
        "raw_source_differences": [
            NAMES[i] + NAMES[j]
            for i in range(10)
            for j in range(i + 1, 10)
            if abs(raw[i, j] - da[i, j]) > 1e-10
        ],
        "raw_tree_YZ": float(raw[7, 9]),
        "raw_closure_error_squared": bad,
        "loop_flux_from_X": circuit,
        "loop": return_test(rays, ports, private),
        "shortest_vertex_word": quick,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", action="store_true")
    print(json.dumps(make(parser.parse_args().mounted), indent=1))
