"""Common stock and field comparison from the same closed tours.

Uses scrambled counts, shared circuit names and local phase readings only.
"""

import json
from cmath import phase
from math import exp, sqrt

import networkx as nx
import numpy as np

from . import (
    clock_triangle as ct,
)
from . import (
    compass_map as cm,
)
from . import (
    joint_plan as jp,
)
from . import (
    local_axes as la,
)
from .registration import HERE, digest

INPUT = HERE / "seam_ruler_signs.json"
ERR = 2e-5
U = (1, 0)
V = (0, 1)
O = (0, 0)
D = [U, V, (1, -1), (-1, 0), (0, -1), (-1, 1)]


def survey(data, home):
    stocks = {
        k: cm.stock(row["counts"], row["channels"]) for k, row in data["stocks"].items()
    }
    graph = nx.Graph()
    maps = {}
    for c in data["contacts"]:
        a, b = c["launch"], c["responds"]
        p = np.array(la.match(c["bins"])[0])
        for i, row in enumerate(c["bins"]):
            for j, x in enumerate(row):
                if la.sign(x) * (1 - 2 * int(p[i] == j)) < 0.4:
                    raise ValueError("Held colour")
        slot = c["slot"]
        maps[a, b] = (slot, p)
        maps[b, a] = (p[slot], np.argsort(p))
        graph.add_edge(a, b)
    frames = {home: np.eye(3, dtype=int)}
    words = {home: np.zeros(3, dtype=int)}
    for a, b in nx.bfs_edges(graph, home):
        s, p = maps[a, b]
        frames[b] = -frames[a][np.argsort(p)]
        words[b] = words[a] + frames[a][s]
    assert len(words) == len(stocks) == 32 and len(maps) == 82
    for (a, b), (s, p) in maps.items():
        if np.any(words[b] != words[a] + frames[a][s]) or np.any(
            frames[b][p] != -frames[a]
        ):
            raise ValueError("Inconsistent circuit")
    gram = np.array(stocks[home]["gram"])
    assert all(
        np.max(abs(frames[k] @ gram @ frames[k].T - row["gram"])) < 2 * cm.GRAM
        for k, row in stocks.items()
    )
    return graph, words, gram


def field(pair):
    x = complex(*[2 * i / cm.N - 1 for i in pair])
    if abs(x) < 0.8 or abs(phase(x)) > 1:
        raise ValueError("Visibility or phase")
    return x


def decode(m):
    cal = m["calibration"]
    durations = jp.units(cal)["idle"]
    zero, one = cal["passive"]
    step = ct.difference(one, zero)
    samples = {}
    for tag in m["series"]:
        bounds = ct.difference(tag["clock"], zero) / step
        candidates = [j for j in range(4) if bounds.lo <= j <= bounds.hi]
        if len(candidates) != 1 or candidates[0] in samples:
            raise ValueError("Clock comparison")
        ref = field(tag["blank"])
        pulses = []
        for pp, mm in tag["circuits"]:
            p, q = field(pp), field(mm)
            if abs(phase(p * q / ref**2)) > 7e-6:
                raise ValueError("Reversal")
            pulses.append(phase(p / q) / 2)
        samples[candidates[0]] = pulses
    y = np.array([samples[i] for i in range(4)])
    gain = np.ptp(y[0]) / 2
    if gain < 0.105 or abs(y).max() > 1.1 * gain:
        raise ValueError("Unresolved gain")
    return y / gain, gain, durations


def layout(graph, words, tours, y):
    def centre(path):
        if not all(
            graph.has_edge(a, b) for a, b in zip(path, path[1:] + path[:1], strict=True)
        ):
            raise ValueError("Unknown circuit")
        return sum(words[k] for k in path)

    z = np.stack([centre(p) for p in tours])
    z -= z[np.argmax(y)].copy()
    u = z[np.argmin(y)]
    v = next(r for r in z if abs(r).sum() == abs(r - u).sum() == 12)
    basis = np.stack([u, v]) // 6
    x = np.rint(z @ np.linalg.pinv(basis) / 6).astype(int)
    keys = [tuple(map(int, q)) for q in x]
    if np.any(6 * x @ basis != z) or set(keys) != set(D) | {(1 + i, j) for i, j in D}:
        raise ValueError("Unresolved baselines")
    return keys, basis


def shifted(x, u):
    return x[0] - u[0], x[1] - u[1]


def inverse(y, keys):
    # The negative receiver difference is a first difference along U.
    k = {}
    row = dict(zip(keys, y, strict=True))
    for t in sorted(keys):
        k[t] = row[t] + k.get(shifted(t, U), 0.0)
    if any(abs(v) > 4 * ERR for t, v in k.items() if t not in D + [O]):
        raise ValueError("Off stencil")
    return sum(k[t] * np.outer(t, t) for t in D) / 2, k


def weights(B, w):
    # The optical quadratic must be proportional to inverse stock Gram.
    # w measures just the U tap. Nothing here measures V or U-V.
    a, b = B[0]
    c = B[1, 1]
    return np.array([w, w * (a - b) / (c - b), w * b / (c - b)])


def predict(keys, taps):
    total = 2 * sum(taps)
    f = {O: 1, U: -1}
    prev = f.copy()
    out = []
    for _ in range(4):
        out.append([f.get(t, 0.0) for t in keys])
        support = {shifted(r, d) for r in f for d in [O, *D]}
        prev, f = (
            f,
            {
                r: (2 - total) * f.get(r, 0.0)
                - prev.get(r, 0.0)
                + sum(taps[i % 3] * f.get(shifted(r, d), 0.0) for i, d in enumerate(D))
                for r in support
            },
        )
    return np.array(out)


def compare(data, m):
    graph, words, gram = survey(data["survey"], m["home"])
    y, gain, dt = decode(m)
    keys, P = layout(graph, words, data["tours"], y[0])
    w = y[1, keys.index((-1, 0))]
    G = P @ gram @ P.T
    template = predict(keys, weights(G, w))
    exact = predict(keys, [1 / 9] * 3)
    H, k = inverse(y[1], keys)
    dev = abs(y - template).max(axis=1)
    delta = y - exact
    if np.max(abs(delta[:3])) > ERR:
        raise ValueError("Regular two-advance forecast")
    prod = H @ G
    csq = np.trace(prod) / 2
    norm = lambda x: float(np.linalg.norm(x, ord=np.inf))
    # Entries of P are differences of two material arms. Each
    # coefficient uses at most four measured differences.
    ge = 8 * cm.GRAM
    he = 16 * ERR
    e = norm(H) * ge + he * (norm(G) + ge)

    def mismatch(B):
        mat = H @ B
        return norm(mat - np.eye(2) * np.trace(mat) / 2)

    def altered(L):
        return P @ np.diag(L) @ gram @ np.diag(L) @ P.T

    assert mismatch(G) < 2 * e and mismatch(altered([1, 1.1, 1])) > 10 * e
    speed = [sqrt(csq - e), sqrt(csq + e)]
    stretched = altered([1, 1.1, 1])
    return {
        "home": m["home"],
        "passive_duration": dt,
        "gain": gain,
        "stock": gram.tolist(),
        "dual_basis": P.tolist(),
        "launch_sites": keys,
        "baselines": G.tolist(),
        "responses": y.tolist(),
        "initial_tap": w,
        "one_tap_max_residual": dev.tolist(),
        "stretched_first": float(
            max(abs(y[1] - predict(keys, weights(stretched, w))[1]))
        ),
        "regular_residual": abs(delta).max(axis=1).tolist(),
        "third_resolved": [i for i, r in enumerate(delta[3]) if abs(r) > ERR],
        "first_stencil": [[p, float(v)] for p, v in k.items()],
        "symbol_quadratic": H.tolist(),
        "optical_gram": np.linalg.inv(H).tolist(),
        "speed_squared_allowance": e,
        "speed_per_mark": speed,
        "speed_per_passive": [speed[0] / dt[1], speed[1] / dt[0]],
        "mismatch": mismatch(G),
        "stretch_mismatch": mismatch(altered([1, 1.1, 1])),
        "double_length": sqrt(np.trace(H @ altered([2] * 3)) / 2),
    }


def main():
    data = json.loads(INPUT.read_bytes())
    a, b = [compare(data, m) for m in data["receivers"]]
    reverse = abs(np.array(a["responses"]) + b["responses"]).max()
    assert reverse < 2 * ERR and data["trials"] == cm.N
    print(
        json.dumps(
            {
                "sha256": digest(INPUT),
                "manifest_sha256": data["manifest_sha256"],
                "registration_sha256": data["registration_sha256"],
                "reverse": reverse,
                "count_union_bound": 2 * 20000 * exp(-2 * cm.N * (jp.EPS - 1e-12) ** 2),
                "radius": ERR,
                "estimates": [a, b],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
