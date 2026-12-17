"""Joint inference of blind electric fields and link prices from observer 0 alone."""

import json
from collections import Counter
from itertools import pairwise
from math import cos, hypot, sin
from pathlib import Path

import networkx as nx
import numpy as np
from flint import arb, ctx
from scipy.linalg import expm

from ... import dynamics
from ..world import eligibility, stress
from ..world.frames import admit
from . import return_kernel as kernel

OUT = Path(__file__).with_suffix(".json")
SOURCE = 1118
PROBES = {0: (2, 1), 3: (5, 4), 4: (5, 1), -4: (1, 5)}
EXTRA = [(6, 6, 6), (6, 6, -10), (6, 6, 14)]


def paths():
    """A separate isolated preparation for each shortest outward three-link path."""
    reg = names, edges, _ = stress.panel()
    words = eligibility.groups(reg)
    survey = json.loads((kernel.compare.HERE / "survey.json").read_bytes())
    assert len(words) == 432 and survey["manifest"] == kernel.compare.PIN
    origin = names.index(SOURCE)
    graph = nx.Graph(edges)
    index = {frozenset(e): i for i, e in enumerate(edges)}
    row = survey["distance"][survey["sites"].index(SOURCE)]
    for leaf in range(len(names)):
        if row[survey["sites"].index(names[leaf])] != 3:
            continue
        for path in sorted(nx.all_shortest_paths(graph, origin, leaf)):
            assert [row[survey["sites"].index(names[x])] for x in path] == [0, 1, 2, 3]
            homes = [stress.BASE + names[x] for x in path]
            admit(homes)
            tags = [index[frozenset(e)] for e in pairwise(path)]
            signs = [
                1 if edges[i] == e else -1
                for i, e in zip(tags, pairwise(path), strict=True)
            ]
            counts = Counter(
                tuple(f[i] * s for i, s in zip(tags, signs, strict=True)) for f in words
            )
            yield homes, tags, counts


def observe(homes, tags, field, j):
    """Isolate the path. Keep all attempts in every stop probability."""
    route = [sorted(homes).index(h) for h in homes]
    seq = sorted(range(3), key=tags.__getitem__)
    edges = [(route[i], route[i + 1]) for i in seq]
    values = [field[i] for i in seq]
    tag, background = PROBES[j]
    assert dynamics.Q[background] - dynamics.Q[tag] == j
    stocks = [background] * 4
    stocks[route[0]] = tag
    [((w, e, t), z)] = dynamics.primary(stocks, edges, values).items()
    assert list(w) == stocks and list(e) == values and z == 1
    assert all(r[2:] == (1, 1, None) for r in t)
    sec = dynamics.Sector(edges, dict(enumerate(w)), e)
    U = np.eye(4)
    for layer in sec.layers:
        U = expm(-1j * sec._generator(layer)) @ U
    if j == -4:
        return float(abs(sec.evolve(4 * len(sec.layers))[0]) ** 2)
    return [kernel.rate(U, *args) for args in kernel.QUESTIONS[:6]]


def magnitude(g, p):
    """Enclose the nonnegative detuning using monotonicity before the first zero."""
    if not (p > (g / arb.pi()) ** 2 and p > 0):
        raise ValueError("Cannot exclude a higher sine lobe")

    # sinc decreases on [0, pi]. Bound (sinc w)^2 by the two sides of p/g^2.
    def root(target, upper):
        lo, hi = arb(0), arb(4)
        for _ in range(48):
            mid = (lo + hi) / 2
            response = (mid.sin() / mid) ** 2 if mid < arb.pi() else arb(0)
            if response > target or (upper and not response < target):
                lo = mid
            else:
                hi = mid
        return hi if upper else lo

    ratio = p / g**2
    # Endpoint intervals must include both sides of the inverse.
    w = root(ratio.upper(), False).union(root(ratio.lower(), True))
    square = w**2 - g**2
    if square < 0:
        raise ValueError("Impossible transmission")
    return square.nonnegative_part().sqrt()


def invert(inputs, error=0):
    """Read three independent g, chi, E from C histories. No field menu."""
    hops = [kernel.peel(r, error) for r in inputs]
    answer = []
    for neutral, a, b in zip(*hops, strict=True):
        g = neutral.sqrt().asin()
        u, v = magnitude(g, a) / 3, magnitude(g, b) / 4
        slope = 2 * (v - u)
        if 0 in slope:
            raise ValueError("Unresolved price")
        electric = v / slope - 2
        field = electric.unique_fmpz()
        if field is None:
            raise ValueError("Field not identified")
        # Once the integer is known, use both amplitudes to tighten the price.
        E = int(field)
        chi = abs(slope).intersection(u / abs(arb(E) + arb(3) / 2))
        if E != -2:
            chi = chi.intersection(v / abs(E + 2))
        answer.append((g, chi, E))
    return answer


def forecast(tags, identified, j=-4, *, active_only=False):
    """Uninterrupted fourth C visit from independent link coefficients."""
    jumps = [float(chi) * j * (2 * e + j) for _, chi, e in identified]
    vector = np.array([1, 0, 0, 0], dtype=complex)
    if min(tags) < tags[1] < max(tags):
        layers = [(i,) for i in sorted(range(3), key=tags.__getitem__)]
    else:
        layers = [(0, 2), (1,)] if tags[1] == max(tags) else [(1,), (0, 2)]
    for layer in layers * 4:
        v = vector.copy()
        costs = np.cumsum(
            [0]
            + [d if not active_only or k in layer else 0 for k, d in enumerate(jumps)]
        )
        vector *= np.exp(-1j * costs)
        for i in layer:
            g = float(identified[i][0])
            d = jumps[i] / 2
            w = hypot(d, g)
            h = np.array([[-d, -g], [-g, d]])
            block = cos(w) * np.eye(2) - 1j * sin(w) * h / w
            vector[i : i + 2] = np.exp(-1j * (costs[i] + d + g)) * block @ v[i : i + 2]
    return float(abs(vector[0]) ** 2)


def report():
    panels = []
    with ctx.workprec(128):
        for homes, tags, counts in paths():
            settings = sorted(counts)
            if tags == [10, 12, 15]:
                settings += EXTRA
            cells = []
            for f in settings:
                inputs = [observe(homes, tags, f, j) for j in (0, 3, 4)]
                # Printed probabilities are the inputs, with a small rounding budget.
                inputs = [[round(x, 14) for x in row] for row in inputs]
                fit = invert(inputs, 1e-13)
                assert tuple(e for _, _, e in fit) == f
                cells.append(
                    {
                        "outward": f,
                        "profiles": counts[f],
                        "C_inputs": inputs,
                        "C_prediction": round(forecast(tags, fit), 10),
                        "active_only": round(forecast(tags, fit, active_only=True), 10),
                        "C_held": round(observe(homes, tags, f, -4), 10),
                    }
                )
            panels.append({"homes": homes, "contacts": tags, "cases": cells})
    return {"manifest": kernel.compare.PIN, "C_deficits": [0, 3, 4], "panels": panels}


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
