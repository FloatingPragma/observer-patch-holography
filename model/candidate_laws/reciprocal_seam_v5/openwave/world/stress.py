"""Can a terminal tag read the entropy tangent missed by repeated position reports?"""

import json
from collections import defaultdict
from hashlib import sha256
from math import log

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ... import dynamics as law
from .frames import admit, stream

BASE = 1597150000
CATALOGUE = "7ab257139a326d23012a7b8a96458d09ebfa4bfb096f085501513b041b12b696"
MAIN = (6, 15)
CHECK = (0, 6)
LEAF = (0, 3)


def panel():
    raw = (stream.ROOT / "catalogue/central.json").read_bytes()
    assert sha256(raw).hexdigest() == CATALOGUE
    rows = sorted(
        (r for r in json.loads(raw) if r["depth"]),
        key=lambda r: (r["depth"], r["owners"]),
    )
    graph = nx.Graph([tuple(r["owners"]) for r in rows])
    names = sorted(nx.node_connected_component(graph, BASE + 1118))
    admit(names)
    rows = [r for r in rows if r["owners"][0] in names]
    edges = [tuple(names.index(h) for h in r["owners"]) for r in rows]
    assert (len(names), len(edges)) == (15, 16)
    return [n - BASE for n in names], edges, rows


def selected(rows, edges):
    """Condition a fresh primary ensemble on fourteen archived field readings."""
    start = {}
    labels = list(zip(law.LOADS, law.Q, strict=True))
    for r in rows:
        for h, m, q in zip(r["owners"], r["incoming"], r["charges_in"], strict=True):
            start.setdefault(h, labels.index((m, q)))
    initial = [start[h] for h in sorted(start)]
    native = law.primary(initial, edges, [0] * len(edges))
    guards = defaultdict(list)
    for (_, field, tape), amp in native.items():
        if all(v == rows[i]["flux"] for i, v in enumerate(field) if i not in (11, 15)):
            assert abs(2048 * abs(amp) ** 2 - 1) < 1e-12
            guards[field].append(tuple(tape[i][2] for i in (7, 9, 10)))
    return dict(sorted(guards.items(), reverse=True))


def probe(panel, field, omit):
    names, edges, _ = panel
    sender, background = (1104, 1) if omit == LEAF else (1118, 4)
    launch = [5 if h == sender else background for h in names]
    links = [e for k, e in enumerate(edges) if k not in omit]
    electric = [v for k, v in enumerate(field) if k not in omit]
    # A fresh all-single primary. No previous private tape is propagated.
    (((word, values, records), amp),) = law.primary(launch, links, electric).items()
    assert abs(amp) == 1 and list(word) == launch and list(values) == electric
    assert all(pair[2:4] == (1, 1) for pair in records)
    return law.Sector(links, dict(enumerate(word)), values)


def row(sector, receiver):
    """Amplitudes at the leaf by intervening position after one full list."""
    n = len(sector.layers)
    k = next(i for i, word in enumerate(sector.words) if word[receiver] == 5)
    first = sector.evolve(n)
    # Terminal row of the same forward product, starting with the last factor.
    final = np.eye(len(first), dtype=complex)[k]
    for step in reversed(sector.layers):
        final = final @ expm(-1j * sector._generator(step))
    paths = first * final
    return [abs(first[k]) ** 2, abs(paths.sum()) ** 2, abs(paths) @ abs(paths)]


def report():
    reg = panel()
    names, edges, rows = reg
    cell = selected(rows, edges)
    work = np.array([sum(v * v for v in f) / 18 for f in cell])
    j = np.array([-f[11] / 3 for f in cell])
    ref = np.array([len(g) for g in cell.values()]) / 14
    # The independent leaf has one initial contact and 13 further visits.
    leaf = [probe(reg, f, LEAF) for f in cell]
    hold = np.array([abs(s.evolve(14 * len(s.layers))[0]) ** 2 for s in leaf])
    x = np.linalg.solve([np.ones(4), work, hold, j], [0, 0, 0, 1])
    assert np.all(ref > abs(x) / 64)
    out = {
        "reference": ref.tolist(),
        "direction": x.tolist(),
        "leaf": float(hold @ ref),
    }
    for key, omit in (("main", MAIN), ("check", CHECK)):
        readings = np.array([row(probe(reg, f, omit), names.index(796)) for f in cell])
        delta = x @ readings / 32
        out[key] = {
            "first_second_marked": readings.tolist(),
            "pair_delta": delta.tolist(),
            "required_eta_dA_per_dP": float(-log(4 / 3) / (32 * delta[1])),
        }
    return out


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
