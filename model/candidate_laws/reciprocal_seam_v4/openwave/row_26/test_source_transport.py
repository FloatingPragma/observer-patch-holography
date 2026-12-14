import json

import numpy as np
from sympy import Matrix

from . import source_transport as m
from .history_check import compare


def test_late_arrival_and_unread_mark():
    data = json.loads(m.OUT.read_bytes())
    compare(
        m.read(),
        data,
        (
            "local",
            "odd",
            "branches",
            "current",
            "repeat",
            "price",
            "position",
            "active",
            "score",
        ),
    )
    a, b, c = (data["cases"][name] for name in ("minus", "plus", "marked"))
    for key in a:
        assert (
            np.max(abs(np.array(a[key]) + np.array(b[key]) - 2 * np.array(c[key]))) <= 1
        )
    assert a["repeat"][:4] == b["repeat"][:4]
    assert [v["repeat"][4][0] for v in (a, b, c)] == [
        5921875000,
        6921875000,
        6421875000,
    ]
    assert [v["price"] for v in (a, b, c)] == [
        [w * m.UNIT // 5] * 5 for w in (17, 13, 15)
    ]
    assert np.array_equal(
        np.array(a["local"]) - b["local"], 8_000_000_000 * np.eye(5, dtype=int)[:, ::-1]
    )
    assert np.array_equal(
        np.array(a["current"]) - b["current"],
        -8_000_000_000 * np.eye(4, dtype=int)[:, ::-1],
    )


def test_whole_colour_space_current_and_shortest_weighted_window():
    # Dyadic complex entries. No tolerance. All 243 columns, both starting layers.
    ident = np.eye(243)
    p = [(ident - m.src.o.swaps(3)(i, i + 1)) / 2 for i in range(4)]
    t = [ident - (1 + 1j) * a for a in p]
    gates = [t[0] @ t[2], t[1] @ t[3]]
    local = []
    for k in range(2):
        q = [2 * p[0]]
        for i in range(3):
            a = i + (i - k) % 2
            b = 2 * i + 1 - a
            q.append(p[a] + 2 * t[a].conj().T @ p[b] @ t[a])
        local.append(q + [2 * p[3]])
    for k, gate in enumerate(gates):
        expected = local[k].copy()
        for b in range(1 - k, 4, 2):
            left = p[b - 1] if b else 0
            right = p[b + 1] if b < 3 else 0
            expected[b], expected[b + 1] = (
                expected[b + 1] + left - right,
                expected[b] + right - left,
            )
        for old, new in zip(expected, local[1 - k], strict=True):
            assert np.array_equal(gate.conj().T @ new @ gate, old)
        basis = []
        u = ident
        for r in range(5):
            phase = (k + r) % 2
            basis.extend(u.conj().T @ p[j] @ u for j in ([3, 1] if phase else [0, 2]))
            u = gates[phase] @ u
        assert np.array_equal(
            sum(w * a for w, a in zip(m.WINDOW.ravel(), basis, strict=True)),
            sum(local[k]),
        )
        rows = (
            (2, 0, 0, 0, 0, 0, 0, 0, 0, 0),
            (1, -1, -1, 1, 0, 1, 2, 0, 0, 0),
            (-1, 1, 0, 1, 2, 0, 0, 0, 0, 0),
            (0, 1, 2, 0, 0, 0, 0, 0, 0, 0),
            (0, -1, 1, -1, -1, 1, 0, 1, 2, 0),
        )
        for w, target in zip(rows, local[k][:: 1 - 2 * k], strict=True):
            assert np.array_equal(
                sum(h * v for h, v in zip(w, basis, strict=True)), target
            )
        # Even the restricted one-marker subspace forces the ten weights.
        ix = np.ix_(3 ** np.arange(5), 3 ** np.arange(5))
        mat = 512 * np.array([a[ix].ravel() for a in basis])
        assert np.array_equal(mat, mat.round())
        assert Matrix(np.c_[mat.real, mat.imag].astype(int)).rank() == 10


def test_entropy_ceiling_and_overlap_control():
    states, (a, b) = m.src.inputs()
    s, _ = m.src.o.patch.prepare()
    ref = states["reference"]
    trial = m.arrivals()["minus"]
    total = m.read()["cases"]["minus"]["price"][0] / m.UNIT
    baseline = 13 / (1 + 2 * np.exp(s))

    def local_data(i, n):
        u = m.src.o.region(ref, i, n)
        w = m.src.o.region(trial, i, n)
        d, v = np.linalg.eigh(u)
        v = v[:, d > 1e-10]
        d = d[d > 1e-10]
        assert np.linalg.norm(v @ v.conj().T @ w - w) < 1e-12
        slope = -np.log(d) @ np.diag(v.conj().T @ (w - u) @ v).real
        eig = np.linalg.eigvalsh(w)
        e = eig[eig > 1e-12]
        return np.array([slope, slope + e @ np.log(e) - d @ np.log(d)])

    naive = []
    for gate in (a, b):
        triples = sum(local_data(i, 3) for i in range(3))
        overlaps = sum(local_data(i, 2) for i in (1, 2))
        slope, slack = triples - 8 * overlaps / 7
        assert abs(slope - 2 * s * (total - baseline) / 7) < 1e-12
        assert slack >= 5 * overlaps[1] / 14 > 0
        naive.append(triples[0] - overlaps[0])
        trial = gate @ trial @ gate.conj().T
        ref = gate @ ref @ gate.conj().T
    assert abs(naive[1] - naive[0] - s / 140) < 1e-12


def test_bridge_vacancy_and_colour_replay():
    import networkx as nx

    sr = m.src.shared_relays
    source = sr.source
    data = json.loads(m.OUT.read_bytes())
    chart = data["chart"]
    assert chart == sr.preparation(4)
    runs = json.loads((source.RUNS / "manifest.json").read_bytes())["runs"]
    row = next(z for z in runs if z["level"] == 4 and z["seed"] == source.SEED)
    with np.load(source.RUNS / row["archive"]) as z:
        ports, _ = source.native_inputs(z["neighbors"], z["reverse"], z["primary_rows"])
    graph = nx.Graph([(i, j) for i, row in enumerate(ports) for _, j in row])
    assert frozenset((483, 482)) in {frozenset(e) for e in nx.bridges(graph)}
    assert 482 not in chart["positive"] + chart["negative"]
    assert sr.POTENTIAL[4][483] - sr.POTENTIAL[4][482] == 6
    for name, sign in (("minus", -1), ("plus", 1)):
        colour = m.sector_trial(chart, 2, sign)
        assert np.array_equal(
            colour["active"],
            3 * m.UNIT - 4 * np.array(data["cases"][name]["repeat"][:6]),
        )
        assert colour["score"] == data["cases"][name]["price"][:2]
    a, b = data["vacancy"].values()
    assert a["position"] == b["position"]
    assert (b["score"][1] - b["score"][0]) - (
        a["score"][1] - a["score"][0]
    ) > 0.0239 * m.UNIT
