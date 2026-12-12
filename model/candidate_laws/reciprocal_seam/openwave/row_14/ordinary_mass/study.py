"""Ground work of four identified releases using two local clocks and three waits."""

from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys

import networkx as nx
import numpy as np

from ....electric import CHARGE_THIRDS as Q, repair_terms
from ...row_13.field_tags import study as tags

HERE = Path(__file__).resolve().parent
BIRTH = ((51, 50), (48, 44))
WAITS = (12, 240, 4800)
KEYS = ("LL", "LU", "UL", "UU")


def real(x):
    return round(float(x), 10)


def records(tips, edges, graph, D, m):
    """Trace every strict column and identify all groups without knowing the probe."""
    words = tags.colour_arms()[0]
    pairs = []
    for i, j in combinations(range(6), 2):
        s = list(range(6))
        s[i], s[j] = s[j], s[i]
        if tags.odd(words, s) == "1":
            pairs.append([tips[i], tips[j]])
    assert len(pairs) == 3 and all(
        tags.odd(words, p) == "1" for p in ((2, 3, 0, 1, 4, 5), (0, 1, 4, 5, 2, 3))
    )
    valid = []
    for a, b, c, p in permutations((48, 50, 51, 44)):
        assignment = [[x, *pair] for x, pair in zip([a, b, c], pairs, strict=True)]
        if all(nx.is_connected(graph.subgraph(row)) for row in assignment):
            valid.append((assignment, p))
    ((groups, probe),) = valid
    assert probe == 44 and [v[0] for v in groups] == [51, 48, 50]
    core = sum(groups, [])
    assert nx.is_connected(graph.subgraph(core))
    q0 = np.zeros(80, object)
    q0[list(tips)] = 1
    q0[[51, 48]] = -3
    e = D.T @ m.exact @ q0
    counts = dict.fromkeys(KEYS, 0)
    reports = {}
    for word, sign in words.items():
        for order in permutations(BIRTH):
            for cols in product(repair_terms(6, 0), repeat=2):
                stock = [0] * 80
                stock[51] = stock[48] = 6
                for i, j in zip(tips, word, strict=True):
                    stock[i] = j
                J = np.zeros(len(edges), int)
                weight = int(sign)
                for k, ((a, b), term) in enumerate(zip(order, cols, strict=True)):
                    assert {
                        (u, v)
                        for u in (51, 48)
                        if stock[u] == 6
                        for v in graph[u]
                        if not stock[v]
                    } == set(order[k:])
                    stock[a], stock[b] = term.left, term.right
                    J[edges.index((b, a))] = -term.flux
                    weight *= int(2 * term.amplitude)
                assert all(stock[i] == word[k] for k, i in enumerate(tips))
                key = "".join("L" if stock[u] == 5 else "U" for u in (51, 48))
                assert weight == (-1) ** key.count("L") * sign
                counts[key] += 1
                q = np.asarray([Q[x] for x in stock], object)
                assert set(np.flatnonzero(stock)) == set(core + [probe])
                assert np.array_equal(D @ (e + m.den * J.astype(object)), m.den * q)
                f, g = reports.setdefault(key, (q, J))
                assert np.array_equal(f, q) and np.array_equal(g, J)
    assert set(counts.values()) == {384}
    return groups, core, e, reports


def decode(z):
    """No input prices or frequencies. |angle error| <= .14 against stationary term."""
    angle = 0.0
    history = []
    for n, w in zip(WAITS, z, strict=True):
        if abs(w) < 0.75:
            raise ValueError("no calibrated visibility")
        predicted = angle * n
        measured = np.angle(w)
        phase = measured + 2 * np.pi * round((predicted - measured) / (2 * np.pi))
        if abs(phase - predicted) > 2.95:
            raise ValueError("clock mismatch")
        angle = phase / n
        history.append(real(-6 * angle))
    return history


def readout(field, reports, steady):
    """Two local dressed outputs. Recover amplitudes by sign products."""
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    L = np.diag([1, 0])
    pairs = ((L, X), (L, Y), (X, L), (Y, L), (X, X), (Y, Y), (X, Y), (Y, X))
    obs = np.array([np.kron(a, b) for a, b in pairs])
    z = []
    means = []
    writes = np.array([v @ field.write.T for q, v in (reports[k] for k in KEYS)])
    assert np.max(np.sum(abs(writes) ** 2, axis=1)) < 0.13
    delta = np.array([float(steady[k] - steady["LL"]) for k in KEYS])
    assert np.max(abs(delta)) < 1.2
    for n in (1, *WAITS):
        rot = field.phase**n
        d = (rot - 1) * writes
        phase = -n * delta / 6 + abs(writes) ** 2 @ rot.imag
        terms = np.exp(1j * phase - np.sum(abs(d) ** 2, axis=1) / 2)
        rho = (np.outer(terms, terms.conj()) * np.exp(d @ d.conj().T)) / 4
        assert np.allclose(np.diag(rho), 0.25)
        s = np.einsum("ijk,kj->i", obs, rho).real
        data = [
            2 * (s[0] + 1j * s[1]),
            2 * (s[2] + 1j * s[3]),
            s[4] - s[5] + 1j * (s[6] + s[7]),
        ]
        assert np.max(abs(terms[1:] - data)) < 1e-12
        z.append(data)
        means.append([real(x) for x in s])
    estimates = {}
    for k, w in zip(KEYS[1:], np.array(z).T, strict=True):
        h = decode(w[1:])
        assert abs(h[-1] - float(steady[k] - steady["LL"])) < 0.000175
        estimates[k] = dict(first=real(-6 * np.angle(w[0])), recovered=h)
    return dict(
        signs=means,
        versus_LL=estimates,
        least_visibility=real(np.min(abs(np.array(z)))),
    )


def material(edges, tips, reports):
    """The stationary material comparison on sharp copies, in exchange gaps."""
    words = tags.colour_arms()[0]
    odds = {}
    walls = []
    for key in KEYS:
        q, _ = reports[key]
        arms = {}
        for word, s in words.items():
            x = [0] * 80
            for site, label in zip(tips, word, strict=True):
                x[site] = label
            for i, j in BIRTH:
                for site in (i, j):
                    x[site] = 4 if q[site] == 0 else 5
            arms[tuple(x)] = int(s)
        report = []
        for a, b in edges:
            if key == "LL":
                walls.append(8 * int(bool(x[a]) != bool(x[b])))
            swap = 0
            for w, s in arms.items():
                y = list(w)
                y[a], y[b] = y[b], y[a]
                # A nonzero overlap requires equal charge and hence zero link write.
                if arms.get(tuple(y), 0):
                    assert q[a] == q[b]
                swap += s * arms.get(tuple(y), 0)
            report.append(F(48 - swap, 96))
        odds[key] = np.array(report, object)
    assert np.array_equal(odds["LL"] + odds["UL"], odds["LU"] + odds["UU"])
    changing = [
        list(e) for e, v in zip(edges, odds["LU"] - odds["LL"], strict=True) if v
    ]
    assert changing == [[48, 51]]
    assert all(v[edges.index((44, 48))] == F(1, 2) for v in odds.values())
    return dict(
        load=sum(walls),
        odd={k: str(sum(v)) for k, v in odds.items()},
        changing=changing,
    )


def source(t, graph, D, m, field, tip):
    groups, core, e, reports = records((tip, 49, 52, 56, 53, 55), t.seams, graph, D, m)
    scale = 18 * m.den**2
    interior = np.array([u in core and v in core for u, v in t.seams])
    branches = {}
    steady = {}
    fields = {}
    distance = [nx.shortest_path_length(graph, 52, k) for k in core]
    for key in KEYS:
        q, J = reports[key]
        f = fields[key] = D.T @ m.exact @ q
        w = steady[key] = F(int(f @ f), scale)
        initial = e + m.den * J.astype(object)
        total = F(int(initial @ initial), scale)
        radiated = total - w
        assert 0 <= w <= total < 1.2 and radiated < F(26, 100)
        assert abs(2 * field.nu @ (abs(field.write @ J) ** 2) - float(radiated)) < 1e-12
        assert sum(q[core]) == (3 if key[1] == "U" else 0)
        cuts = [
            sum(int(q[j]) for j, h in zip(core, distance, strict=True) if h == r)
            for r in range(1 + max(distance))
        ]
        branches[key] = dict(
            stationary=real(w), whole=real(total), moving=real(radiated), shells=cuts
        )
    comparisons = {}
    for u, v in product(("LL", "UL"), ("LU", "UU")):
        diff = fields[u] ** 2 - fields[v] ** 2
        inside = sum(diff[interior])
        worst = inside + sum(min(x, 0) for x in diff[~interior])
        best = inside + sum(max(x, 0) for x in diff[~interior])
        a, b = (np.array(fields[k][~interior] / m.den, float) for k in (u, v))
        alt = np.linalg.eigvalsh(np.outer(a, a) - np.outer(b, b))[0] / 18
        comparisons[u + "-" + v] = dict(
            full=real(steady[u] - steady[v]),
            inside=real(F(inside, scale)),
            least=real(F(worst, scale)),
            most=real(F(best, scale)),
            mixed=real(F(inside, scale) + alt),
        )
    mean = sum(fields[k] ** 2 * (1 if k[1] == "L" else -1) for k in KEYS)
    weighted = F(
        sum(mean[interior]) + sum(min(x, 0) for x in mean[~interior]), 2 * scale
    )
    # One common exterior measurement on every branch, allowing cross terms.
    H = np.zeros((sum(~interior), sum(~interior)))
    for k in KEYS:
        v = np.asarray(fields[k][~interior] / m.den, float)
        H += np.outer(v, v) * (1 if k[1] == "L" else -1) / 36
    mixed = float(F(sum(mean[interior]), 2 * scale)) + np.linalg.eigvalsh(H)[0]
    assert mixed < 0
    meter = material(t.seams, (tip, 49, 52, 56, 53, 55), reports)
    echo = readout(field, reports, steady)
    for k, v in echo["versus_LL"].items():
        assert abs(v["first"] + branches["LL"]["whole"] - branches[k]["whole"]) < 1e-8
    return dict(
        groups=groups,
        branches=branches,
        comparisons=comparisons,
        mean=dict(
            full=real(F(sum(mean), 2 * scale)), least=real(weighted), mixed=real(mixed)
        ),
        material=meter,
        echo=echo,
    )


def run(mounted=False):
    t, c, a, div, _, sha = tags.loc.src.chart(1, mounted)
    field = tags.loc.Field(c.toarray(), a, t.seams, 1)
    assert min(field.nu) > 1
    graph = nx.Graph(t.seams)
    D = div.toarray().astype(int).astype(object)
    m = tags.Meter(graph)
    result, control = [source(t, graph, D, m, field, i) for i in (46, 69)]
    cmp = list(result["comparisons"].values())
    assert min(row["least"] for row in cmp) > 0.000583
    assert min(row["full"] for row in cmp) > 0.018215
    assert control["comparisons"]["UL-UU"]["full"] < 0
    return dict(
        release="20261203-electric-seams-v1",
        manifest_sha256=tags.loc.src.PINS[0],
        archive_sha256=sha,
        openings=[list(a) for a in BIRTH],
        probe=44,
        pattern_probability="1/4",
        waits=[1, *WAITS],
        source=result,
        control=control,
    )


if __name__ == "__main__":
    out = json.dumps(run("--archive" in sys.argv), indent=2) + "\n"
    target = HERE / "result.json"
    if "--write" in sys.argv:
        target.write_text(out)
    assert target.read_text() == out
    print("Two opening orders, four ground prices and terminal signs replayed.")
