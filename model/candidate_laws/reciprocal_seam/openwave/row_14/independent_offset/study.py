"""Compare the two independent local weak differences without their companions."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import networkx as nx
import numpy as np

from ....electric import CHARGE_THIRDS as Q, repair_terms, swap_term
from ...row_13.isolated_groups import study as src

HERE = Path(__file__).resolve().parent
SINGLE = range(1, 6)
PANEL = ((56, 40), (50, 51), (56, 52, 55, 53, 50))


def rnd(x):
    return round(float(x), 10)


def chart(mounted=False):
    t, c, a, div, _, sha = src.prior.loc.src.chart(1, mounted)
    field = src.prior.loc.Field(c.toarray(), a, t.seams, 1)
    return t, src.prior.Meter(nx.Graph(t.seams)), div.toarray().astype(int), field, sha


def fill(g, fixed):
    """Two of each, keeping every other occupation away from the named sites."""
    pool = sorted(set(g) - set(fixed) - set().union(*(set(g[i]) for i in fixed)))
    word = [fixed.get(i, 0) for i in range(len(g))]
    for k in SINGLE:
        for _ in range(2 - word.count(k)):
            word[pool.pop(0)] = k
    assert Counter(word) == {0: 70, **dict.fromkeys(SINGLE, 2)}
    return word


def support(edges, x):
    return {(i, a) for i, a in enumerate(x) if a} | {
        (u, v, x[u], x[v]) for u, v in edges if x[u] and x[v]
    }


def basis(g):
    """One displacement per independent site or adjacent-pair coefficient."""
    for i, j in nx.bfs_edges(g, 0):
        for k in SINGLE:
            yield i, j, fill(g, {i: k, j: 0})
    for i, j in sorted(g.edges()):
        if len(g[j]) == 1:
            i, j = j, i
        v = min(set(g[j]) - {i})
        assert v not in g[i]
        for a, b in product(SINGLE, repeat=2):
            yield v, j, fill(g, {i: a, j: 0, v: b})


def rank(g, field):
    tree, pairs = nx.Graph(), set()
    minima = []
    for n, (i, j, x) in enumerate(basis(g)):
        assert g.has_edge(i, j)
        J = Q[x[i]]
        A = abs(field.write[:, field.edges.index(tuple(sorted([i, j])))] * J) ** 2
        minima.append(np.exp(A @ (field.phase.real - 1)))
        y = x.copy()
        y[i], y[j] = y[j], y[i]
        diff = support(g.edges, y) ^ support(g.edges, x)
        assert {p for p in diff if len(p) == 2} == {(i, x[i]), (j, x[i])}
        tips = {p for p in diff if len(p) == 4}
        if n < 395:
            assert not tips
            tree.add_edge(i, j)
        else:
            assert len(tips) == 1 and not tips & pairs
            pairs |= tips
    assert nx.is_tree(tree) and len(tree) == 80 and len(pairs) == 2625
    assert min(minima) > 0.90
    # If granted absolute prices, U and 3 colours of each species plus L
    # fix the four constant combinations below. One direction survives.
    probes = np.array(
        [[0, 0, 0, 1, 0], [3, 0, 0, 0, 1], [0, 3, 0, 0, 1], [0, 0, 3, 0, 1]]
    )
    assert not (probes @ Q[1:6]).any() and np.array_equal(
        probes[[1, 2, 3, 0], :4], np.diag([3, 3, 3, 1])
    )
    return dict(
        coefficients=3025,
        site_rank=395,
        pair_rank=len(pairs),
        rank=n + 1,
        least_visibility=rnd(min(minima)),
        granted_rank=n + 5,
    )


def prices(x):
    # In order: nominal, local cancelling terms, interior change only, two offsets.
    h = -50 * int(x[56] == 5 and 1 <= x[52] <= 3)
    outside = -50 * int(x[40] == 5)
    load = len(x) - x.count(0)
    q = sum(Q[k] for k in x)
    return np.array([0, h + outside, h, 1000 * load + 30 * q, 1000 * load - 30 * q])


def probe(t, m, D, field, path):
    i, j = path[0], path[-1]
    fixed = {i: 5, j: 4}
    if i == 56:
        fixed[52] = 1
    if 50 in (i, j):
        fixed[53] = 2
    x = fill(m.graph, fixed)
    y = x.copy()
    J = np.zeros(len(t.seams), int)
    links = list(zip(path, path[1:]))
    for u, v in links + links[-2::-1]:
        a = swap_term(y[u], y[v])
        y[u], y[v] = a.left, a.right
        J[t.seams.index(tuple(sorted([u, v])))] += a.flux * (1 if u < v else -1)
    assert x[55] == y[55] == 0  # A longer pair term is absent on all three probes.
    z = x.copy()
    z[i], z[j] = z[j], z[i]
    assert z == y
    q, r = [np.array([Q[k] for k in w], object) for w in (x, y)]
    assert sum(q) == sum(r) == 0 and np.array_equal(D @ J, r - q)
    e = D.T @ m.exact @ q
    sudden = F(int(2 * e @ J + m.den * int(J @ J)), 18 * m.den)
    steady = F(int(r @ m.exact @ r - q @ m.exact @ q), 18 * m.den)
    A = abs(field.write @ J) ** 2
    assert abs(float(sudden - steady) - 2 * field.nu @ A) < 1e-12
    delta = (prices(x) - prices(y)) / 1000
    Z = np.exp(1j * (delta - float(steady)) / 6 + A @ (field.phase - 1))
    recovered = 6 * np.angle(Z * np.exp(1j * float(sudden) / 6))
    assert max(abs(recovered - delta)) < 1e-12
    return dict(
        path=list(path),
        occupied=[[i, k] for i, k in enumerate(x) if k],
        stationary=rnd(steady),
        sudden=rnd(sudden),
        visibility=rnd(abs(Z[0])),
        signs=[[rnd(w.real), rnd(w.imag)] for w in Z],
        inferred=list(map(rnd, recovered)),
    )


def target(t, m, D, field, layout, old):
    _, records, _ = src.open_source(t, D, m, layout)
    (a, b, x, y), tips = layout
    assert set(m.graph[b]) == {y, tips[1][0 if b == 50 else 1]}
    assert set(m.graph[y]) & ({a, b, x} | set(sum(tips, ()))) == {b}
    steady = {k: F(int(q @ m.exact @ q), 18 * m.den) for k, (q, _) in records.items()}
    assert all(str(w) == old["branches"][k]["price"] for k, w in steady.items())
    result = []
    for first in "LU":
        N, P = first + "L", first + "U"

        def signed(k, outer):
            q = records[k][0]
            occupied = {a, b, x, y} | set(sum(tips, ()))
            labels = [
                {1: 1, -3: 5, 0: 4}[s] if i in occupied else 0 for i, s in enumerate(q)
            ]
            if not outer:
                labels[y] = 0
            return prices(labels)

        local = signed(N, False) - signed(P, False)
        paired = signed(N, True) - signed(P, True)
        assert list(paired) == [0, 0, -50 if b == 56 else 0, 0, 0]
        result.append(
            dict(
                stationary=rnd(steady[N] - steady[P]),
                paired_milli=paired.tolist(),
                nine_milli=local.tolist(),
            )
        )

    def echo(shift):
        w = dict(steady)
        for key, (q, _) in records.items():
            if q[56] == -3 and q[55] == 1:
                w[key] += shift
        # With first letter L, 12 records on the second pair.
        a1, a2 = src.clock.readout(field, records, w)["signs"][1][:2]
        return 2 * complex(a1, a2)

    normal = echo(0)
    longer = echo(F(1, 50))
    diff = float(np.angle(longer / normal) / 2)
    assert abs(diff - (0.02 if b == 56 else 0)) < 1e-9
    return dict(
        held=dict(
            wait=12,
            nominal=[rnd(normal.real), rnd(normal.imag)],
            longer=[rnd(longer.real), rnd(longer.imag)],
            inferred=rnd(diff),
        ),
        openings=[[a, x], [b, y]],
        rows=result,
        signs=src.clock.readout(field, records, steady)["signs"][-1],
    )


def drive():
    """A bare weak drive violates conservation. Compare to its paired version."""
    from ...row_01.regional_moments import calibrated_turns

    commands, _, q = calibrated_turns()
    assert tuple(q) == Q
    u = np.linalg.matrix_power(commands[2], 3)
    assert np.max(abs(abs(u) ** 2 - 0.5)) < 1e-12
    # Ramsey read after subtracting the other phases, at one wait only.
    # X,Y after rotating the analyser to the equator of the incident word.
    pair = np.diag([0, 1, 1, 0]).astype(complex)
    pair[1:3, 1:3] = u
    pair[0, 0] = pair[3, 3] = 1
    qc = np.array(Q[4:6])
    together = np.diag((qc[:, None] + qc).ravel())
    assert np.max(abs(together @ pair - pair @ together)) < 1e-14
    trials = []
    for z in (0.09, -0.09):
        wave = u[:, 0]
        single = wave * np.exp(-1j * z * qc / 18)
        joint = pair[:, 1] * np.exp(-1j * z * np.diag(together) / 18)

        def signal(out):
            return rnd(
                (out[0].conjugate() * out[1] / (wave[0].conjugate() * wave[1])).imag
            )

        trials.append(
            dict(offset=z, external=signal(single), balanced=signal(joint[1:3]))
        )
    return trials


def run(mounted=False):
    t, m, D, f, sha = chart(mounted)
    raw = (src.HERE / "result.json").read_bytes()
    old = json.loads(raw)
    assert (
        sha == old["archive_sha256"]
        and src.prior.loc.src.PINS[0] == old["manifest_sha256"]
    )
    for i, j in product(range(7), repeat=2):
        for op in (*repair_terms(i, j), swap_term(i, j)):
            assert Q[op.left] + Q[op.right] == Q[i] + Q[j]
    targets = [
        target(t, m, D, f, layout, s)
        for layout, s in zip((src.MAIN, src.REVERSE), old["charts"][:2], strict=True)
    ]
    probes = [probe(t, m, D, f, path) for path in PANEL]
    assert min(p["visibility"] for p in probes) > 0.6
    for n in range(2):
        a, b = [z["rows"][n] for z in targets]
        for k, z in enumerate((a, b)):
            assert np.array_equal(
                np.array(probes[k]["inferred"]) * 1000, z["paired_milli"]
            )
        assert np.array_equal(
            np.array(probes[2]["inferred"]) * 1000,
            np.array(a["nine_milli"]) - b["nine_milli"],
        )
    return dict(
        release=old["release"],
        manifest_sha256=old["manifest_sha256"],
        archive_sha256=sha,
        prior_sha256=sha256(raw).hexdigest(),
        seed=2026120113,
        **rank(m.graph, f),
        drive=drive(),
        cases=["native", "cancelled", "inside_only", "plus", "minus"],
        targets=targets,
        probes=probes,
    )


if __name__ == "__main__":
    data = json.dumps(run("--mounted" in sys.argv), indent=2) + "\n"
    path = HERE / "result.json"
    if "--write" in sys.argv:
        path.write_text(data)
    assert path.read_text() == data
    print(data)
