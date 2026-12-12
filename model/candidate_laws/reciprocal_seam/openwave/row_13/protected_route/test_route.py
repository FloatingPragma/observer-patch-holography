"""Independent enumeration and a coherent history control."""

from fractions import Fraction
from itertools import combinations_with_replacement
import json

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_13.protected_route import (
    measure as s,
)

RESULT = json.loads((s.HERE / "result.json").read_bytes())
t, _, _, D, *_ = s.old.source.chart(1)
G = np.linalg.pinv((D @ D.T).toarray())
L = np.array(json.loads((s.old.HERE / "result.json").read_bytes())["lines"]) / s.UNIT


def test_replay():
    s.check(s.run(), RESULT, s.TOL)


def energy(q):
    return q @ G @ q / 18


def apply(q, edges):
    z = q.copy()
    for i, j in edges:
        z[i], z[j] = z[j], z[i]
    return z


def initials(word):
    q = np.zeros(80)
    q[[14, 15, 29, 31, 33, 35]] = 1
    q[32 if word[0] == "L" else 70] = -3
    q[17 if word[1] == "L" else 19] = -3
    return [q, apply(q, [(29, 70)])]


def test_independent_matching_and_windows():
    N = nx.Graph(t.seams)
    output = np.array(
        [
            sum(L[i] for i in v)
            for n in range(6)
            for v in combinations_with_replacement(range(26), n)
        ]
    )
    output = output[output < 2 * max(L) + 2.01]
    for r in RESULT["rows"]:
        start = initials(r["word"])
        prices = np.array([energy(v) for v in start])
        assert (
            np.max(abs(prices - list(map(lambda z: float(Fraction(z)), r["prices"]))))
            < 1e-13
        )
        gaps = []
        width2 = []
        allowed = []
        for k, q in enumerate(start):
            count = 0

            # Recurse on vertices, including isolated vertices implicitly.
            def all_matchings(vertices):
                if not vertices:
                    yield ()
                    return
                a = min(vertices)
                rest = vertices - {a}
                yield from all_matchings(rest)
                for b in N[a]:
                    if b in rest and q[a] != q[b]:
                        for path in all_matchings(rest - {b}):
                            yield ((a, b), *path)

            for path in all_matchings(set(range(80))):
                if not path or path == ((29, 70),):
                    continue
                count += 1
                z = apply(q, path)
                d = energy(z) - prices
                gaps.append(min(abs(d)))
                if len(path) <= 2:
                    width2.append(min(abs(d)))
                if z[13] == 0:
                    allowed.extend(d)
            assert count == r["counts"][k]
        assert abs(min(gaps) - float(Fraction(r["bare"]))) < 1e-12
        assert abs(min(width2) - float(Fraction(r["two"]))) < 1e-12
        assert len(allowed) == 2 * (sum(r["counts"]) - r["veto"])
        allowed = np.sort(allowed)
        for n, bound in enumerate(r["windows"]):
            # Search every spectral difference by real-valued sorted neighbours.
            least = np.inf
            for inp in combinations_with_replacement(range(26), n):
                target = sum(L[i] for i in inp) - output
                j = np.searchsorted(allowed, target)
                for delta in (-1, 0):
                    least = min(
                        least,
                        np.min(
                            abs(target - allowed[(j + delta).clip(0, len(allowed) - 1)])
                        ),
                    )
            assert abs(least - bound["floor"] / s.UNIT) < 1e-12
            charge = apply(start[bound["start"]], bound["route"])
            assert charge[13] == 0
            spent = energy(charge) - prices[bound["compare"]]
            assert abs(spent - float(Fraction(bound["change"]))) < 1e-12
            quote = (
                spent
                + sum(L[j - 1] for j in bound["after"])
                - sum(L[j - 1] for j in bound["before"])
            )
            assert abs(abs(quote) - least) < 1e-12


def test_alias_and_release():
    q, z = initials("LL")
    after = apply(z, RESULT["alias"])
    assert after[13] == 1 and abs(energy(q) - energy(after)) < 1e-12
    assert Fraction(RESULT["alias_bill"]) == Fraction(5, 18)
    D0 = D.toarray()
    E = D0.T @ G @ q
    for r in RESULT["rows"]:
        delta = r["write"]
        assert (
            abs(
                (2 * E[t.seams.index((29, 70))] + delta) * delta / 18
                - r["mean"] / s.UNIT
            )
            < 1e-12
        )
    g = nx.Graph(t.seams)
    for groups in [
        [(32, 33, 35), (17, 14, 15), (70, 29, 31)],
        [(35, 33, 34), (17, 29, 31), (32, 14, 15)],
    ]:
        occupied = set(sum(groups, ()))
        assert nx.is_connected(g.subgraph(occupied))
        assert all(nx.is_connected(g.subgraph(t)) for t in groups)
        if 70 not in occupied:
            assert sorted(
                map(len, nx.connected_components(g.subgraph((occupied - {32}) | {70})))
            ) == [3, 6]


def test_unread_clock_comparison():
    # A rotation away from and back into the permitted space can
    # interfere. Reject probabilities on sacrificial copies add safely.
    angles = [0.3, -0.3, 0.2, 0.4, -0.5]
    v = np.array([1.0, 0.0])
    w = v.copy()
    total = 0.0
    for a in angles:
        U = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
        v = U @ v
        w = U @ w
        w[1] = 0
        total += v[1] ** 2
        assert np.linalg.norm(v - w) ** 2 <= total + 1e-14
    assert abs(v[1]) < 0.1 and w[0] < 0.75


def test_coherent_records():
    # Direct matrix channel on the controller and the two material outputs.
    U = np.kron(np.array([[1, 1], [1, -1]]) / np.sqrt(2), np.eye(2))[[0, 1, 3, 2]]
    moved = np.diag([0, 1, 0, 1])
    same = np.eye(4) - moved
    for key in ("marked", "free"):
        state = np.diag([1.0, 0.0, 0.0, 0.0])
        values = []
        for k in range(3):
            state = U @ state @ U.T
            if k == 0 and key == "marked":
                state = moved @ state @ moved + same @ state @ same
            values.append(np.trace(moved @ state))
        for r in RESULT["rows"]:
            for record in r["trials"]:
                np.testing.assert_allclose(record[key], values, atol=1e-14)
