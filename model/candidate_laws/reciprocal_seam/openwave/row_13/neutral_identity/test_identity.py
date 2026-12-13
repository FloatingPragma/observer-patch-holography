from collections import Counter
from fractions import Fraction
from itertools import permutations, product
import json

import networkx as nx
import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_13.neutral_identity import (
    measure as s,
)


R = json.loads((s.HERE / "result.json").read_bytes())
t, C, A, D, *_ = s.source.chart(1)
G = nx.Graph(t.seams)
E = np.linalg.pinv((D @ D.T).toarray())


def test_replay():
    assert s.run() == R


def test_worst_prices():
    # Enumerate every assignment by choosing the first two sites
    # and minimizing the maximum deviation over the other two.
    for chart in R["checks"]:
        seats = chart["colours"]
        q = np.zeros(80)
        q[seats] = 1
        rest = sorted(set(G) - set(seats))
        u = q @ E
        v = 9 * E.diagonal() - 6 * u
        P = (q @ u + v[:, None] + v + 18 * E) / 18
        target = [float(Fraction(x)) for x in chart["targets"]]
        W = chart["weak"]
        assert (
            max(
                abs(P[i, j] - target[n])
                for n, (i, j) in enumerate(product(W[:2], W[2:]))
            )
            < 1e-12
        )
        limit = 1.0
        # Drop larger entries only when a witness already costs less.
        for i, j in permutations(rest, 2):
            one = np.maximum(abs(P[i] - target[0]), abs(P[j] - target[2]))
            two = np.maximum(abs(P[i] - target[1]), abs(P[j] - target[3]))
            for y in np.flatnonzero(one < limit):
                if y not in rest or y in [i, j]:
                    continue
                for z in np.flatnonzero(two < limit):
                    if z not in rest or z in [i, j, y] or [i, j, y, z] == W:
                        continue
                    limit = min(limit, max(one[y], two[z]))
        assert abs(limit - float(Fraction(chart["threshold"]))) < 1e-12


def test_mode_prices():
    field = s.src.prior.loc.Field(C.toarray(), A, t.seams, 1)
    for name, rows in R["routes"].items():
        for k, row in enumerate(rows):
            labels = np.zeros(80, int)
            labels[[49, 51, 48, 52, 54, 55]] = 1
            labels[[50, 53, 56, 40]] = [5, 4, 5, 4]
            if k >= 2:
                labels[[50, 53]] = [4, 5]
            if k % 2:
                labels[[56, 40]] = [4, 5]
            z = 3 * (
                int(k >= 2) * field.write[:, t.seams.index((50, 53))]
                - (k % 2) * field.write[:, t.seams.index((40, 56))]
            )

            def work():
                q = np.array(s.Q)[labels]
                return q @ E @ q / 18 + 2 * field.nu @ (abs(z) ** 2)

            start = work()
            history = [0]
            for path in (
                R["carriage"]
                + {"deliver": [], "lose": [[34, 35]], "replace": [R["swap"]]}[name]
            ):
                edges = list(zip(path, path[1:]))
                for a, b in edges + edges[-2::-1]:
                    i, j = sorted([a, b])
                    amount = s.Q[labels[j]] - s.Q[labels[i]]
                    labels[[i, j]] = labels[[j, i]]
                    z = z * field.phase + amount * field.write[:, t.seams.index((i, j))]
                    history.append(work() - start)
            assert abs(row["peak"] / R["unit"] - max(history)) < 1e-9
            assert abs(row["final"] / R["unit"] - history[-1]) < 1e-9
            assert abs(row["last"] / R["unit"] - (history[-1] - history[-2])) < 1e-9
            assert list(labels[[34, 35, 40, 68]]) == row["local"]


def test_obstruction_and_collision():
    p = int(R["obstruction"]["prime"])
    assert sp.isprime(p)
    M = sp.Matrix((D @ D.T).toarray().astype(int))[:-1, :-1].inv()
    for k, row in enumerate(R["obstruction"]["charged"]):
        q = np.zeros(80, int)
        q[[49, 51]] = -1
        q[[73, 75]] = 1
        if k < 2:
            q[[50, 34]] = [3, -3]
        delta = sp.Matrix(D.toarray().astype(int)[:-1]).T @ M @ sp.Matrix(q[:-1])
        assert sum(x.q % p == 0 for x in delta) == row[0] == 101
    outcomes = Counter()
    for pairs in s.src.colours.matchings(range(6)):
        bad = sum(any(z[i] == z[j] for i, j in pairs) for z in s.src.colours.DET)
        outcomes[bad] += 1
    assert outcomes == {0: 1, 24: 14}
    # A surviving one-word controller can cheat a terminal test.
    assert R["routes"]["lose"][2]["lower"] == 2
    assert R["routes"]["lose"][2]["local"][0] == 0
    assert R["monitor"]["last"][2] == R["monitor"]["last"][0]
    assert R["monitor"]["first"][2] != R["monitor"]["first"][0]
