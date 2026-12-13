"""Direct inventory search and independent line interference."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import json
import networkx as nx
import numpy as np
from scipy.linalg import expm

from . import study as s
from ...row_13.released_field.complete_sphere import SCALE

record = json.loads(s.FILE.read_bytes())


def test_replay():
    assert s.run() == record


def test_full_inventory():
    # Enumerate the INPUTS, never the matchings. A possible output must also
    # appear on this list and changes each seam gradient by an integer.
    t, _, _, D, *_ = s.src.chart(1, False)
    m = s.Meter(nx.Graph(t.seams))
    D = D.toarray().astype(int)
    r = record["inventory"]
    win = Fraction(r["price"])
    assert win < Fraction(1, 3)
    M = m.rounded
    triples = np.array(list(combinations(range(80), 3)))
    x, y, z = triples.T
    self_price = M[x, x] + M[y, y] + M[z, z] + 2 * (M[x, y] + M[y, z] + M[x, z])
    envelope = int(18 * SCALE * win) + 18  # l1=6, error <=36/2
    table = defaultdict(list)
    F = D.T @ m.exact
    for h in range(80):
        costs = self_price + 9 * M[h, h] - 6 * (M[h, x] + M[h, y] + M[h, z])
        for k in np.flatnonzero((costs <= envelope) & (x != h) & (y != h) & (z != h)):
            a, b, c = map(int, triples[k])
            cost = m.work(((a, b, c), (h,)))
            if cost > win:
                continue
            field = F[:, a] + F[:, b] + F[:, c] - 3 * F[:, h]
            table[cost, tuple(field % m.den)].append(([h, a, b, c], field))
    found = []
    for (w, res), group in table.items():
        for (one, E), (two, H) in combinations(group, 2):
            delta = (H - E) // m.den
            nz = np.flatnonzero(delta)
            if len(set(i for k in nz for i in t.seams[k])) != 2 * len(nz):
                continue
            q = np.zeros(80, int)
            q[one[1:]] = 1
            q[one[0]] = -3
            if any(delta[k] != (q[t.seams[k][1]] - q[t.seams[k][0]]) for k in nz):
                continue
            assert w == win and len(nz) == 1
            k = nz[0]
            for word, j in ((one, delta[k]), (two, -delta[k])):
                found.append([*word, *t.seams[k], j])
    assert sorted(found) == sorted(r["winners"])


def test_rare_phases():
    t, c, A, *_ = s.src.chart(1, False)
    C = c.toarray()
    k, V = np.linalg.eigh((C / A) @ C.T)
    k, V = k[-26:], V[:, -26:]
    freq = np.sqrt(k * (1 - k / 36))
    writes = (
        3
        * (freq - 1j * k / 6)
        / np.sqrt(36 * k * freq)
        * V[[t.seams.index(tuple(edge)) for edge in record["contacts"]]]
    )
    a = np.diag(np.sqrt(np.arange(1.0, 13)), 1)
    for row in record["rows"]:
        i, j = row["source"] - 1, row["out"] - 1
        for o, sign in enumerate((1, -1)):
            u, v = writes[0], writes[1] * sign
            rate = 0.0
            for d in (0 * u, u, v, u + v):
                blocks = [expm(z * a.T - z.conjugate() * a) for z in d]

                def amp(line):
                    return np.prod(
                        [B[int(k == line), int(k == i)] for k, B in enumerate(blocks)]
                    )

                stay, move = amp(i), amp(j)
                rate += abs(move) ** 2 / 4
            assert abs(rate - row["received"][o] / s.U) < 1e-12
            assert (
                abs(2 * (stay.conjugate() * move).real - row["sign"][o] / s.U) < 1e-10
            )
            assert (
                abs(
                    2 * (stay.conjugate() * move).real * (1 if i < 19 else -1)
                    - row["control"][o] / s.U
                )
                < 1e-10
            )
            err = 2 * np.sqrt(rate) * 1e-5 + 1.01e-8
            assert abs(err - row["error"][o] / s.U) < 1e-12


def test_cancellation_of_dark_lines():
    # Superpose two opposite real translations of the vacuum. Nonzero 2 and
    # 4 counts persist despite full cancellation at 1 and 3.
    z = np.array([0.5, -0.5])
    v = np.array([sum(z**n) for n in range(1, 5)])
    assert v[0] == v[2] == 0 < v[1] and v[3] > 0
    assert np.linalg.matrix_rank(np.vstack([z, z * z])) == 2


def test_single_and_pair_supports():
    # Verify the only nonempty counts by testing bridges directly.
    t, _, _, D, *_ = s.src.chart(1, False)
    g = nx.Graph(t.seams)
    bridges = sorted(tuple(sorted(e)) for e in nx.bridges(g))
    count = 0
    for left, right in combinations(bridges, 2):
        if len(set(left + right)) != 4:
            continue
        for i, j in [left, left[::-1]]:
            for k, dest in [right, right[::-1]]:
                # Positive colours move i to j and k to dest. Pre/post field
                # is each charge sum on its original endpoint's cut side.
                a, b = g.copy(), g.copy()
                a.remove_edge(i, j)
                b.remove_edge(k, dest)
                A = nx.node_connected_component(a, i)
                B = nx.node_connected_component(b, k)
                for h in set(g) - set(left + right):
                    for tip in set(g) - set(left + right) - {h}:
                        E = sum(int(z in A) + int(z in B) for z in (i, k, tip)) - 3 * (
                            int(h in A) + int(h in B)
                        )
                        count += int(E == 1)
    assert count == record["inventory"]["matches"]["11"][1]
    assert 2 * 77 == record["inventory"]["matches"]["4"][1]


def test_bidirectional_price():
    x = record["exchange"]
    a, b = np.array(x["contrasts"]).T
    u, v = np.arctan2(-b, a)
    assert abs(108 * u - 1) < 1e-10
    assert abs(54 * (u - v) - float(Fraction(x["resistance"]))) < 1e-10
    assert abs(108 * (u + v) - 2 * (1 - float(Fraction(x["resistance"])))) < 2e-10
