"""Independent terminal records and checks on the hypotheses of the two bounds."""

from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import expm_multiply

from ...dynamics import RATE, Sector
from ...runner import check
from ..continuous_repair.law import Record, build
from . import bounds, quartet, read


def replay(module):
    rows = module.read()
    check(rows, json.loads(Path(module.__file__).with_suffix(".json").read_text()))
    return rows


def close(a, b):
    np.testing.assert_allclose(a, b, atol=2e-11, rtol=0)


def test_range_control():
    rows = replay(read)
    assert rows["owners"] == [0, 12, 16]
    # Independent two-site equal-charge rotation up to the common phase.
    v = np.array([1, 0, 0], complex)
    for n in range(max(read.COUNTS) + 1):
        if n in read.COUNTS:
            r = next(r for r in rows["comparisons"] if r["count"] == n)
            close(abs(v) ** 2, r["position"])
            close(
                r["odd_and_marked"],
                [abs(v[0] - v[2]) ** 2 / 2, (1 - abs(v[1]) ** 2) / 2],
            )
            close(r["match_Z_X"], 1)
            close(r["copy_Z_X"], [1, 0.5])
        i = 1 - n % 2
        x, y = v[i], v[2]
        v[i], v[2] = (x + y + 1j * (y - x)) / 2, (x + y + 1j * (x - y)) / 2
    close(rows["comparisons"][3]["odd_and_marked"], [1 / 8, 3 / 8])


def test_free_colour_factors():
    # Different peers, electric histories, edge orientations and schedules.
    for tree in nx.nonisomorphic_trees(4):
        for edges in permutations(tree.edges):
            directed = [(b, a) if i % 2 else (a, b) for i, (a, b) in enumerate(edges)]
            ss = read.bank(directed, {1: 0, 2: 4, 3: 5}, (2, -3, 1), 0)
            a, b = ss
            assert a.exterior == b.exterior
            # Check the entire operator, including off-diagonal input matrix units.
            rename = {
                tuple(3 if t == 2 else t for t in w): i for i, w in enumerate(a.words)
            }
            ids = [rename[w] for w in b.words]
            assert [a.fluxes[i] for i in ids] == list(b.fluxes)
            for layer in a.layers:
                close(a._generator(layer)[np.ix_(ids, ids)], b._generator(layer))
            m = read.reports(ss, 7)
            for block in m.values():
                close(block, np.eye(2) * block[0, 0])
            # A sign flip breaks common X covariance without changing any position.
            bad = {k: np.diag([1, -1]) @ v for k, v in m.items()}
            close(sum(read.measure(bad).values()), [np.eye(2), np.eye(2)[::-1]])


def test_counts():
    # N,Y,T force the count in the pair even if an alternative operation
    # were allowed to change the inventory.
    seen = {}
    for word in product(range(6), repeat=4):
        n = sum(t != 0 for t in word)
        y = sum((0, 2, 2, 2, -3, -3)[t] for t in word)
        z = sum((0, -2, 1, 1, 0, 0)[t] for t in word)
        k = sum(t in (2, 3) for t in word)
        assert seen.setdefault((n, y, z), k) == k
        assert 15 * k == 2 * (y + 3 * n) + 5 * z


def test_released_star():
    rows = replay(quartet)
    _, _, s = quartet.source()
    basis = np.arange(len(s.words))
    v, measure = quartet.instrument(s)
    # Exponentiate the sparse layer as a whole with all link prices present.
    ops = []
    for layer in s.layers:
        h = diags(s.electric + len(layer) * RATE)
        for k in layer:
            h = h - csr_matrix(
                (np.full(len(basis), RATE), (basis, s.swaps[k])), shape=h.shape
            )
        ops.append(-1j * h)

    def mean(a, n):
        return float(6 * np.vdot(a, 1j * (ops[n % len(ops)] @ a)).real)

    start = mean(v, 0)
    for n in range(13):
        net = mean(v, n) - start
        if n in (4, 12):
            name = "minimum" if n == 4 else "maximum"
            assert rows["cumulative_extrema"][name + "_at"] == n
            close(net, rows["cumulative_extrema"][name])
        if n in read.COUNTS:
            r = next(r for r in rows["comparisons"] if r["count"] == n)
            check(measure(v), r["registered"])
            close(net, r["switch"]["cumulative"])
        v = expm_multiply(ops[n % len(ops)], v)
    # A colour moves onto an empty edge and raises its electric square by one.
    w = np.hypot(RATE, 1 / 216)
    p = (RATE * np.sin(w) / w) ** 2
    close(
        rows["comparisons"][1]["registered"]["diameter_2_3_4"],
        [(1 - p) ** 2, 2 * p * (1 - p), p**2],
    )
    assert rows["comparisons"][5]["registered"]["diameter_2_3_4"][2] > 0.83
    close([r["registered"]["sign"] for r in rows["comparisons"]], 1)


def test_weighted_layers():
    # All pair distances, branching and path shapes, including two simultaneous
    # active endpoints. Compare the norm on arbitrary coherent input vectors.
    for tree in nx.nonisomorphic_trees(4):
        for edges in permutations(tree.edges):
            s = Sector(edges, {0: 1, 1: 2, 2: 3, 3: 5}, (-2, 3, 1))
            for layer in s.layers:
                u = np.eye(len(s.words), dtype=complex)
                for k in layer:
                    a, b, j = quartet.contact(s, k)
                    u = a[:, None] * u + b[:, None] * u[j]
                for i, j in combinations((1, 2, 3, 5), 2):
                    weights = np.array(
                        [
                            2.0 ** nx.shortest_path_length(tree, w.index(i), w.index(j))
                            for w in s.words
                        ]
                    )
                    weighted = weights[:, None] * u / weights[None, :]
                    assert np.linalg.norm(weighted, 2) ** 2 < float(bounds.LAMBDA**2)


def test_finite_bounds():
    rows = replay(bounds)
    assert bounds.miss(37, 64) < F(533, 10**6)
    assert bounds.miss(64, 96) == 1
    for row in rows["registered"]:
        # Trace the complete permutation on the alternating stress schedule.
        x = np.arange(456)
        for n in range(row["wait"]):
            j = np.arange(n % 2, len(x) - 1, 2)
            x[j], x[j + 1] = x[j + 1], x[j]
        assert (
            np.flatnonzero((x >= 216) & (x < 220)).tolist()
            == row["alternate_addresses"]
        )
        assert row["alternate_diameter"] >= row["aperture"]
    assert all(row["outside_at_most"] < 0.06 for row in rows["continuous_only"])


def test_shifted_moment():
    # Test the operator inequality directly on all words of a short path.
    # The lower's rank changes the diagonal prices. No sign projection is needed.
    for rank in range(4):
        tags = [1, 2, 3]
        tags.insert(rank, 5)
        tags = (0, *tags, 0, 0)
        field = tuple(np.cumsum([(0, 1, 1, 1, 0, -3)[t] for t in tags])[:-1])
        assert sum(x * x for x in field) in (6, 14)
        words, _, _, h = build(
            Record(tags, field, (0,) * 6), tuple(zip(range(6), range(1, 7)))
        )
        h = h.toarray()
        diam = []
        for w in words:
            x = np.flatnonzero(w.tags)
            diam.append(x[-1] - x[0])
        i = words.index(Record(tags, field, (0,) * 6))
        close(h[i, i], 2 * RATE + sum(x * x for x in field) / 108)
        close(np.linalg.norm(h[:, i]) ** 2 - h[i, i] ** 2, 2 * RATE**2)
        for b in (-1, 0, 4 / 108, 2):
            r = h - b * np.eye(len(words))
            a = np.maximum(np.array(diam) / 108 - b, 0)
            assert (
                np.linalg.eigvalsh(r @ r - np.diag(a * a)).min()
                >= -8 * RATE / 108 - 1e-12
            )


def test_ages_and_unique_cut_history():
    from . import ages

    data = replay(ages)
    for record in [*data["range_cases"], data["star"]]:
        assert [r["count"] for r in record["comparisons"]] == list(read.COUNTS)
        for r in record["comparisons"]:
            close(r["same"], 0)
            close(r["offset"], (1 - record["cut_return"]) / 2)
            if "whole_offset" in r:
                close(r["whole_offset"], 0.5)
            else:
                close(r["offset"], 0.25)
                if r["count"] >= 2:
                    close(r["marked_same"], 0.25)
    # Cross-check the formula on other sectors with vacancies and repeated labels.
    for tree in nx.nonisomorphic_trees(4):
        for edges in permutations(tree.edges):
            for tags in [(5, 1, 0, 4), (1, 1, 1, 2), (1, 2, 3, 1), (0, 0, 5, 0)]:
                s = Sector(edges, dict(enumerate(tags)), (-1, 4, 0))
                period = len(s.layers)
                p = ages.cut_return(s)
                close(abs(s.evolve(period)[0]) ** 2, p)
                close(abs(np.vdot(s.evolve(7), s.evolve(7 + period))) ** 2, p)
                if tags == (1, 1, 1, 2):
                    close(p, 2.0 ** (-tree.degree(3)))
