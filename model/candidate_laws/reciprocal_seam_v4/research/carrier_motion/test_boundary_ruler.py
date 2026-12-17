"""Reconstruct both registers independently from single exchanges and path cuts."""

from fractions import Fraction
from itertools import combinations, permutations
from math import sqrt

import networkx as nx
import numpy as np
import pytest

from . import boundary_ruler as ruler
from . import ruler_source
from .test_motion import same, saved

SMALL = "ABCDEFG"
BIG = "ABCDEFGHI"
ORDERS = {
    SMALL: [["BC"], ["CD", "BF"], ["DE", "AB"], ["DG"]],
    BIG: [["BC", "GI"], ["CD", "BF"], ["DE", "AB"], ["DG"], ["GH"]],
}
PAIRS = ["BD", "AF", "EG", "HI"]


def gates(names):
    result = []
    for row in ORDERS[names]:
        layer = np.eye(len(names), dtype=complex)
        for l, r in row:
            a, b = names.index(l), names.index(r)
            layer[a, a] = layer[b, b] = (1 - 1j) / 2
            layer[a, b] = layer[b, a] = (1 + 1j) / 2
        result.append(layer)
    return result


def test_inputs():
    reg = ruler_source.read()
    assert ruler_source.check(reg) == ["BC", "CD", "DE", "GI", "DG", "GH", "BF", "AB"]
    assert reg["names"] == saved("meeting_source")["fork"] + [1549354375, 1549354418]
    assert saved("boundary_forecast") == ruler.freeze()
    answer = ruler.run()
    same(answer, saved("boundary_ruler"))
    assert answer["comparisons"] == 615 and answer["sampling_risk"] < 6.8e-32
    assert answer["motion"]["max_position_error"] < 0.00181
    assert answer["motion"]["max_velocity_error_per_write"] < 0.000531
    assert min(answer["motion"]["third_singular_values"]) > 0.160
    assert answer["motion"]["third_error_bound"] < 0.089


@pytest.mark.parametrize("names", [SMALL, BIG])
def test_unstamped_readings(names):
    counts = saved("boundary_counts")
    bank = counts["apertures"][names]
    ends = bank["receivers"]
    n = len(names)
    u = np.linalg.multi_dot(gates(names)[::-1])
    graph = nx.Graph([tuple(edge) for row in ORDERS[names] for edge in row])
    y = np.linalg.pinv(nx.laplacian_matrix(graph, list(names)).toarray())
    np.testing.assert_allclose(
        ruler.tail_certificate(names, ruler_source.check(ruler_source.read())),
        y,
        rtol=0,
        atol=1e-12,
    )
    # Sum all possible stopped responses by the distribution of S,
    # independently of the length-biased sampling formula.
    law = np.array([1.0])
    for width in [25, 36, 25, 36]:
        law = np.convolve(law, np.full(width, 1 / width))
    assert abs(np.arange(len(law)) @ law - 59) < 1e-12
    z = np.zeros_like(u)
    partial = np.zeros_like(u)
    for stop, probability in enumerate(law):
        z += probability * partial
        partial = np.eye(n) + partial @ u
    assert np.linalg.norm(-z.imag - y) < 1 / 4000
    idx = [names.index(i) for i in ends]
    obs = ruler.reader(bank["yes"], counts["attempts_per_sign"])
    assert np.max(abs(obs + z.imag[idx])) < 0.001
    assert np.max(abs(obs - y[idx])) < 0.0009
    null = ruler.reader(bank["random_sign_yes"], counts["attempts_per_sign"])
    with pytest.raises(ValueError, match="tree"):
        ruler.signals(null, names, ends)
    broken = obs.copy()
    broken[-1, -1] += 0.08
    with pytest.raises(ValueError, match="Unresolved difference"):
        ruler.signals(broken, names, ends)
    # Recover the mean of a freely evolved preparation without using
    # the forecast or the terminal linear inverse in the reader.
    if names == SMALL:
        starts = [("B", 0), ("G", 4), ("C", 5), ("F", 3), ("D", 2), ("E", 6), ("A", 1)]
        times = range(32, 45)
        draws = bank["unknown_yes"]
    else:
        starts, times = [("A", 0)], range(21)
        draws = [bank["from_A_0_to_20"]]
    paths = np.array(
        [
            [
                abs(np.linalg.matrix_power(u, step + offset)[:, names.index(start)])
                ** 2
                for step in times
            ]
            for start, offset in starts
        ]
    )
    means = ruler.reader(draws, counts["attempts_per_sign"])
    assert np.max(abs(means - paths @ y[idx].T)) < 0.002
    if names == SMALL:
        plan = saved("boundary_forecast")
        assert (
            np.max(
                abs(paths @ y[idx].T - np.array(plan["mean_response"]) / plan["grid"])
            )
            < 5.01e-9
        )


def by_cuts(names):
    """All admissible patterns from unit drops propagated away from A."""
    graph = nx.Graph([tuple(edge) for row in ORDERS[names] for edge in row])
    tree = nx.bfs_tree(graph, "A")
    current = [{"B": v} for v in [-1, 0, 1]]
    for origin in nx.topological_sort(tree):
        children = list(tree.successors(origin))
        if origin == "A" or not children:
            continue
        extended = []
        for row in current:
            if len(children) == 1:
                extended.append({**row, children[0]: row[origin]})
            else:
                for a, b in permutations([-1, 0, 1], 2):
                    if a + b == row[origin]:
                        extended.append({**row, children[0]: a, children[1]: b})
        current = extended
    v = np.array(
        [
            [sum(row[x] for x in nx.shortest_path(graph, "A", k)[1:]) for k in names]
            for row in current
        ]
    )
    # Compare all signals up to a fixed choice of origin at C.
    v -= v[:, 2:3].copy()
    return v


def test_both_surveys():
    data = saved("boundary_ruler")["surveys"]
    for names, n, silent, overload, det in [
        (SMALL, 12, 4, 2, 81),
        (BIG, 24, 16, 10, 405.421875),
    ]:
        chart = data[names]
        assert [len(chart[k]) for k in ("passed", "silent", "overload")] == [
            n,
            silent,
            overload,
        ]
        v = by_cuts(names)
        assert sorted(map(tuple, v)) == sorted(
            map(tuple, np.array(chart["profiles"]).T)
        )
        g = v.T @ v
        lengths = (g.diagonal()[:, None] + g.diagonal()[None, :] - 2 * g) * 3 / (2 * n)
        assert np.array_equal(lengths, chart["squared_ranges"])
        assert np.linalg.matrix_rank(g) == len(chart["ends"]) - 1
        assert abs(np.linalg.det(chart["end_gram"]) - det) < 1e-10
        assert chart["unrounded_max_distance_error"] < 0.00112
    assert data[SMALL]["order_check"] == {"count": 105, "disagree": []}
    assert data[SMALL]["squared_ranges"] == saved("range_shape")["squared_ranges"]
    assert data[SMALL]["silent_added_squared_ranges"][0][1] == 1.25
    assert sorted(map(tuple, by_cuts(BIG)[:, :7])) == sorted(
        list(map(tuple, by_cuts(SMALL))) * 2
    )


def test_first_onsets():
    """Unconditional probabilities at the nine actual sender slots."""
    names = BIG
    chart = saved("boundary_ruler")["surveys"][names]
    records = saved("boundary_counts")["apertures"][names]
    layers = [np.round(abs(y) ** 2, 4) for y in gates(names)]
    last = {i: max(j for j, k in enumerate(layers) if k[i, i] == 0.5) for i in range(9)}
    for start, target in permutations(names, 2):
        a, b = names.index(start), names.index(target)
        f = np.zeros((2, 9))
        f[0, a] = 1
        completed = np.zeros(8)
        for t in range(last[a] + 1, last[a] + 31):
            num, k = divmod(t, 5)
            f = f @ layers[k]
            if k == last[b]:
                f[1, b] += f[0, b]
                f[0, b] = 0
            if k == last[a]:
                completed[num], f[1, a] = f[1, a], 0
        completed[-1] = f.sum()
        p = list(map(Fraction, records["last_visits"][start + target]))
        assert p == list(map(Fraction, completed))
        onset = int(np.flatnonzero(completed)[0])
        assert onset == chart["first"][start + target] == 1 + chart["spread"][a][b]
    assert chart["minimum_front_probability"] == "1/8192"
    assert chart["order_check"] == {
        "count": 252,
        "disagree": ["DBH", "DBI", "EBH", "EBI"],
    }


def test_chords_and_mirrors():
    chart = saved("boundary_ruler")["surveys"][BIG]
    d = np.array(chart["squared_ranges"])
    ties = [("C", pair) for pair in PAIRS]
    ties += [(i, right) for left, right in combinations(PAIRS, 2) for i in left]
    assert len(set(ties)) == 16
    for name, (a, b) in ties:
        at, left, right = map(BIG.index, (name, a, b))
        assert d[at, left] == d[at, right]
        assert chart["first"][name + a] == chart["first"][name + b]
    # Recover the displacement Gram matrix from distances alone.
    delta = np.array(
        [np.eye(9)[BIG.index(a)] - np.eye(9)[BIG.index(b)] for a, b in PAIRS]
    )
    assert np.array_equal(-delta @ d @ delta.T / 2, np.diag([4, 3, 3, 3]))
    u, h, k = np.diag([1, sqrt(3) / 2, sqrt(3) / 2])
    for sign in [-1, 1]:
        g = sign * h
        m = 7 * u / 4 - 3 * k / 2
        v = np.array(
            [
                -1.5 * u + h,
                -u,
                u * 0,
                u,
                1.5 * u + k,
                -1.5 * u - h,
                1.5 * u - k,
                m + g,
                m - g,
            ]
        )
        dx = np.linalg.norm(v[None, :, :] - v[:, None, :], axis=-1) ** 2
        assert set(zip(*np.nonzero(abs(dx - d) > 1e-8), strict=True)) == {
            (i, j)
            for i, j in permutations(range(9), 2)
            if {BIG[i], BIG[j]} & set("AF") and {BIG[i], BIG[j]} & set("HI")
        }
        np.testing.assert_allclose(
            dx[0, [7, 8]], [13.75 - 1.5 * sign, 13.75 + 1.5 * sign]
        )
    info = chart["mirror_check"]
    assert info["unequal_splits"] == 16
    assert 0.998 < info["raw_minimum_gap_on_unequal"] < 1.002
    assert info["max_profile_correlation"] == 5 / 6
    assert (
        chart["centred_mean_singular_values"][3] > 0.448 > chart["motion_error_bound"]
    )


def test_two_port_teams():
    from . import flight, split_compare

    d = saved("split_ports")
    summary = split_compare.run()
    same(summary, saved("split_compare"))
    assert summary["sampling_risk"] < 6.6e-21
    assert summary["largest_position_difference"] < 0.000450
    assert summary["largest_velocity_difference_per_write"] < 0.000117
    # Sum edge vectors from independent one-contact probabilities. Ignore
    # all unregistered pairs, including the unused reports between F and I.
    source = ruler_source.read()
    pairs = {}
    for a, record in zip(BIG, source["facts"], strict=True):
        for p, other, *_ in record[4]:
            if other in source["names"]:
                pairs[a + BIG[source["names"].index(other)]] = p
    port = flight.spectrum()
    polar = np.einsum("aij,bji->ab", port, port - port.conj()).real
    assert np.linalg.matrix_rank(polar, tol=1e-12) == 3
    np.testing.assert_allclose(polar @ polar, 4 * polar, atol=1e-13)
    raw = {}
    for team, bank in d["reports"].items():
        for link, readings in bank.items():
            score = split_compare.score(readings, d["attempts_per_filter"])
            assert np.max(abs(score - polar[pairs[link]])) < split_compare.STEP
            assert link[0] in team and link[1] not in team
        raw[team] = split_compare.calibration(bank, d["attempts_per_filter"])[1]
        for link in bank:
            a, b = map(BIG.index, link)
            np.testing.assert_allclose(
                raw[team][b] - raw[team][a], polar[pairs[link]] / 2, atol=1e-12
            )
    # Reciprocal ports 8 and 10 have scalar product -1/sqrt(5).
    # Matching the C,B,D plane alone would leave this reflection free.
    x, y = raw["ACEFG"], raw["BDHI"]
    assert np.linalg.norm(x[6] - y[6]) > 1.05
    normal = x[6] - y[6]
    normal /= np.linalg.norm(normal)
    np.testing.assert_allclose(x - 2 * np.outer(x @ normal, normal), y, atol=1e-12)
    np.testing.assert_allclose(x[:5], y[:5], atol=1e-12)
    assert abs(polar[8, 10] + 1 / sqrt(5)) < 1e-12
    # The end and port comparisons have just one common scalar
    # coordinate. Recover it by imposing all four interior balances.
    g = nx.Graph([tuple(edge) for edge in ruler_source.check(source)])
    lap = nx.laplacian_matrix(g, list(BIG)).toarray()
    interior = [BIG.index(i) for i in "BCDG"]
    assert np.linalg.matrix_rank(lap[interior] @ x, tol=1e-12) == 2
    f = np.array(summary["shared"]["profile"])
    assert list(f) == [-2, -1, 0, 1, 2, -1, 1, 2, 0]
    assert np.array_equal(lap[interior] @ f, np.zeros(4))
    assert abs(f[0] - f[5]) != abs(f[7] - f[8])
    assert np.linalg.matrix_rank(np.column_stack([x, f]), tol=1e-12) == 3
    assert summary["shared"]["max_mean_difference"] < 0.00182
    assert summary["shared"]["max_velocity_difference_per_write"] < 0.00043
    # Independent pure release. The extra row is an incoherent mixture.
    u = np.linalg.multi_dot(gates(BIG)[::-1])
    theory = np.array([abs(np.linalg.matrix_power(u, k)[:, 0]) ** 2 for k in range(21)])
    assert (
        np.max(abs(theory @ f - np.array(summary["shared"]["means_from_ends"]))) < 0.002
    )
    for team, r in summary["teams"].items():
        x = raw[team]
        expected = np.vstack((theory @ x, (x[1] + x[3]) / 2))
        q = 1.5 * split_compare.score(
            d["motion"][team], d["motion_attempts_per_filter"]
        )
        assert (
            np.linalg.norm(q - expected, axis=1).max() < summary["position_error_bound"]
        )
        assert r["singular_values"][-1] > 0.0952 > summary["matrix_error_bound"]
        assert abs(r["anchor_gram_det"] - 2 * (1 - 1 / sqrt(5)) / 5) < 1e-12
        a, b, c, e = r["raw_ranges"]
        assert a > b and c > e
        assert r["mixture_offset_from_C"] > 0.525
        assert abs(np.linalg.norm(expected[-1]) - sqrt((1 - 1 / sqrt(5)) / 2)) < 1e-12
        p = np.array(r["positions"])
        assert np.max(abs(theory @ p - r["means"])) < 0.001
        assert np.max(abs(np.diff(theory @ p, axis=0) / 5 - r["per_write"])) < 0.0003
    # Suppress both pass outcomes on one setting.
    bank = d["reports"]["ACEFG"]
    bank["CB"][0] = [0, 0, d["attempts_per_filter"]]
    with pytest.raises(ValueError, match="Unresolved contact"):
        split_compare.calibration(bank, d["attempts_per_filter"])
