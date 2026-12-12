"""Checks against the chart, contact records and the earlier conditional searches."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import mpmath as mp
import networkx as nx
import numpy as np
import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_13.radiation_exchange import (
    check,
    match,
    spectrum,
)
from model.candidate_laws.reciprocal_seam.openwave.row_13.coherent_exit import support
from model.candidate_laws.reciprocal_seam.openwave.row_13.coherent_exit.overlap import (
    pairs,
)
from model.candidate_laws.reciprocal_seam.openwave.row_14.separated_clock import (
    compare as clock,
)

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / name).read_bytes())


@pytest.fixture(scope="module")
def chart():
    data, graph = support.source()
    meter = support.Meter(graph)
    field, _ = check.launch.complete()
    assert set(field.edges) == set(graph.edges)
    # Compare the old face chart, independently built from ordered contacts.
    c, areas = pairs.chart(graph)
    assert sorted(areas) == sorted(np.rint(6 * field.area).astype(int))
    z = field.c[[field.edges.index(e) for e in sorted(graph.edges)]]
    np.testing.assert_allclose(
        (c.astype(float) * (6 / np.array(areas))) @ c.astype(float).T,
        (z / field.area) @ z.T,
        atol=1e-13,
        rtol=0,
    )
    return data, graph, meter


def test_spectrum_certificate():
    report = read("spectrum.json")
    assert spectrum.compute() == report
    assert report["degrees"] == [[2, 25, 25], [52]]
    check.verify(report["coefficients"])
    # Neither of the two individual modular checks suffices.
    for i, bump in [(1, 1), (2, 293), (2, 331)]:
        corrupt = list(map(int, report["coefficients"]))
        corrupt[i] += bump
        with pytest.raises(AssertionError):
            check.verify(corrupt)
    x = spectrum.X
    for wrong in ((x**2 - 1) ** 26, x**52 - 1, x**52 + x + 1):
        with pytest.raises(AssertionError):
            spectrum.certify(sp.Poly(wrong, x))


def test_nearest_exchange_by_diagonalisation(chart):
    # Diagonalise the symmetric face matrix without using the polynomial roots.
    _, graph, _ = chart
    c, areas = pairs.chart(graph)
    lines = read("../coherent_exit/overlap/lines.json")
    with mp.workdps(48):
        scale = mp.diag([mp.sqrt(mp.mpf(6) / a) for a in areas])
        raw = mp.eigsy(scale * mp.matrix((c.T @ c).tolist()) * scale, eigvals_only=True)
        assert abs(raw[0]) < mp.mpf("1e-40")
        assert all(
            abs(x - mp.mpf(line[0]) / 10**11) < mp.mpf("1e-8")
            for x, line in zip(list(raw)[1:], lines, strict=True)
        )
        prices = [2 * mp.sqrt(x * (1 - x / 36)) for x in list(raw)[1:]]
        assert 2 < min(prices) < max(prices) < 6
        for r in read("spectrum.json")["examples"]:
            ids = list(combinations_with_replacement(range(1, 27), r["quanta"]))
            sums = [sum(prices[i - 1] for i in row) for row in ids]
            # Compare all ordered pairs in small batches. Reprice near ties
            # at 48 digits, including repeated quanta on the same line.
            values = np.array(sums, dtype=float)
            best = abs(int(r["mismatch_floor_1e20"])) / 1e20
            hits = []
            for j in range(0, len(ids), 64):
                dist = abs(values[j : j + 64, None] - values - 1 / 18)
                for a, b in np.argwhere(dist < best + 1e-12):
                    miss = sums[j + a] - sums[b] - mp.mpf(1) / 18
                    hits.append((abs(miss), ids[j + a], ids[b], miss))
            err, start, finish, miss = min(hits)
            assert list(start) == r["initial"] and list(finish) == r["final"]
            assert (
                int(r["mismatch_floor_1e20"])
                < miss * 10**20
                < int(r["mismatch_ceil_1e20"])
            )
            assert 0 < int(r["all_pairs_abs_lower_1e20"]) <= err * 10**20


@pytest.fixture(scope="module")
def launches(chart):
    data, _, _ = chart
    identity = np.eye(80, dtype=int)
    out = {}
    for k, s in enumerate(("neutral", "positive")):
        r = data[s]
        out["13_" + s] = np.array(list(support.sharp_words(k))) @ identity[r["sites"]]
        out["14_" + s] = clock.records(k) @ identity[[*clock.PATH, clock.PROBE]]
    for q in out.values():
        assert np.all((q == 1).sum(axis=1) == 6)
        assert np.all((q == -3).sum(axis=1) == 2)
        assert np.all((q == 0).sum(axis=1) == 72)
    return out


def neighbours(g, bank):
    # No candidate centre list. Read each oriented contact from its neighbours.
    moves = {}
    for u in g:
        for v in g[u]:
            if (g.degree[u], g.degree[v]) != (3, 2):
                continue
            local = [u, v, *sorted(set(g[u]) - {v}), *sorted(set(g[v]) - {u})]
            assert len(set(local)) == 5
            for pair, sign, pattern in [
                ((u, v), 1, [-3, 0, 1, 1, 0]),
                ((v, u), -1, [1, -3, 0, 0, 1]),
            ]:
                rows = set(
                    np.flatnonzero(np.all(bank[:, local] == pattern, axis=1)).tolist()
                )
                if rows:
                    moves[pair] = set(local), rows, sign
    return moves


def test_every_disjoint_pair(chart, launches):
    _, g, _ = chart
    parent = read("../first_change/result.json")
    report = read("match.json")
    assert json.loads(json.dumps(match.compute())) == report
    assert (
        report["parent_sha256"]
        == sha256((HERE.parent / "first_change/result.json").read_bytes()).hexdigest()
    )
    found = []
    for name, bank in launches.items():
        moves = neighbours(g, bank)
        # Match the earlier exhaustive counts by price before intersecting.
        counts = Counter()
        for _, ids, sign in moves.values():
            counts[sign] += len(ids)
        assert counts == {
            int(18 * F(z)): n
            for width, z, n in parent["families"][name]["changes"]
            if width == 4
        }
        expected = {}
        for (i, (s, a, x)), (j, (t, b, y)) in combinations(moves.items(), 2):
            if s & t:
                continue
            expected[frozenset((i, j))] = (
                x + y,
                sorted(a & b),
                {i: len(a - b), j: len(b - a)},
            )
            if x + y == 0:
                found.extend((name, h) for h in sorted(a & b))
        rows = report["pairs"][name]
        assert len(rows) == len(expected)
        for row in rows:
            i, j = tuple(row["left"]), tuple(row["right"])
            assert expected.pop(frozenset((i, j))) == (
                row["work18"],
                row["both"],
                {i: row["left_only"], j: row["right_only"]},
            )
        assert not expected
    selected = [48, 129, 405, 414, 730, 739]
    assert sorted(found) == [("14_neutral", h) for h in selected]
    assert sorted(r["index"] for r in report["records"]) == selected
    assert [z["duty"] for z in report["weights"]] == [1, 2]
    for z in report["weights"]:
        w = clock.weight(z["duty"])
        assert (
            sum(w[clock.KEYS[i]] for i in selected) * 10**12 // 1
            == z["eligible_floor_1e12"]
        )


def field(m, q):
    a, b = np.array(sorted(m.graph.edges)).T
    v = m.exact @ q
    return v[a] - v[b]


def test_stock_currents_and_pointers(chart):
    _, g, m = chart
    report = read("match.json")
    edges = sorted(g.edges)
    charges = np.array([0, 1, 1, 1, 0, -3])
    assert report["quiet"] == 36 and report["strict"] == [[-3, 0], [0, 3]]
    assert [z["n"] for z in report["appointments"]] == [0, 1, 13, 150, 151, 1024]
    for r in report["records"]:
        src = np.zeros(80, dtype=int)
        src[[*clock.PATH, clock.PROBE]] = clock.word(clock.KEYS[r["index"]], 0)
        old = field(m, charges[src])
        a, b = r["routes"]
        assert {tuple(x) for x in a}.isdisjoint(map(tuple, b))
        for steps, entry, key, price in zip(
            [a, b, b + a],
            r["changes"],
            ["take", "give", "joint"],
            [1, -1, 0],
            strict=True,
        ):
            # Reversing the order of the two transfers must give identical
            # stock identities and fluxes, including vacancy versus upper.
            dst = src.copy()
            for i, j in steps:
                assert g.has_edge(i, j)
                dst[i], dst[j] = dst[j], dst[i]
            sites = np.flatnonzero(src != dst)
            assert sites.tolist() == entry["sites"]
            assert (
                src[sites].tolist() == entry["start"]
                and dst[sites].tolist() == entry["end"]
            )
            new = field(m, charges[dst])
            delta = {tuple(e): x for e, x in zip(edges, new - old) if x}
            assert delta == {(u, v): z * m.den for u, v, z in entry["shifts"]}
            assert len(delta) == (8 if key == "joint" else 4)
            bill = F(new @ new - old @ old, m.den**2)
            assert bill == entry["work18"] == price
            for z in report["appointments"]:
                # Overlap of the two free arms after their terminal permutation.
                overlap = np.exp(
                    -1j * z["n"] * float(bill) * check.launch.H / (2 * check.launch.K)
                )
                measured = complex(*(2 * np.array(z[key]) - 1))
                assert abs(measured - overlap) < 2e-12
                assert z["idle"] == z["joint"] == [1, 0.5] and z["marked"] == [0.5, 0.5]


def compatible(m, words, sites, positive, probe):
    """Try all six-colour positions and legal returns on one earlier nine."""
    allowed = {int(q @ m.exact @ q) for q in words}
    for z in combinations(sites, 6):
        for inside in combinations(sorted(set(sites) - set(z)), 2 - positive):
            potential = m.exact[list(z)].sum(axis=0) - 3 * m.exact[list(inside)].sum(
                axis=0
            )
            cost = sum(potential[list(z)]) - 3 * sum(potential[list(inside)])
            if not positive:
                if cost in allowed:
                    yield set(z)
                continue
            for j in set(m.graph) - set(sites) if probe == -1 else [probe]:
                assert j not in sites
                if cost - 6 * potential[j] + 9 * m.exact[j, j] in allowed:
                    yield set(z)


def test_earlier_retention_certificates(chart, launches):
    # Keep the previous exhaustive coverage as a premise. Independently
    # reprice all the listed placements, including every pooled return.
    data, g, m = chart
    old = read("../free_threshold/receipt.json")
    local = read("../local_exit/receipt.json")
    current = read("spectrum.json")
    assert old["denominator"] == 18 * m.den
    assert old["modular_hits"] == local["screened"] == 5570
    assert old["tags"] == local["tags"] == 288
    assert current["archive_sha256"] == data["sphere_sha256"]
    for r in (old, local):
        assert r["manifest_sha256"] == current["manifest_sha256"]
        assert r["source_sha256"] == support.HASH
        assert (
            r["lines_sha256"]
            == sha256((pairs.HERE / "lines.json").read_bytes()).hexdigest()
        )
    for k, s in enumerate(("neutral", "positive")):
        r = old[s]
        words = launches["13_" + s]
        prices = [F(q @ m.exact @ q, 18 * m.den) for q in words]
        assert prices == [F(row["gradient"]) for row in data[s]["rows"]]
        assert len(set(prices)) == r["prices"] == 81
        assert max(prices) == F(r["max_gradient"])
        assert r["tail_upper_in_1e10"] == local[s]["tail_upper_in_1e10"] > 0
        assert (
            len(r["retain_both"]) == [3, 1][k]
            and len(r["pooled_disconnected"]) == 7 * k
        )
        for row in r["retain_both"] + r["pooled_disconnected"]:
            nine = row["sites"]
            candidates = list(compatible(m, words, nine, k, row.get("probe", -1)))
            assert set.union(*candidates) == set(nine) and not set.intersection(
                *candidates
            )
            if "four" in row:
                assert not nx.is_connected(g.subgraph(nine))
                four = set(row["four"])
                assert len(four) == 4 and four <= set(nine)
                assert max(len(four - z) for z in candidates) == 1
            else:
                assert len(candidates) == row["terms"] and nx.is_connected(
                    g.subgraph(nine)
                )
        # The first zero-price exits on adjacent three-neighbour centres.
        moved = set()
        for u, v in g.to_directed().edges:
            if g.degree[u] != 3 or g.degree[v] != 3:
                continue
            nodes = [u, v, *sorted(set(g[u]) - {v}), *sorted(set(g[v]) - {u})]
            for n in np.flatnonzero(
                np.all(words[:, nodes] == [-3, 1, 1, 1, 0, 0], axis=1)
            ):
                q = words[n].copy()
                q[nodes] = [1, -3, 0, 0, 1, 1]
                assert F(q @ m.exact @ q, 18 * m.den) == prices[n]
                assert np.count_nonzero(field(m, q - words[n])) == 5
                assert set(np.flatnonzero(q == 1)) - set(data[s]["sites"][:9])
                moved.add(n)
        assert len(moved) == local[s]["counts"]["width5_moved"] == 7 + k
        witness = local[s]["gates"]["example"]
        assert F(witness["gradient"]) == prices[witness["input_index"]]
        assert (
            nx.number_connected_components(g.subgraph(sum(witness["groups"], []))) == 3
        )


def test_common_rest_obstruction(chart, launches):
    # Retain the old complete assignment search. Check its source, the
    # only clearance-four survivor and why neutral moves cannot rescue it.
    _, g, m = chart
    r = read("../../row_14/common_rest/result.json")
    assert r["manifest_sha256"] == read("match.json")["manifest_sha256"]
    assert r["index_sha256"] == clock.launch.PIN and r["path"] == list(clock.PATH)
    words = launches["14_neutral"]
    w = [F(q @ m.exact @ q, 18 * m.den) for q in words]
    s = r["spectrum"]
    assert len(set(w)) == s["distinct"] == 585
    assert s["by_clearance"] == [[1, 727], [2, 82], [4, 1]] and len(words) == 810
    (survivor,) = s["far"]
    (idx,) = survivor["input_indices"]
    z = survivor["colours"]
    a, b = survivor["lower"], survivor["external"]
    assert idx == 461 and w[idx] == F(survivor["work"]) == m.work((z, [a, b]))
    d = dict(nx.all_pairs_shortest_path_length(g))
    assert min(d[b][i] for i in [*z, a]) >= 4
    assert 1 in z and min(d[1][j] for j in z if j != 1) == 3
    assert sum(d[a][j] <= 2 for j in z) == 4
    for launch in r["launches"]:
        probs = clock.weight(launch["duty_x2"])
        assert (
            sum(probs[key] * v for key, v in zip(clock.KEYS, w, strict=True))
            * 10**9
            // 1
            == launch["N_mean"]
        )
        assert 0 < probs[clock.KEYS[idx]] < F(1, 10**12)
