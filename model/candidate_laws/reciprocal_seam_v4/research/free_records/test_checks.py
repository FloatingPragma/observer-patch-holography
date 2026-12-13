"""Controls using the uncompressed local contact, plus independent energy checks."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, pairwise, permutations, product
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ...runner import check
from ..continuous_repair.law import Record, build, column
from . import box, companion, probe, release, split


def saved(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_text())


def test_literal_star():
    # Lift each of the six oriented columns on the complete native sphere.
    _, net = release.graph()
    edges = tuple(net.edges)
    links = release.routes(net)
    for centre in net:
        if net.degree(centre) != 3:
            continue
        m = release.star(net, centre)
        for w in (m, *[x for x, _ in release.steps(m, links)]):
            expected = dict(release.steps(w, links))
            for order in permutations((1, 2, 3)):
                tags = [0] * 80
                tags[w[0]] = 5
                for a, c in zip(w[1:4], order, strict=True):
                    tags[a] = c
                z = Record(tuple(tags), tuple(x - 128 for x in w[-1]), (0,) * 105)
                assert set(z.exterior(edges)) == {0}
                table = column(z, edges)
                assert table.pop(z) == len(expected)
                found = {}
                for y, x in table.items():
                    assert x == -1 and not any(y.collars)
                    seats = sorted(y.tags.index(t) for t in order)
                    signature = [order.index(y.tags[i]) for i in seats]
                    key = (y.tags.index(5), *seats, bytes(t + 128 for t in y.field))
                    found[key] = (-1) ** sum(
                        a > b
                        for i, a in enumerate(signature)
                        for b in signature[i + 1 :]
                    )
                assert found == expected


def test_direct_time():
    _, net = release.graph()
    words, r, k, d = release.compress(net, 0, 8)
    lengths = dict(release.nx.all_pairs_shortest_path_length(net))

    diam = np.array(
        [max(lengths[a][b] for a, b in combinations(w[:4], 2)) for w in words]
    )
    home = np.array([set(w[:4]) == set(words[0][:4]) for w in words])
    report = release.evolve(k, d, r, diam, home)
    for row, actual in zip(report, saved(release)["electric"], strict=True):
        state = np.zeros(len(words))
        state[0] = 1
        p = abs(expm_multiply(-1j * row["stop"] * (k + release.diags(d)), state)) ** 2
        assert abs(p[home].sum() - row["same_occupancy"]) < 1e-11
        assert (
            abs(p[diam <= 5].sum() - actual["diameter_cdf"][3])
            < row["probability_error"] + actual["probability_error"] + 1e-11
        )
    one = saved(release)["electric"][1]
    assert one["diameter_cdf"][3] - one["probability_error"] > 0.966
    assert one["same_occupancy"] + one["probability_error"] < 0.123
    assert release.sharp()[2]["outside_96"] < 1e-6
    # Alternating whole transfers, same four contiguous stocks. All lower ranks fail.
    for w in box.quartets():
        positions = [(216 + i, tag) for i, tag in enumerate(w)]
        for t in range(64):
            occupied = {a for a, _ in positions}
            moved = []
            for a, tag in positions:
                b = a + (-1 if (a + t) % 2 else 1)
                moved.append((a if b in occupied else b, tag))
            positions = moved
        assert positions[-1][0] - positions[0][0] + 1 > 96


def test_open_path_reduction():
    for w in (*box.quartets(), *split.EXAMPLES):
        n = len(w) + 3
        direct = Record(w + (0,) * 3, box.prefix(w)[1:] + (0, 0), (0,) * (n - 1))
        rows, _, _, h = build(direct, tuple(pairwise(range(n))))
        seats, H = box.hamiltonian(n, w)
        index = {tuple(m): i for i, m in enumerate(seats)}
        perm = [index[tuple(np.flatnonzero(r.tags))] for r in rows]
        assert sorted(perm) == list(range(len(seats)))
        np.testing.assert_allclose(H[perm][:, perm].toarray(), h.toarray(), atol=1e-12)
        np.testing.assert_array_equal(
            probe.links(seats, w, n)[perm], [r.field for r in rows]
        )


def test_aliases():
    data = saved(companion)
    rows = companion.names()
    assert len(rows) == data["total_words"] == 648
    assert (
        sum(len({p for p, _, _ in t}) > 1 for t in rows.values())
        == data["ambiguous"]
        == 522
    )
    for w, ways in rows.items():
        for p, j, a in ways:
            assert w[j] == 4 + p
            assert companion.patterns(p)[w[:j] + w[j + 1 :]] ** 2 == a
    for row, rev in zip(data["placements"], reversed(data["placements"]), strict=True):
        assert row["neutral_minus_positive"] < -0.05 and row["core_e"][0] > 0.18
        np.testing.assert_allclose(row["mean_price"], rev["mean_price"], atol=1e-11)
    w = tuple(data["common_orders"]["full"])
    _, h = box.hamiltonian(14, w)
    assert abs(box.minimum(h)[0] - data["common_orders"]["price"]) < 1e-10


def test_form_factor_control():
    # Compare the response matrix with a separate sum over ALL transitions.
    for w in box.quartets():
        seats, h = box.hamiltonian(9, w)
        es, u = np.linalg.eigh(h.toarray())
        f = probe.links(seats, w, 9)
        chi, _ = probe.susceptibility(h, es[0], u[:, 0], f)
        y = u[:, 1:].T @ (u[:, 0, None] * f)
        exact = (4 / box.DEN) * y.T @ (y / (es[1:] - es[0])[:, None])
        np.testing.assert_allclose(chi, exact, rtol=0, atol=1e-10)
        b = np.array([0, 1, 1, 1, 0, 0, 0, 0.0])
        v = probe.symmetric(h, es[0], u[:, 0], f, 0.005 * b)
        assert abs(v - (1 - b @ chi @ b / (b @ b))) < 1e-5
        voltage = probe.voltage(h, u[:, 0], f, b, 1e-6)
        assert abs(voltage - (1 - b @ chi @ b / (b @ b))) < 1e-7
    cases = saved(probe)["orders"]
    for row, rev in zip(cases, reversed(cases), strict=True):
        for a, b in zip(row["widths"], rev["widths"], strict=True):
            assert abs(a["linear"] - b["linear"]) < 1e-5
            if "middle_voltage" in a:
                assert abs(a["middle_voltage"] - a["middle_linear"]) < 0.0002
    assert [
        min(row["widths"], key=lambda w: w["without_lowest"])["links"] for row in cases
    ] == [20, 4, 4, 20]
    assert cases[1]["first"]["fraction"] > 0.997
    assert cases[0]["first"]["fraction"] < 1e-5


def test_literal_join():
    # Two neutral four-stock fragments, all first addresses, gap amplitudes
    # and all boundary leakage accounted for by literal finite-path columns.
    w = (1, 5, 1, 1) * 2

    def shape():
        yield (0, 0, 0), 4
        yield (1, 0, 0), 3
        yield (0, 0, 1), 2

    def energy(z):
        return sum(
            x
            * (len(list(split.moves(m))) * x - sum(z.get(y, 0) for y in split.moves(m)))
            for m, x in z.items()
        )

    z = dict(shape())
    norm = sum(a * a for a in z.values())
    a = F(4 * 2, norm)
    b = F(4 * 3, norm)
    for shift in (0, 1):
        source = defaultdict(int)
        for (u, x), (v, y), k, i in product(shape(), shape(), range(3), range(3)):
            m = u + (k + shift,) + v
            seats = np.cumsum((1 + i, *(t + 1 for t in m)))
            tags = [0] * 18
            for pos, t in zip(seats, w, strict=True):
                tags[pos] = t
            assert min(seats) > 0 and max(seats) < 17
            record = Record(tuple(tags), box.prefix(tags)[1:-1], (0,) * 17)
            source[record] = x * y * (3 - k) * (2 - abs(i - 1))
        total = sum(v * v for v in source.values())
        edges = tuple(pairwise(range(18)))
        price = 0
        for r, x in source.items():
            price += sum(
                x * int(d) * source.get(t, 0) for t, d in column(r, edges).items()
            )
        expected = (
            F(2 * energy(z), norm)
            - split.gain(a, b, 3)
            + 2 * b * F(2, 6)
            + shift * F(18, 14)
        )
        assert F(price, total) == expected
    assert split.gain(F(1), F(1), 360) < 0
    assert split.gain(F(1), 1 - F(1, 171), 360) > 0


def test_breakup():
    data = split.run()
    check(data, saved(split))
    for trial in data["trials"]:
        assert trial["margin"] > 0.029 and trial["in_96_min"] > 0.02
        assert (
            trial["shifted_trial_min"]
            > trial["independent_trial"]
            > trial["free_floor"]
        )
        assert trial["free_floor"] > trial["joined_trial"] + 0.029
