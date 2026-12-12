"""Check the opening against the Python law and the probabilities in the number basis."""

from fractions import Fraction as F
import json
from math import asin, atan2
import numpy as np
from scipy.linalg import expm
import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support.medium import (
    measure as m,
)

DATA = json.loads(m.OUT.read_text())
NATIVE = DATA["native"]
BASE, WIDE = json.loads(m.reference.OUT.read_text())["charts"][:2]
A, H, T = m.A, m.H, m.T


def test_replay_and_separation():
    assert m.run() == DATA and DATA["rest_energy"] is None
    for site, gap in [(A, 1 / 12), (T, 2 / 21)]:
        line = DATA["lines"][str(site)]
        zero, one, n99, n113 = line["rates"]
        assert [r["wait"] for r in line["rates"]] == [0, 1, 99, 113]
        assert abs(line["one_record_inference"] - gap) < 1e-12
        x, y = one["vacuum"]
        assert abs(3 * atan2(y - one["marked"], x - one["marked"]) - gap) < 1e-12
        assert 3 * asin(2**1.5 * 1e-4 / one["marked"]) < 1 / 168
        assert zero["unfiltered"] == [1, 0.5]
        assert zero["tag_only"][0] != zero["vacuum"][0]
        assert one["tag_only"] != one["vacuum"] != one["unfiltered"]
        assert (
            zero["vacuum"][0]
            > zero["marked"]
            > min(n99["vacuum"][0], n113["vacuum"][0])
        )
        if site == A:
            assert (
                zero["tag_only"][0] == 1 and n113["vacuum"][0] < 2e-6 < n99["vacuum"][0]
            )
        else:
            assert n99["vacuum"][0] < 4e-7 < n113["vacuum"][0]


def test_opening_and_transpositions():
    # Check which comparisons could split before the first strict service.
    stocks = {int(i): t for i, t in NATIVE["initial"].items()}
    openings = [
        (x, y)
        for x, y, _ in BASE["links"]
        if len(repair_terms(stocks[x], stocks[y])) > 1
    ]
    assert sorted(openings) == [(A, m.B), (A, H)]
    order = sorted(
        (r["rank"], r["peer"][0], r["guard"], r["transfer"])
        for r in NATIVE["contacts"]
        if r["source"][0] == A
    )
    assert order == [(4, H, 1, 0), (5, m.B, 0, 0)]
    for target, key in [(H, "opening"), (m.B, "other_first")]:
        total = F(0)
        for t, hit in zip(
            repair_terms(stocks[A], stocks[target]), NATIVE[key], strict=True
        ):
            assert hit["term"] == dict(
                left=t.left,
                right=t.right,
                changeThirds=t.flux,
                amplitudeHalves=int(2 * t.amplitude),
                coin=t.collar[0],
                collar=t.collar[1],
            )
            before = stocks.copy()
            before[A], before[target] = t.left, t.right
            for (x, y, v), w in zip(BASE["links"], hit["field"], strict=True):
                assert F(w) == F(v) + int((x, y) == (A, target)) * t.flux
                assert len(repair_terms(before[x], before[y])) == 1
            if before[H] == 5:
                total += F(int(t.amplitude * 2), 2) ** 2
        assert total == (F(1, 2) if target == H else 0)
    stocks[A], stocks[H] = 4, 5
    for site, path, hit in zip(
        [A, T], DATA["paths"], NATIVE["deliveries"], strict=True
    ):
        after = stocks.copy()
        delta = {(x, y): 0 for x, y, _ in BASE["links"]}
        for (x, y), shift in zip(path, hit["shifts"], strict=True):
            t = swap_term(after[x], after[y])
            assert t.flux == shift
            delta[min(x, y), max(x, y)] += shift if x < y else -shift
            after[x], after[y] = t.left, t.right
        assert after == {**stocks, H: 4, site: 5}
        assert list(map(str, delta.values())) == hit["kick"]


def cuts(chart):
    edges = [(x, y) for x, y, v in chart["links"]]
    sites = sorted(set(sum(chart["faces"], [])))
    d = [[int(x == a) - int(x == b) for a, b in edges] for x in sites]
    loops = [list(zip(f, f[1:] + f[:1], strict=True)) for f in chart["faces"]]
    rows = [[int(e in w) - int(e[::-1] in w) for e in edges] for w in loops]
    inv = sp.Matrix(d[:-1] + rows).inv()
    return sites, inv, rows


def test_placement_costs():
    for chart, key in [(BASE, "with_vacancies"), (WIDE, "wider")]:
        sites, inv, rows = cuts(chart)
        for label, value in DATA[key].items():
            q = [
                (
                    -3
                    if i in (int(label), m.FIXED)
                    else int(NATIVE["initial"].get(str(i)) == 1)
                )
                for i in sites
            ]
            e = inv * sp.Matrix(q[:-1] + [0] * len(rows))
            assert sum(q) == 0 and str(e.dot(e) / 36) == value
    base = DATA["with_vacancies"]
    assert DATA["stationary"] == {str(x): base[str(x)] for x in (A, H, T)}
    assert sorted(map(F, base.values()))[:3] == [F(271, 1008), F(49, 144), F(355, 1008)]
    assert base["1553752689"] == "49/144"
    wide = {int(k): F(v) for k, v in DATA["wider"].items()}
    assert wide[H] < wide[T] < wide[A] and wide[A] - wide[H] == F(1, 12)


def test_projected_arrivals_in_number_basis():
    # Keep all three axes, including both degenerate ones. Exponentiate each
    # electric translation and apply the number rotations in both time orders.
    matrix = np.asarray(cuts(BASE)[2], float)
    _, s, axes = np.linalg.svd(matrix, full_matrices=False)
    frequency = s * np.sqrt(1 - s**2 / 36)
    turns = 2 * np.arcsin(s / 6)
    levels = np.arange(13)
    b = np.diag(np.sqrt(levels[1:]), 1)

    def translate(write):
        return np.array(
            [expm(a * (b.T - b)) for a in axes @ write / np.sqrt(36 * frequency)]
        )

    def product(cols):
        a, x, y = cols
        return np.kron(np.kron(a, x), y)

    write = np.array(
        [
            float(F(x) - F(v))
            for x, (_, _, v) in zip(
                NATIVE["opening"][0]["field"], BASE["links"], strict=True
            )
        ]
    )
    start = translate(write)[:, :, 0]
    p = abs(product(start)[0]) ** 2
    assert 0.97 < p < 0.98
    assert abs(DATA["joint_opening"]["lower_at_H_vacuum"] - p / 2) < 1e-13
    assert abs(DATA["joint_opening"]["radiation"] - (1 - p) / 2) < 1e-13
    for i, site in enumerate((A, T)):
        swap = translate(np.array(NATIVE["deliveries"][i]["kick"], float))
        line = DATA["lines"][str(site)]
        gap = F(DATA["stationary"][str(site)]) - F(DATA["stationary"][str(H)])
        for row in line["rates"]:
            n = row["wait"]
            phase = np.exp(-1j * n * float(gap) / 3)
            rot = np.exp(-1j * n * np.outer(turns, levels))
            early = phase * product(rot * swap[:, :, 0])
            late = product(swap[:, :, 0])
            # Same H herald with no incoming vacuum projection.
            raw_early = phase * product(rot * np.einsum("ijk,ik->ij", swap, start))
            raw_late = product(np.einsum("ijk,ik->ij", swap, rot * start))
            for k, v in enumerate((1, -1j)):
                arrival = (early + v * late) / 2
                assert abs(abs(arrival[0]) ** 2 - row["vacuum"][k]) < 2e-12
                assert abs(np.vdot(arrival, arrival) - row["unfiltered"][k]) < 2e-12
                assert (
                    abs(
                        abs(raw_early[0] + v * raw_late[0]) ** 2 / 4
                        - row["tag_only"][k]
                    )
                    < 2e-12
                )
                assert (
                    abs((abs(early[0]) ** 2 + abs(late[0]) ** 2) / 4 - row["marked"])
                    < 2e-12
                )
