"""A direct 90-colour check, primary custody, and held detector controls."""

import json
from functools import cache
from itertools import permutations, product

import numpy as np
import pytest

from ... import dynamics as v
from . import crossing as c


@pytest.fixture(scope="module")
def report():
    return c.report()


def test_receipt(report):
    def check(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for k in a:
                check(a[k], b[k])
        elif isinstance(a, (float, list)):
            np.testing.assert_allclose(a, b, atol=2e-12, rtol=0)
        else:
            assert a == b

    check(report, json.loads(c.OUT.read_text()))


@pytest.mark.parametrize("arm", ["P", "N"])
def test_primary_records_do_not_mark_colours(arm):
    trial = c.Trial(arm, c.panel()["depths"])
    assert len(trial.w) == 2520
    assert [
        sorted(c.ORDER.index(trial.edges[k][0]) for k in group)
        for group in trial.sector.layers
    ] == [[0, 4, 8], [1, 3, 5], [2, 6], [7]]
    for i in range(3):
        park, w = c.stock(arm, i)
        assert sorted([park, *w]) == [0, 1, 1, 1, 1, 1, 1, 4, 4, 5, 5]
        f = v.Q[park] + np.cumsum([v.Q[x] for x in w])
        flux = [f[c.ORDER.index(a)] for a, _ in trial.edges]

        def primary(a, flux=flux):
            return v.primary(a[np.argsort(c.ORDER)], trial.edges, flux)

        blank = primary(w)
        assert len(blank) == 7
        assert all(len(tape) == 9 for _, _, tape in blank)
        weights = {a.index(0): abs(z) ** 2 for (a, _, _), z in blank.items()}
        np.testing.assert_allclose(
            [weights[c.ORDER[k]] for k in range(2, 9)],
            np.array([2, 2, 4, 4, 2, 1, 1]) / 16,
        )
        for a, b in product(permutations((1, 2, 3)), repeat=2):
            x = w.copy()
            x[w == 1] = [*a, *b]
            for (out, links, tape), amp in primary(x).items():
                assert tuple(out[k] for k in c.ORDER if 1 <= out[k] <= 3) == a + b
                y = tuple(1 if 1 <= t <= 3 else t for t in out)
                assert blank[y, links, tape] == amp


@cache
def local(a, b, e):
    """Independent two-site exponential on each local charge orbit."""
    if (a, b) == (1, 1):
        b = 2
    result = v.release(v.launch((a, b), (e,)), [(0, 1)], 1)
    return result[(a, b), (e,), ()], (
        0 if a == b else result[(b, a), (e + v.Q[b] - v.Q[a],), ()]
    )


def test_one_tape_in_full_colour_basis():
    t = c.Trial("N", c.panel()["depths"])
    palette = sorted(set(permutations((1, 1, 2, 2, 3, 3))))

    def sign(a):
        return np.prod([np.sign(z - y) for i, y in enumerate(a) for z in a[i + 1 :]])

    # Keep one sharp primary placement and propagate without determinant compression.
    x = t.initial[:, 3:4]
    y = x[:, 0, :1] * np.array([sign(w[:3]) * sign(w[3:]) / 6 for w in palette])
    f = np.array(t.sector.fluxes)
    actions = []
    for k, (a, _) in enumerate(t.edges):
        i = c.ORDER.index(a)
        stay, hop = np.array(
            [local(w[i], w[i + 1], e) for w, e in zip(t.w, f[:, k], strict=True)]
        ).T
        p = 90 * t.sector.swaps[k, :, None] + np.arange(90)
        rank = (t.w[:, :i] == 1).sum(axis=1)
        for j in range(5):
            mask = (rank == j) & (t.w[:, i : i + 2] == 1).all(axis=1)
            perm = [
                palette.index(w[:j] + w[j : j + 2][::-1] + w[j + 2 :]) for w in palette
            ]
            p[mask] = 90 * t.sector.swaps[k, mask, None] + perm
        actions.append((p, stay, hop))
    for step in range(8):
        x = t.step(x, step)
        for k, (p, stay, hop) in enumerate(actions):
            if k in t.sector.layers[step % 4]:
                y = stay[:, None] * y + hop[:, None] * y.ravel()[p]
            else:
                y *= np.exp(-1j * f[:, k, None] ** 2 / 108)
    paired = [a[::2] == a[1::2] for a in palette]
    assert np.linalg.norm(y[t.tags][:, paired]) > 1e-4
    np.testing.assert_allclose(
        y[:, paired], x[:, 0] @ t.paired.T, atol=5e-15, rtol=1e-12
    )
    np.testing.assert_allclose(
        np.linalg.norm(y, axis=1), np.linalg.norm(x[:, 0], axis=1), atol=1e-14
    )


def test_joint_transfer_price_and_cut_control(report):
    for arm, rec in report["arms"].items():
        assert rec["tape_columns"] == 21
        assert rec["cut_tag_at_16"] < 1e-26
        stops = rec["stops"]
        assert stops["0"]["tag"] < 1e-26 and stops["4"]["tag"] < 1e-26
        assert stops["8"]["tag"] > rec["coherent_control_tag_at_8"] + 0.0004
        for stop in ("8", "12", "16"):
            row = stops[stop]
            assert sum(row["tagged_site_thirds"]) == pytest.approx(
                3 * (arm == "P"), abs=1e-12
            )
            for hole in ("hole_at_4", "hole_at_5"):
                e = row[hole]
                assert 0 < e["same_price_layout"] < e["tag"] < row["tag"]
                assert 0.49969 < e["cross_and_tag"] / e["tag"] < 0.50001
                assert (
                    0
                    < e["cross_and_end_same"]
                    <= e["cross_and_end_tag"]
                    < e["cross_and_tag"]
                )
        assert stops["16"]["hole_at_5"]["cross_and_end_same"] > 0.00024


def test_same_receipts_different_inner_charges(report):
    p = report["panel"]
    assert p["mobile"][4:7] == [1597151113, 1597151118, 1597151119]
    a, f = np.array(p["points"])[[7, 8]]
    np.testing.assert_array_equal(f - a, np.ones(4))
    for axis, key, af, ct in (
        ([1, 1, 1, 1], "standard_radii", 0, 1),
        ([30, 30, 10, 11], "other_radii", 0.5, 3 / 41),
    ):
        s = np.array(axis)
        assert np.ptp(s) / (s.max() + s.min()) == af
        assert p[key][9] == pytest.approx(ct)
    for k in ("standard_radii", "other_radii"):
        np.testing.assert_allclose(np.array(p[k])[[1, 5, 7]], 1)
    n = report["arms"]["N"]["stops"]
    assert (
        n["8"]["all_shell_thirds"][0] > 0.4 and max(n["8"]["all_shell_thirds"][1:]) < 0
    )
    charges = np.array(n["8"]["tagged_site_thirds"])
    assert charges[np.array(p["standard_radii"])[1:] <= 0.1].sum() < -0.12
    assert charges[np.array(p["other_radii"])[1:] <= 0.1].sum() > 0.25
    bins = np.array(p["standard_radii"])[1:].astype(int)
    assert np.all(
        np.bincount(bins, weights=n["16"]["tagged_site_thirds"]) * [1, -1, 1] > 0.2
    )
    pp = report["arms"]["P"]["stops"]
    assert np.all(np.bincount(bins, weights=pp["16"]["tagged_site_thirds"]) > 0.4)
    assert all(n[j]["total_A"] < pp[j]["total_A"] for j in n)


def test_matching_a_cannot_price_the_three_tags():
    # Each of three disjoint contacts has two different charges or loads,
    # hence eight distinct sharp words with the same swap adjacency in both trials.
    for arm, minority, hole in product(("N", "P"), range(3), (4, 5)):
        park, w = c.stock(arm, minority)
        if hole == 4:
            w[[4, 5]] = w[[5, 4]]
        spectra = []
        for colours in ([1, 1, 2, 2, 3, 3], [1, 2, 3, 1, 2, 3]):
            a = w.copy()
            a[a == 1] = colours
            assert np.all(c.identities(a)[:, 0] == c.identities(a)[:, 1]) == (
                colours[0] == colours[1]
            )
            rows = []
            for mask in range(8):
                x = a.copy()
                for bit, i in enumerate((0, 4, 8)):
                    if mask & (1 << bit):
                        x[i : i + 2] = x[i : i + 2][::-1]
                e = v.Q[park] + np.cumsum([v.Q[k] for k in x])
                assert e[-1] == 0
                rows.append((tuple(x), tuple(e)))
            assert len({w for w, _ in rows}) == 8
            spectra.append([e for _, e in rows])
        assert spectra[0] == spectra[1]


def test_earliest_possible_three_tags():
    # Each equal pair in a sharp word must draw from the two different
    # determinants. Forget all phases and allow every path through the layers.
    occupied = "LWLLWRRWR"
    words = {occupied[:i] + "_" + occupied[i:] for i in range(2, 9)}
    needed = set("LWR")
    counts = []
    for t in range(7):
        hits = 0
        for word in words:
            slots = word.replace("_", "")
            hits += all(set(slots[j : j + 3]) == needed for j in (0, 3, 6))
        counts.append((len(words), hits))
        for i in ((0, 4, 8), (1, 3, 5), (2, 6), (7,))[t % 4]:
            words |= {w[:i] + w[i : i + 2][::-1] + w[i + 2 :] for w in words}
    assert counts == [
        (7, 0),
        (48, 0),
        (216, 0),
        (474, 0),
        (732, 0),
        (1410, 0),
        (3174, 240),
    ]


def test_every_occupied_stop_and_visit_count(report):
    p = report["panel"]
    assert p["minimum_contacts"] == [2, 1, 2, 3, 2, 1, 0, 1, 2, 3, 2]
    for arm, r in report["arms"].items():
        data = np.array([r["tagged_profiles"][str(t)] for t in range(6, 17)])
        assert data[:, 0].min() > 0.00095
        np.testing.assert_allclose(
            data[:, 1:5].sum(axis=1), 3 * (arm == "P"), atol=1e-12
        )
        signs = (
            np.array([-1, -1, -1, -1, 1, -1, -1, 1, 1, 1, 1])
            if arm == "N"
            else np.ones(11)
        )
        assert (data[:, 1] * signs > 0.0118).all()
        for t in (8, 12, 16):
            z = r["stops"][str(t)]
            cuts = np.bincount(
                p["minimum_contacts"][1:], weights=z["tagged_site_thirds"]
            )
            np.testing.assert_allclose(
                data[t - 6, :5], [z["tag"], *cuts], atol=1e-12, rtol=0
            )
        if arm == "N":
            assert data[2, -1] > 0.25 and data[2, 1] < -0.12
            assert data[6, 1] < -0.05 and data[6, 1:3].sum() > 0.97
        else:
            assert data[5, -1] < -0.25 and data[5, 1] > 0.13
