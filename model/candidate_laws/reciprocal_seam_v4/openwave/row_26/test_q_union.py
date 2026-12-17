"""Compare contact signs with the final counts and check their regional balances."""

import json
from itertools import combinations, product
from math import asin, comb, log, pi

import numpy as np

from . import q_release as q
from . import q_union as u
from .test_q_tangents import launch

TOL = 6e-14
REGIONS = tuple(r for k in range(7) for r in combinations(u.HOMES, k))
L = log(2)


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=TOL)


def law(homes, p, which):
    i, j = which
    return (
        1
        / 8
        * (
            1
            + (2 * p - 1)
            * (1 if (u.PAIRS[i][0] in homes) == (u.PAIRS[j][0] in homes) else -1)
        )
    )


def check_counts(out, signs):
    # One bank measures a total. Another reads an interference sign.
    for (a, b), sign in signs.items():
        close(sign, sum(r for w, r in out.items() if (a in w) == (b in w)))
    for region in REGIONS:
        k = len(region)
        m = len(u.splits(region))
        n0 = (k - m) // 2
        rate = np.zeros(m + 1)
        direct = 0.0
        for w, prob in out.items():
            j = len(set(w).intersection(region))
            direct += prob * (j * (3 - j) + (k - j) * (3 - k + j)) / 2
            rate[j - n0] += prob
        close(direct, u.boundary(signs, region))
        z = u.edge_value(signs, region)
        close(z, sum(v * log(comb(m, i)) for i, v in enumerate(rate)))
        d = sum(v * log(v * 2**m / comb(m, i)) for i, v in enumerate(rate) if v > 0)
        close(u.entropy(out, region, False) + z, m * L - d)
        assert d >= -TOL


def test_discount_on_all_regions_and_phase_control():
    receipt = json.loads(u.OUT.read_text())
    new = u.report()
    assert receipt["manifest"] == new["manifest"]
    assert receipt["addresses"] == new["addresses"]
    assert receipt["mixed_ADB_columns"] == new["mixed_ADB_columns"]
    assert receipt["unions_columns"] == new["unions_columns"]
    for key, val in receipt["mixed_ADB"].items():
        close(val, new["mixed_ADB"][key])
    reference = new["runs"]["half"]
    for key, p in zip(
        ("quarter", "half", "three_quarters", "phase_control"),
        (0.25, 0.5, 0.75, 0.5),
        strict=True,
    ):
        run = new["runs"][key]
        for bank in run:
            assert run[bank].keys() == receipt["runs"][key][bank].keys()
            for k, v in run[bank].items():
                close(v, receipt["runs"][key][bank][k])
        close(run["active"]["swap_means"], [0] * 3)
        close(run["active"]["total"] / 6, 14 / 108 + 3 * pi / 4)
        for word, r in run["sharp"].items():
            close(r, law(word, p, (0, 1)))
        check_counts(run["sharp"], run["exchange"])
        loss = p * log(2 * p) + (1 - p) * log(2 * (1 - p))
        for region in REGIONS:

            def value(entry, r=region):
                return u.entropy(entry["sharp"], r, True) + L * u.boundary(
                    entry["exchange"], r
                )

            changed = all(len(set(z).intersection(region)) == 1 for z in u.PAIRS[:2])
            close(value(reference) - value(run), loss if changed else 0.0)


def test_full_price_controls_on_identical_reference():
    sector, h, _ = u.apparatus()
    sources = list(u.phase_sources(sector, h))
    idx = [k for k, _ in u.outputs(sector, h)]
    assert len(idx) == 8 and len(sector.words) == 20
    for s, entry, stop, p, _ in sources:
        close(abs(entry[idx]) ** 2, [1 / 8] * 8)
        close(sector.electric[idx], np.full(8, 14 / 108))
        target = "".join(
            sorted(pair[int(side == 1)] for side, pair in zip(s, u.PAIRS, strict=True))
        )
        close(p[target], 1)
        for signs in product((-1, 1), repeat=3):
            for state in (entry, stop):
                projected = state
                for j, sigma in enumerate(signs):
                    projected = (projected + sigma * projected[sector.swaps[j]]) / 2
                close(np.vdot(projected, projected).real, 1 / 8)
    # Read and forget every initial label. All biases vanish.
    for k in idx:
        close(abs(sector.evolve(1, np.eye(20)[k])[idx]) ** 2, [1 / 8] * 8)
    for which in combinations(range(3), 2):
        for t in (-1.0, -0.5, 0.0, 0.5, 1.0):
            p, signs = u.mixed(sources, which, t)
            for word, r in p.items():
                close(r, law(word, (1 + t) / 2, which))
            check_counts(p, signs)


def test_overlapping_cuts_and_held_preparations():
    sector, h, _ = u.apparatus()
    eps = 1e-5
    for i, j in combinations(range(3), 2):
        other = 3 - i - j
        slopes = {}
        for side in (-1, 1):
            psi, p = u.trial(sector, h, asin(2 * side * eps) / 2, (i, j))
            signs = u.crossing(sector, psi)
            for a, b, c in product(u.PAIRS[i], u.PAIRS[j], ("", *u.PAIRS[other])):
                r = a + b + c
                y = np.array(
                    [
                        u.entropy(p, r, False),
                        u.entropy(p, r, True),
                        u.boundary(signs, r),
                        u.edge_value(signs, r),
                    ]
                )
                slopes[r] = slopes.get(r, 0) + side * y / (2 * eps)
        for suffix in ("", *u.PAIRS[other]):
            rows = [slopes[a + b + suffix] for a, b in product(u.PAIRS[i], u.PAIRS[j])]
            mix = np.array([1, -1, -1, 1]) @ np.array(rows) / 4
            slope = log(3) / 2 if suffix else L
            expected = [slope, L if j == 1 else 0.0, -1.0, -slope]
            np.testing.assert_allclose(mix, expected, rtol=0, atol=4e-10)
            # An arbitrarily rescaled ordinary cut attains the minimax residual.
            scale = (L + log(3) / 2) / 2
            np.testing.assert_allclose(
                abs(mix[0] + scale * mix[2]), L - scale, rtol=0, atol=4e-10
            )


def test_original_four_home_directions():
    _, _, panel, ids = q.apparatus()
    for b, c, d in product((-0.25, 0, 0.25), repeat=3):
        stop = panel.evolve(2, launch(panel, ids, b, c, d))
        p = float(sum(abs(stop[ids[1:3]]) ** 2))
        signs = u.crossing(panel, stop, ("BC", "AB", "CD"), "ABCD")
        close([signs["AB"], signs["CD"]], [0, 0])
        close([signs["AC"], signs["BD"]], [p, p])
        close([u.boundary(signs, r) for r in ("AC", "BC")], [1 - p, p])
