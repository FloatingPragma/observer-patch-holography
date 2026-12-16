"""Price degeneracy from cut sums, signs from an independent parity solver."""

from itertools import permutations, product
import json

import numpy as np

from . import fragment_flight, translated_price as ex


def test_complete_touching_inventory():
    # Check actual cut lengths, including both exterior ends of the enrolled path.
    ties = []
    q = np.array([1, 1, -3])
    for x in range(4, 448):
        for word in permutations((x, x + 1, x + 2)):
            sites = np.zeros(446, dtype=int)
            sites[np.array(word) - 4] = q
            electric = np.cumsum(sites)[:-1] - 3
            price = int(electric @ electric)
            assert price == ex.launch.price(word)
            if price == 5581:
                ties.append(word)
    assert sorted(ties) == [
        (220, 221, 222),
        (221, 220, 222),
        (229, 230, 228),
        (230, 229, 228),
    ]


def test_reflection_at_signed_centre():
    q = np.array([1, 1, -3])

    def prices(x):
        sites = np.zeros(446, dtype=int)
        sites[x - 4] = q
        edge = np.cumsum(sites)[:-1]
        return tuple(int((edge + f) @ (edge + f)) for f in (-3, 0, 1))

    for word in permutations(range(218, 225), 3):
        x = np.array(word)
        mirror = 2 * (q @ x) // q.sum() - x
        assert prices(x) == prices(mirror)
    start = np.array([220, 221, 222])
    assert prices(2 * 221 - start)[0] - prices(start)[0] == 56
    assert prices(2 * 225 - start) == prices(start)


def test_matching_and_mismatch():
    record = json.loads(ex.OUT.read_bytes())
    assert record == json.loads(json.dumps(ex.receipt()))
    same, clear, short = (record["panels"][key] for key in ("same", "clear", "short"))
    assert same["cost"] == [0, 0] and same["witness"] > 74_900_000
    assert clear["cost"] == [28, 28] and clear["witness"] > 16_400_000
    assert short["cost"] == [0, 7] and short["witness"] < -165_500_000
    assert sum(record["touching_at_zero"][2:]) > 13_830_000
    assert all(row["dephased_witness"] < 0 for row in (same, clear, short))


def test_joint_sign_against_full_cone():
    data = json.loads(ex.OUT.read_bytes())
    _, schedule, _ = fragment_flight.work_order.chart()
    pos, rungs, phase, layers = fragment_flight.prepare(197, 243, schedule)
    cols = np.zeros((len(pos), 6), complex)
    start = np.flatnonzero((pos == (220, 221, 222)).all(axis=1))[-1]
    cols[start, [2, 5]] = 1
    for clock in range(91):
        turn = layers[clock % 7]
        for boundary in turn[2]:
            assert not cols[boundary].any()
        fragment_flight.visit(cols, phase, turn)
    assert np.max(abs((abs(cols) ** 2).sum(axis=0)[[2, 5]] - 1)) < 1e-11

    # Hold the store at one known initial level and retain its final level
    # as an orthogonal record. Combine the two signs of the positive colours.
    block = len(pos) // 3
    loc = {(tuple(x), i // block): i for i, x in enumerate(pos)}
    for row in data["panels"].values():
        words = list(product(*zip(*row["words"], strict=True)))
        prices = []
        amps = []
        for word in words:
            sites = tuple(sorted(word))
            i = loc[sites, sites.index(word[-1])]
            prices.append(rungs[i] - rungs[start])
            amps.append(
                (cols[i, 2] + (1 if word[0] < word[1] else -1) * cols[i, 5]) / 2
            )
        paths = np.zeros((8, 17582), complex)
        paths[np.arange(8), 12000 - np.asarray(prices)] = amps
        minus = (paths - paths[::-1]) / 2
        p = np.sum(abs(minus[[0, 7]]) ** 2)
        q = np.sum(abs(paths) ** 2)
        expected = (
            np.array([row["minus"], row["eight"], row["witness"]]) / data["scale"]
        )
        np.testing.assert_allclose([p, q, 2 * p - q], expected, atol=1e-11, rtol=0)
        np.testing.assert_allclose(
            abs(np.asarray(amps)) ** 2,
            np.array(row["placements"]) / data["scale"],
            atol=1e-11,
            rtol=0,
        )
