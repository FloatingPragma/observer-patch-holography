"""Independent all-input overlap algebra and the three charged replay panels."""

import json

import numpy as np

from . import neutral_stress as ns
from . import visitor_clock as vc

n = ns.nb


def w(j, t):
    x, y = vc.overlaps(j, t)
    return n.ID + y - x


def test_wall_to_centre_and_common_score():
    q, _, _ = ns.frame(0)
    middle = n.pull(n.B, n.P[2])
    for wing, core, end, half in [(2, 3, 0, q[:3]), (5, 4, 4, q[3:])]:
        prices = [n.pull(vc.prefix(t), n.P[end]) for t in (0, 2, 4)]
        wings = []
        for t in (0, 2):
            v = w(wing, t)
            np.testing.assert_array_equal(v, w(wing, t + 1))
            np.testing.assert_array_equal(
                v,
                1.5 * n.pull(vc.prefix(t), n.P[(end + 1) if end == 0 else 3])
                + sum(prices[t // 2 : t // 2 + 2]),
            )
            wings.append(v)
        for reverse in (False, True):
            total, held = vc.side(wings, w(core, 1 + int(reverse)), prices, reverse)
            np.testing.assert_array_equal(total, 9 * n.pull(n.B, half.sum(axis=0)))
            np.testing.assert_array_equal(held, 9 * middle)


def test_missing_end_and_missing_date():
    steady, _ = n.steady_basis()
    full = [
        n.ID,
        *[op for t in (0, 1) for j in range(2, 6) for op in vc.overlaps(j, t)],
    ]

    def restrict(v):
        return n.flat(v, 2**18) * steady.transpose()

    assert restrict(full).rank() == 5
    assert restrict([*full, n.Q]).rank() == 6
    for t in (0, 1):
        residual = 3 * n.Q - 2 * sum(w(j, t) for j in range(2, 6)) - 20 * n.P[0]
        assert restrict([residual]).is_zero()
    for pattern in ((1, 1, 1, 1), (0, 0, 1, 1), (0, 1, 1, 1)):
        single = [
            n.ID,
            *[op for j, t in enumerate(pattern, 2) for op in vc.overlaps(j, t)],
        ]
        single.extend([*n.P[::4], *n.pull(n.F, n.P[::4])])
        assert n.flat(single, 2**16).rank() == 13
        assert n.flat([*single, n.Q], 2**16).rank() == 14


def test_active_histories_and_pressure_control():
    indices = [n.WORDS.index(tuple(map(int, word))) for word in vc.WORDS]
    for t in (0, 1):
        law = [n.ID]
        for p in n.P[1 - t :: 2]:
            law = [op @ a for op in law for a in (p, n.ID - p)]
        rates = n.pull(vc.prefix(t), np.stack(law))[:, indices, indices]
        np.testing.assert_array_equal(rates[:, 0], rates[:, 1])
    h = ns.frame(1)[2].sum(axis=0)
    for op, value in [(h, 1), (n.G, 7 / 4)]:
        np.testing.assert_array_equal(op[indices, indices], [value, value])
    np.testing.assert_array_equal(n.Q[indices, indices], [4, 6])


def test_measured_panels_and_pilot_controls():
    data = vc.receipt()["guides"]
    old = json.loads(vc.OUT.read_text())["guides"]
    for entry, cuts in [
        ("1235", [1, 1, 3, 1]),
        ("1544", [2, 2, 1, 1]),
        ("21352", [2, 3, 3, 1]),
    ]:
        panel = data[entry]
        assert panel["cuts"] == cuts
        assert panel["visitors"] == old[entry]["visitors"]
        for row in panel["calibration"]:
            x = np.array(row["pilots"])
            np.testing.assert_allclose(
                np.c_[np.ones(3), x] @ row["weights"], [0, 1, 1.5], atol=1e-11, rtol=0
            )
        for k, trial in enumerate(panel["trials"]):
            np.testing.assert_allclose(trial["Q"], 4 + 2 * k, atol=1e-11, rtol=0)
            assert trial["held_34"] == (15 + 24 * k) / 64
            for i, side in enumerate(trial["sides"]):
                recorded = old[entry]["trials"][k]["sides"][i]
                np.testing.assert_allclose(
                    side["raw_home"], recorded["raw_home"], atol=1e-11, rtol=0
                )
                np.testing.assert_allclose(side["half"], 2 + k, atol=1e-11, rtol=0)
                np.testing.assert_allclose(
                    side["predicted_34"], trial["held_34"], atol=1e-11, rtol=0
                )
