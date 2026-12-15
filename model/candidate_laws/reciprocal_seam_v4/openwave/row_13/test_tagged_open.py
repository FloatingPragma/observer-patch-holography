"""Independent support, price and coherent propagation checks at the first two-gap stop."""

from itertools import combinations, product
import json

import numpy as np
import pytest

from . import tagged_open as q


def test_charge_floor():
    for side in "NP":
        best = {}
        for chosen in range(3):
            rows = []
            for weak in product(range(3), repeat=3):
                charges = [1] * 9
                for i, j in enumerate(weak):
                    charges[3 * i + j] = 0 if ((i == chosen) == (side == "N")) else -3
                price = (np.cumsum(charges) - 3 * (side == "P")) ** 2
                assert price[-1] == 0
                rows.append((sum(price), price[2], price[5]))
            assert len({r[1:] for r in rows}) == 1
            best[chosen] = min(rows)
        assert list(best.values()) == (
            [(12, 4, 1), (12, 1, 1), (12, 1, 4)]
            if side == "N"
            else [(39, 16, 4), (12, 1, 4), (12, 1, 1)]
        )


def test_first_possible_stop():
    holders, slot = q.n.chart()
    data = json.loads(q.OUT.read_bytes())
    assert data["manifest"] == json.loads(q.n.f.OUT.read_bytes())["manifest"]
    assert data["slots"] == slot[-11:].tolist()
    assert data["holders"] == holders[-12:]
    # Follow all occupancy patterns, including every allowed move or stay.
    patterns = {
        tuple(k for k in range(446, 456) if k != hole) for hole in range(446, 456)
    }
    for count in range(1, 10):
        for k in np.flatnonzero(slot == (count - 1) % 7 + 1):
            if k < 443:
                continue
            new = set()
            for old in patterns:
                new.add(tuple(sorted(i + int(i == k) - int(i == k + 1) for i in old)))
            patterns.update(new)
        assert min(min(p) for p in patterns) >= (445 if count < 9 else 444)
        ok = {p for p in patterns if p[3] - p[2] > 1 and p[6] - p[5] > 1}
        if count < 9:
            assert not ok
    assert {tuple(sorted(set(range(444, 456)) - set(p))) for p in ok} == {
        (444, 448, 452),
        (445, 448, 452),
    }


def bounds(a):
    a, b, c, d = np.asarray(a).T / q.SCALE
    z = (a + b) / 2
    delta = np.sqrt((a - z) ** 2 + (c - z) ** 2 + (d - z) ** 2)
    return z - delta, z + delta


@pytest.mark.parametrize("side", ["N", "P"])
def test_rates(side):
    receipt = json.loads(q.OUT.read_bytes())
    assert receipt["scale"] == q.SCALE
    r = receipt[side]
    assert bounds(r["free_both"])[0] > (0.00618 if side == "N" else 0.00423)
    assert bounds(r["marked_repeat"])[0] > (0.00064 if side == "N" else 0.00042)
    assert min(bounds(r["repeat_by_minority"])[0]) > 5e-6
    assert bounds(r["measurement_debit"])[0] > 0.300
    assert bounds(r["extra_debit"])[0] > 0.123
    for k in ("free", "marked"):
        lo, hi = bounds(r[k + "_prices"])
        assert lo[-1] > max(hi[:-1])
    for arm in ("free", "marked"):
        y = np.array(r[arm + "_layout"])
        odd = np.array(r[arm + "_odd"])
        t = np.array(r[arm + "_both"])
        assert max(abs(5 * odd - 3 * y)) <= 4
        witness = t + 10 * odd - (37 / 6) * y
        assert bounds(witness)[0] > (0.0034 if arm == "free" else 0.00249)
        assert bounds(t - y / 2)[0] > 0.00112
    _, slot = q.n.chart()
    got = q.observations(side, slot)
    assert got.keys() == r.keys()
    for key, z in r.items():
        np.testing.assert_allclose(
            np.array(got[key]) / q.SCALE, np.array(z) / q.SCALE, atol=2e-10, rtol=0
        )


@pytest.mark.parametrize(
    "side,arm,percent",
    [("N", "free", 67), ("P", "free", 57), ("N", "marked", 46), ("P", "marked", 41)],
)
def test_weight_given_terminal_layout(side, arm, percent):
    # The marked arm pools all first answers, including a failed launch tag.
    raw = json.loads(q.OUT.read_bytes())
    assert raw["scale"] == q.SCALE == 10**12
    j, o, b = (raw[side][arm + suffix] for suffix in ("_both", "_odd", "_layout"))
    assert (1 + 10 + 37 / 6) * (0.000060 + 4e-8) < 0.00104
    assert bounds(b)[0] > 0.000061
    w = np.array(j) + 10 * np.array(o) - (37 / 6) * np.array(b)
    k = (5 / 6) * percent / 100
    assert bounds(w - k * np.array(b))[0] > 0.00104 + k * 0.000061

    # Independently test positive definiteness using Python integers.
    # In units of 1/(600*10^12), subtract both worst-case allowances.
    a, d, plus, phase = (
        600 * (hit + 10 * odd - 1_040_000_000)
        - 3700 * layout
        - 5 * percent * (layout + 61_000_000)
        for hit, odd, layout in zip(j, o, b, strict=True)
    )
    assert a > 0
    assert 4 * a * d > (2 * plus - a - d) ** 2 + (2 * phase - a - d) ** 2


def test_entanglement_threshold():
    # All six-qutrit inputs, no singlet or name-count prior on the controls.
    blocks = {}
    for w in product(range(3), repeat=6):
        blocks.setdefault(tuple(w.count(j) for j in range(3)), []).append(w)
    roots = (0, 3, 5, 9, 15)
    unit = np.prod([-3 - k for k in roots])
    for counts, words in blocks.items():
        eye = np.eye(len(words), dtype=np.int64)
        ids = {w: i for i, w in enumerate(words)}

        def flip(i, j):
            dest = []
            for w in words:
                v = list(w)
                v[i], v[j] = v[j], v[i]
                dest.append(ids[tuple(v)])
            return eye[dest]

        total = sum(flip(i, j) for i, j in combinations(range(6), 2))
        p = eye
        for k in roots:
            p = p @ (total - k * eye)
        assert not ((total + 3 * eye) @ p).any()
        if counts != (2, 2, 2):
            assert not p.any()
            continue
        assert np.trace(p) == 5 * unit
        for i in (0, 2, 4):
            p = p @ (eye + flip(i, i + 1))
        assert np.trace(p) == 8 * unit
        # Choose a nonzero column of the joint projector. The reduced
        # normalized matrices have all nonzero eigenvalues equal to 1/6.
        psi = np.zeros((3,) * 6, dtype=object)
        column = p[:, np.argmax(np.abs(np.diag(p)))].astype(object)
        psi[tuple(np.array(words).T)] = column
        assert (psi**2).sum() > 0
        for i in (0, 2, 4):
            m = np.moveaxis(psi, [i, i + 1], [0, 1]).reshape(9, 81)
            r = m @ m.T
            assert np.array_equal(6 * (r @ r), np.trace(r) * r)
