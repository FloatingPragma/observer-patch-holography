"""Check a signed corridor bound and a controlled positive triple witness."""

from fractions import Fraction as R
from itertools import combinations, product
import json
from math import pi, sin

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import eigsh, expm_multiply

from . import neutral_reach as n

DATA = json.loads(n.OUT.read_bytes())
FREE = {"N": R(1321, 1000), "P": R(1335, 1000)}
UNIT = DATA["unit"]


def test_unpulsed_ceiling():
    # Rational upper enclosures from each four-observation comparison.
    for side in "NP":
        for index, row in enumerate(DATA[side]["free"]):
            a, b, x, y = [
                (v + R(1570796327, 10**9) * sum(w[j] for w in row["odd"].values()))
                / UNIT
                for j, v in enumerate(row["electric"])
            ]
            if side == "N" and index == 0:
                h = R(873, 1000) + 4 * R(12, 10**5) + R(1, 10**7)
                assert (
                    a > h
                    and b > h
                    and (a - h) * (b - h)
                    > (x - (a + b) / 2) ** 2 + (y - (a + b) / 2) ** 2
                )
            # First bound the pi/2 substitution uniformly in operator norm.
            d = FREE[side] - 4 * R(12, 10**5) - R(1, 10**7)
            assert (
                min(d - a, d - b) > 0
                and (d - a) * (d - b) > (x - (a + b) / 2) ** 2 + (y - (a + b) / 2) ** 2
            )


def test_any_gap():
    for side in "NP":
        base = 0 if side == "N" else -3
        lowers = 2 + base // 3
        peak = FREE[side] + R(446 * base**2, 108)
        for p, lower, u in product(range(7), range(lowers + 1), range(4 - lowers)):
            if not 0 < p + lower + u < 9:
                continue
            q = p - 3 * lower
            # Any successful charge, even without requiring singlets.
            if q == 0 or (side == "P" and q > 0):
                continue
            cost = R(99 * 268 * (base + q) ** 2, 100 * 108)
            assert cost - peak > (R(113, 100) if side == "N" else R(80, 100))
            if p % 3 == 0:
                assert cost - peak > (R(2078, 100) if side == "N" else R(4993, 100))


def test_common_gap():
    holders, slots = n.chart()
    assert (holders[161], holders[430]) == (1557806329, 1557804680)
    outer = set(range(144, 160))
    inner = set(range(435, 451))
    packet = set(range(20, 121))
    # Prepare at the B boundary by pulling back one A. Include the entire
    # support even at intermediate deployment of the conserving switches.
    for t in (1, 1, 2, 3, 4, 5, 6, 7):
        for k, visit in enumerate(slots):
            if visit == t:
                for region in (packet, outer, inner):
                    if k in region or k + 1 in region:
                        region.update((k, k + 1))
        assert max(packet) <= 121 and min(outer) >= 143
        assert max(outer) <= 160 and min(inner) >= 431
    # On P only a prefix through the first quartet and the final 24 cuts
    # can have nonzero flux. The fixed parked contribution cancels.
    assert 446 * 9 / 108 - (185 * 9 / 108 + 9 * pi / 2 + error()) > 7


def error():
    pulse = 4 * sin(pi / 524288) + 1e-5
    assert pulse < 0.000035 and pulse**2 < 1e-8
    return 167 * (pulse + sin(pi / 262144) ** 2) + 0.00012


def quartet(start, first, last):
    """N quartet with three alternating positives and one lower."""
    _, slots = n.chart()
    size = last - first + 1
    places = np.array(list(combinations(range(size), 4)))
    blocks = np.zeros((len(places), 4, size), int)
    for weak, j in product(range(4), repeat=2):
        blocks[np.arange(len(places)), weak, places[:, j]] = 2 if j == weak else 1
    w = blocks.reshape(-1, size)
    stride = 3 ** np.arange(size)
    w = w[(w @ stride).argsort()]
    code = w @ stride
    flux = np.cumsum(np.array([0, 1, -3])[w], axis=1)
    electric = diags(np.sum(flux**2, axis=1) / 108, format="csr")
    layers = [electric.copy() for _ in range(7)]
    for k, visit in enumerate(slots[first:last]):
        target = code + (w[:, k + 1] - w[:, k]) * (stride[k] - stride[k + 1])
        dest = code.searchsorted(target)
        assert np.array_equal(code[dest], target)
        sign = np.where((w[:, k] == 1) & (w[:, k + 1] == 1), -1, 1)
        swap = csr_matrix((sign, (np.arange(len(w)), dest)), shape=electric.shape)
        layers[visit - 1] += pi / 4 * (diags(np.ones(len(w))) - swap)

    # A concrete trial vector, used only as a supplied preparation.
    selected = w[:, start - first : start - first + 16].astype(bool).sum(1) == 4
    trial = electric + sum(h - electric for h in layers) / 3
    small = trial[selected][:, selected]
    assert small.shape == (7280, 7280)
    lam, v = eigsh(small, k=1, which="SA", v0=np.ones(small.shape[0]), tol=1e-10)
    assert np.linalg.norm(small @ v - lam * v) < 1e-9
    x = np.zeros(len(w), complex)
    x[selected] = v[:, 0]
    blank = (w[:, 0] == 0) & (w[:, -1] == 0)

    # Both the A and B means can be read at their common boundary. The
    # before-A launch is its exact A inverse, with no advance detector.
    launch = expm_multiply(1j * layers[0], x)
    assert np.linalg.norm(launch[~blank]) < 1e-14
    rates = []
    x = launch
    for visit, h in enumerate(layers, 1):
        rates.append(np.vdot(x, h @ x).real)
        # Separately use the registered orbit blocks, including each electric
        # wait. Two neighbouring positives always have sign -1 in this triple.
        z = x * np.exp(-1j * electric.diagonal())
        for k in np.flatnonzero(slots[first:last] == visit):
            apply = n.pair.t.m.gate(k, (w, stride, code, flux), [np.array([[-1j]])] * 2)
            apply(z[:, None, None])
        x = expm_multiply(-1j * h, x)
        assert np.linalg.norm(x - z) < 1e-10
        assert abs(np.linalg.norm(x) - 1) < 1e-11 and np.linalg.norm(x[~blank]) < 1e-14
        assert abs(np.vdot(x, h @ x) - rates[-1]) < 1e-11
    return np.array(rates)


def test_screened_nine():
    # Include one unoccupied guard at both ends beyond the computed cones.
    prices = quartet(144, 142, 161) + quartet(435, 430, 452)
    _, slots = n.chart()
    for j in [19, 120]:
        assert slots[j] == 3 and max(slots[j - 1], slots[j + 1]) < 3
    prices[2] += pi / (2 * 101)
    np.testing.assert_allclose(
        prices,
        [0.453163, 0.563815, 0.830809, 0.783077, 0.601643, 0.299381, 0.299381],
        rtol=0,
        atol=0.000002,
    )
    assert max(prices) + error() + 0.035 < 0.873
