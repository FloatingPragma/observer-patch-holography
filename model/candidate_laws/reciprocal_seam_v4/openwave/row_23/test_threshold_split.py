"""Check the two lowest distinct excitation costs and the observer reports."""

from itertools import product
import json
from math import comb, hypot, pi

import numpy as np

from . import threshold_split as t


def close(x, y, tol=3e-12):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def test_replay():
    replay = t.report()
    data = json.loads(t.OUT.read_bytes())
    assert replay["holders"] == [1949, 1951, 1950, 1938]
    for a, b in zip(replay["trials"], data["trials"], strict=True):
        for name in ("native", "unaligned", "hidden", "lines"):
            close(a.pop(name), b.pop(name), 2)
    assert replay == data


def floor(f, cells):
    # Rebuild from sharp field reports, putting a single at the left.
    occ = np.array([(x > 0, x == 2) for x in cells]).ravel()
    offset = np.minimum(np.arange(1, 16), 8) - np.cumsum(occ)[:-1]
    packed = np.array([f, -3 - f] * 8)[:-1]
    field = packed + 3 * offset
    low = (field @ field - packed @ packed) / 108
    for j, n in enumerate(cells):
        if n == 1:
            step = ((field[2 * j] + 3) ** 2 - field[2 * j] ** 2) / 108
            low += pi / 4 + step / 2 - hypot(pi / 4, step / 2)
    return low


def test_all_fifteen_prices_and_all_stock_blocks():
    blocks = [c for c in product(range(3), repeat=8) if sum(c) == 8]
    assert len(blocks) == 1107
    assert sum(2 ** c.count(1) for c in blocks) == comb(16, 8) == 12870
    for f in (-1, -2, 0, -3):
        gap = 2 * (hypot(pi / 4, (2 * f + 3) / 72) - pi / 4)
        for c in blocks:
            low = floor(f, c)
            if sum(c[4:]) == 0:
                close(low, 0)
            elif sum(c[4:]) == 1:
                close(low, -gap)
            elif c == (2, 2, 2, 0, 2, 0, 0, 0):
                close(low, 1 / 6)
            else:
                assert low > 1 / 6 + 0.06
        h, _, _ = t.operators(f)
        energies, modes = np.linalg.eigh(h)
        close(energies[:3], [-gap, 0, 1 / 6])
        # One sharp cut on the right, applied to the one-transfer ground ray.
        hit = modes.T @ (modes[:, 0] * [w[-1] == 5 for w in t.WORDS])
        close(hit[[1, 2, 5]], 0)
        assert np.linalg.norm(hit[3:5]) > 0.49
        close(energies[3:5] - energies[0], pi / 2 + gap)


def decode(bank):
    # Schedule means of two sign products, then the complex Fourier mean.
    v = 4 * (np.array(bank) / t.UNIT - 0.5) @ [1, 1j]
    return np.array([0.5, -0.5, -0.5j, 0.5j]) @ v


def test_gap_prediction_and_fourier_ratios():
    readings = json.loads(t.GAP.read_bytes())["panels"]
    for r, old in zip(json.loads(t.OUT.read_bytes())["trials"], readings, strict=True):
        f = r["f"]
        assert f == old["field"]
        lo, hi = old["reading"]["clock_gap"]
        line = (2 * np.array(r["lines"]) / t.UNIT - 1) @ [1, 1j]
        assert abs(line).min() > 0.17
        first, second = np.angle(line[:, 1] / line[:, 0])
        assert lo < first < hi
        assert lo + 18 * 0.009259239 < second < hi + 18 * 0.009259280
        close(second - first, 1 / 6, 6e-12)
        bins = np.array(r["bins"])
        for delta, rate in product((lo, hi), (0.009259239, 0.009259280)):
            assert round(t.N * (2 * delta + 18 * rate) / (2 * pi)) == bins[1]
        # Independent free profile from each two-state contact.
        g, d = pi / 4, (2 * f + 3) / 72
        w = hypot(g, d)
        n = np.arange(t.N + 1)
        a = (1 + d / w) / 2
        free = np.exp(2j * (w - g) * n) * (a + (1 - a) * np.exp(-2j * w * n)) ** 2
        close(t.returns(f, False), free, 4e-11)
        close(t.returns(f, True), free * np.exp(1j * n / 6), 4e-11)
        for control in ("native", "unaligned", "hidden"):
            obs = decode(r[control])
            assert abs(obs).min() > 0.00250
            ratio = obs[:, 0] / obs[:, 1]
            chi = np.angle(ratio) / 18
            if control == "native":
                close(chi, 1 / 108, 1.2e-11)
                close(abs(ratio), 1, 2e-10)
            elif control == "unaligned":
                assert np.ptp(chi) > 3e-6
            else:
                assert np.ptp(chi) > 3.8e-5
