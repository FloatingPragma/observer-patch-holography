"""Isolate a second charged transition before reading the held visitor prices."""

import argparse
from math import cos, pi, sin
import numpy as np

from model.candidate_laws.reciprocal_seam.electric import repair_terms, swap_term
from model.candidate_laws.reciprocal_seam_v4.dynamics import Sector
from .test_scale import LINK, _source


def _frequencies(cell):
    # Sharp lower at 103, separate copies at each age. The second
    # difference removes the constant, leaving three cosine moments.
    p = [cell.distribution(2 * n, [0, 0, 1])[(4, 5, 4)] for n in range(7)]
    d = [2 * p[n] - p[abs(n - 1)] - p[n + 1] for n in range(6)]
    f = np.polynomial.chebyshev
    m = [d[: n + 1] @ f.poly2cheb(np.eye(6)[n, : n + 1]) for n in range(6)]
    h = np.array([m[j : j + 4] for j in range(3)])
    assert np.linalg.cond(h[:, :3]) < 51
    c = np.linalg.eigvals(np.linalg.solve(h[:, :3], h[:, 1:]))
    assert np.isrealobj(c) and max(abs(c)) < 1
    return np.arccos(np.sort(c)[::-1])


def _packet(gaps):
    p = np.ones(1)
    for w in gaps:
        m = int(np.ceil(pi / (2 * w)))
        h = 1 / (2 - 2 * cos(m * w))
        assert 0 < h <= 0.5
        p = np.convolve(p, np.r_[h, np.zeros(m - 1), 1 - 2 * h, np.zeros(m - 1), h])
    return p


def _period(y):
    # Independent two-by-two rotations in order of the lower at 100,120,103.
    g = pi / 4
    f = np.array([(y - 3) ** 2, (y - 3) ** 2 + 9, y * y]) / 108
    u = np.eye(3)
    for j in (1, 2):
        v = np.diag(np.exp(-1j * f))
        d = (f[j] - f[0]) / 2
        w = np.hypot(g, d)
        block = cos(w) * np.eye(2) + 1j * sin(w) / w * np.array([[d, g], [g, -d]])
        v[np.ix_([0, j], [0, j])] = np.exp(-1j * (g + (f[j] + f[0]) / 2)) * block
        u = v @ u
    return u


def _price(word, y):
    stocks = dict(zip((100, 103, 120), word, strict=True))
    stocks.update({101: 1, 102: 5, 152: 4})
    e = -3 * int(word[1] != 5)

    def swap(i, j):
        nonlocal e
        t = swap_term(stocks[i], stocks[j], e if (i, j) == LINK else 0)
        stocks[i], stocks[j] = t.left, t.right
        if (i, j) == LINK:
            e = t.flux

    if y:
        for edge in [(101, 103), LINK, (100, 152), LINK, (101, 103)]:
            swap(*edge)
        assert tuple(stocks[k] for k in (100, 103, 120)) == word
    assert e == y - 3 * int(word[1] != 5)
    # Only at detection pick the inner upper. Include every location.
    if stocks[100] == 5:
        swap(100, 120)
    swap(102, 103)
    before = e
    swap(*LINK)
    assert e == before - 3
    return (e * e - before * before) / 18


def run(mounted=False):
    _, _, pair = _source(mounted)
    launch = np.array([pair[0], 0, pair[1]])
    cells = [
        Sector(((100, 120), LINK), {100: 5, 103: 4, 120: 4}, (0, y - 3)) for y in (0, 1)
    ]
    for cell in cells:
        assert cell.words == ((5, 4, 4), (4, 4, 5), (4, 5, 4))
    for t in repair_terms(6, 0, -3):
        k = cells[0].words.index((t.left, t.right, 4))
        assert cells[0].fluxes[k] == (0, t.flux)
        assert launch[k] == float(t.amplitude) * np.sqrt(2)
    before, after = map(_frequencies, cells)
    weights = _packet(before)
    mid = _packet(after[[0, 2]])
    all_lines = _packet(after)
    # A held forecast from calibrated link prices and the local rate.
    u, v = map(_period, (0, 1))

    def at(n):
        return np.linalg.matrix_power(u, n) @ launch

    rho = sum(p * np.outer(at(n), at(n).conj()) for n, p in enumerate(weights))
    assert np.linalg.norm(u @ rho - rho @ u) < 1e-11
    forecast = []
    for k in range(13):
        a = np.linalg.matrix_power(v, k)[2]
        forecast.append(1 + 3 * (a @ rho @ a.conj() - rho[2, 2]).real)

    # Full v4 release. The two banks have the same final appointment.
    prices = np.array(
        [[_price(w, y) for w in cell.words] for y, cell in enumerate(cells)]
    )
    observed = []
    for k in range(13):
        total = np.zeros(2)
        for j, p in enumerate(weights):
            live = cells[0].evolve(2 * (j + 12 - k), launch)
            for y, cell in enumerate(cells):
                total[y] += p * (prices[y] @ abs(cell.evolve(2 * k, live)) ** 2)
        observed.append((total[1] - total[0]) / (-1 / 3))
    g = np.array(observed)
    np.testing.assert_allclose(g, forecast, atol=1e-11, rtol=0)
    single = np.correlate(g, mid)[:3]
    blind = np.correlate(g, all_lines)
    extra = np.correlate(g + (g - 1) ** 2, all_lines)
    assert single[1] - single[0] > 0.0029
    assert single[1] - (single[0] + single[2]) / 2 > 0.0022
    assert np.ptp(blind) < 1e-11 and (extra[0] + extra[2]) / 2 - extra[1] > 0.0001
    return after, single, blind, extra


def test_second_transition():
    run()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--mounted", action="store_true")
    for row in run(cli.parse_args().mounted):
        print(row)
