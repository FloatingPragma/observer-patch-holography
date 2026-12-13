"""Independent contact-path calculation from the electric response bank."""

from fractions import Fraction
from math import pi, sqrt
from pathlib import Path
import json

import numpy as np
from scipy.special import j0, j1

from ...source import check_chart
from ...research.free_records.box import cli

G = pi / 4
A = 1 / 108
FORCE = 6 * A


def kernel(n):
    # Only the measured columns. No face axes, occupation basis or joint solver.
    data = json.loads(
        (
            Path(__file__).parents[2] / "research" / "observer_clock/action.json"
        ).read_text()
    )
    index = data["oriented_seams"].index
    y = np.zeros((105, 26))
    for j, col in enumerate(data["response_columns"]):
        for i, v in col:
            y[i, j] = float(Fraction(v))
    k = y @ np.linalg.solve(y[data["train"]], y.T)
    lam, v = np.linalg.eigh(k)
    assert lam[-26] > 1e-6 and abs(lam[-27]) < 1e-12
    z = lam[-26:]
    sigma = (v[:, -26:] * np.sqrt(z / (1 - z / 4))) @ v[:, -26:].T / (4 * A)
    prev = np.eye(len(k))
    t = 2 * prev - k
    corr = [sigma, (np.eye(len(k)) - k / 2) @ sigma + 1j * k / (4 * A)]
    for i in range(2, n + 1):
        corr.append(t @ corr[-1] - corr[-2])
    # Correlation of the two inputs at each visit, and the terminal readout.
    indices = [(i, index(e)) for i in range(n) for e in ([10, 11], [10, 13])]
    indices.append((n, index([0, 3])))
    gram = np.array(
        [
            [
                corr[j - i][a, b] if j >= i else corr[i - j][b, a].conjugate()
                for j, b in indices
            ]
            for i, a in indices
        ]
    )
    np.testing.assert_allclose(gram, gram.conj().T, atol=1e-12, rtol=0)
    source = np.zeros(105)
    for e, val in (([10, 36], -3), ([36, 39], -1), ([36, 74], -1)):
        source[index(e)] = val
    means = [source, source - k @ source]
    for _ in range(2, n + 1):
        means.append(t @ means[-1] - means[-2])
    return gram, np.array([means[i][a] for i, a in indices[:-1]])


def factors(j, odd, degree):
    # Integrate the time spent away from 10 during the exchange.
    x, w = np.polynomial.legendre.leggauss(degree)
    zero = np.zeros(2)
    off = np.eye(2)[j - 1]
    yield zero, 0, 0, np.exp(-1j * G)
    yield off, j, j, np.exp(-1j * G)
    yield 1 - off, 3 - j, 3 - j, np.exp(-2j * G * odd)
    for s, wt in zip((x + 1) / 2, w / 2, strict=True):
        u = G * sqrt(s * (1 - s))
        amp = wt * np.exp(-1j * G)
        for i, end in ((0, j), (j, 0)):
            yield s * off, i, end, amp * 1j * G * j0(2 * u)
        for i, b in ((0, 1 - s), (j, s)):
            yield s * off, i, i, -amp * G**2 * b * j1(2 * u) / u


def paths(n, odd, degree):
    # Per terminal holder merge the amplitude rows of all launch addresses
    # whenever the site and the integrated drive history agree.
    current = {(k, ()): np.eye(3, dtype=complex)[k] for k in range(3)}
    for t in range(n):
        result = {}
        for delta, i, j, a in factors(1 + t % 2, odd, degree):
            for (prev, occ), v in current.items():
                if prev == i:
                    key = j, occ + tuple(delta)
                    result[key] = result.get(key, 0) + a * v
        current = result
    for j in range(3):
        rows = [(occ, v) for (k, occ), v in current.items() if k == j]
        yield (np.array(a) for a in zip(*rows, strict=True))


def solve(n, odd, degree):
    gram, means = kernel(n)
    # Column 3 is the actual strict pair, including its relative minus sign.
    launch = np.column_stack((np.eye(3), np.array([1, -1, 0]) / sqrt(2)))
    prob = []
    field = []
    for times, weights in paths(n, odd, degree):
        # In chronological order multiply displacement operators, including
        # the Weyl phase. The two quadratures in each count commute.
        y = FORCE * times
        phase = np.sum((y @ np.triu(gram[:-1, :-1].imag, 1)) * y, axis=1)
        phase -= times @ (9 * A + FORCE * means)
        v = np.exp(1j * phase)[:, None] * (weights @ launch)
        u = -1j * (y @ gram[-1, :-1])
        h = gram[:-1, :-1]
        squared = np.sum((y @ h.real) * y, axis=1)
        p = np.zeros(4, complex)
        r = p.copy()
        for i in range(0, len(y), 96):
            rows = slice(i, i + 96)
            overlap = np.exp(
                y[rows] @ h @ y.T - 0.5 * (squared[rows, None] + squared[None, :])
            )
            p += np.sum(v[rows].conj() * (overlap @ v), axis=0)
            r += np.sum(
                v[rows].conj() * ((overlap * (u[None, :] + u[rows, None].conj())) @ v),
                axis=0,
            )
        assert max(abs(p.imag)) < 1e-11 and max(abs(r.imag)) < 1e-11
        prob.append(p.real)
        field.append(r.real)
    p = np.stack(prob)
    np.testing.assert_allclose(p.sum(axis=0), 1, rtol=0, atol=1e-10)
    return p, np.sum(field, axis=0)


def read(mounted=False):
    c = check_chart(mounted)
    root = Path(__file__).parent
    flight = json.loads((root / "flight.json").read_bytes())
    balance = json.loads((root / "balance.json").read_bytes())
    reports = []
    assert flight["setup"] == c
    for n in (1, 2, 3, 4):
        cases = [solve(n, p, 6) for p in (False, True)]
        seen = flight["cases"]["joint"][n - 1]
        for (p, _), key in zip(cases, ("even", "odd"), strict=True):
            np.testing.assert_allclose(
                p[:, :3], balance["joint"][n - 1][key], atol=3e-11, rtol=0
            )
        p, r = map(lambda t: np.mean(t, axis=0), zip(*cases, strict=True))
        np.testing.assert_allclose(
            p[:, 3], seen["location"]["strict"], atol=3e-11, rtol=0
        )
        np.testing.assert_allclose(
            r[[0, 3]],
            [seen["receiver"][k] for k in ("sharp", "strict")],
            atol=3e-11,
            rtol=0,
        )
        reports.append(
            dict(
                count=n,
                strict=p[:, 3].tolist(),
                remote=r.tolist(),
                even_average=cases[0][0][:, :3].mean(axis=1).tolist(),
            )
        )
    return dict(
        level1=c["manifest_sha256"],
        quadrature=6,
        positions=[10, 11, 13],
        columns=["10", "11", "13", "strict"],
        readings=reports,
    )


if __name__ == "__main__":
    cli(read, __file__)
