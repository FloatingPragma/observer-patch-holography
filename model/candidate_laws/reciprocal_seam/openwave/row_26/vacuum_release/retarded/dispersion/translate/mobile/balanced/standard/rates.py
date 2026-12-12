"""Local quadratures and moment sum rules for the existing four-stock release."""

from collections import Counter
from functools import cache
from math import comb
from pathlib import Path
import argparse
import json

import numpy as np

from .. import receiver as r

HERE = Path(__file__).resolve().parent


def key(word):
    return tuple(sorted(word.items()))


def contacts(word):
    edges = {tuple(sorted((x, y))) for x in word for y in r.m.paths.k.neighbours(x)}
    for x, y in sorted(edges):
        if word.get(x, r.m.UPPER) != word.get(y, r.m.UPPER):
            next_word = word.copy()
            current = Counter()
            r.exchange(next_word, current, x, y)
            yield key(next_word), (x, y), current[(x, y)]


def moments(angles=None, force=0.0):
    """Compressions of I,H,H²,H³. One-landing shell is exact through order three."""
    words = r.build(r.PROGRAMS[0])[0]
    index = {key(word): i for i, word in enumerate(words)}
    for word in words:
        for target, _, _ in contacts(word):
            index.setdefault(target, len(index))
    h = np.zeros((len(index), len(index)), complex)
    for source, i in index.items():
        x = sum(r.m.paths.k.axial(v) for v, _ in source) / 4
        h[i, i] = force * x
        for target, edge, flux in contacts(dict(source)):
            h[i, i] += 0.5
            if target in index:
                h[index[target], i] -= 0.5 * np.exp(
                    1j * (angles or {}).get(edge, 0) * flux
                )
    np.testing.assert_array_equal(h, h.conj().T)
    c = h[:, :9]
    return np.array([np.eye(9), c[:9], c.conj().T @ c, c.conj().T @ h @ c]), c[9:]


@cache
def weights():
    cal = r.instrument()
    a = np.array(cal["amplitudes"])
    mu = cal["mobility"]
    w = 8 * mu
    return a, mu, w / (2 * a[4] ** 2), w / (2 * a[5] ** 2)


@cache
def blank():
    """Two adjacent face phases in the same periodic c5 blank."""
    p = np.pi * np.arange(r.compare.f.PERIOD) / r.compare.f.PERIOD
    u, v = p[:, None], p[None, :]
    lam = 4 * (np.sin(u) ** 2 + np.sin(v) ** 2 + np.sin(u - v) ** 2)
    g = np.sqrt(lam / (1 - lam / 36)) / 36
    d = g.mean()
    j = (g * np.cos(2 * u)).mean()
    np.testing.assert_allclose(np.exp(-d / 2), r.V, atol=1e-14)
    return np.array([[d, j], [j, d]])


def covariance(radius, harmonic):
    if radius is None:
        return blank()
    xy = np.array([[radius, 1], [radius + 1, 0]])
    if harmonic == -2:
        xy[0] = [radius + 1, -1]
        harmonic = 2
    b = r.modes.features(xy, harmonic=harmonic)[0]
    return blank() + b @ b.T / r.K**2


def phases(program):
    turns = r.build(program)[2]
    steps = -np.eye(2)[list(program)] * np.array(turns)[:, None]
    return np.vstack((np.zeros(2), np.cumsum(steps, axis=0)))


def derivatives(matrices, program, cov, kick=0.0, *, counts=False):
    """First phase velocity and third derivative after removing launch phase."""
    a, _, _, _ = weights()
    z = phases(program)
    i = np.array([4, 5, 6])
    j = i + 1
    shift = z[None, :, :] - z[:, None, :]
    phi = shift[j, None, :, :] - shift[i, :, None, :]
    visibility = np.exp(-0.5 * np.einsum("...i,ij,...j->...", phi, cov, phi))
    x = np.arange(9)
    coeff = a * np.exp(1j * kick * x / 8)
    moments = [
        (-1j) ** n * matrix * coeff[None, :] / coeff[:, None]
        for n, matrix in enumerate(matrices)
    ]
    q = []
    for n in range(4):
        q.append(
            sum(
                comb(n, s)
                * np.einsum(
                    "ij,ik,ijk->i", moments[s][i].conj(), moments[n - s][j], visibility
                )
                for s in range(n + 1)
            )
        )
    np.testing.assert_allclose(q[0], 1)
    if counts:
        # Centres of Taylor enclosures for actual terminal count differences.
        h = 1e-4
        products = 2 * a[i] * a[j]
        means = [-products * (t * q[1].imag + t**3 * q[3].imag / 6) for t in (h, 2 * h)]
        errors = [(12 * t) ** 5 / 120 for t in (h, 2 * h)]
        slopes = (8 * means[0] - means[1]) / (6 * h * products)
        bias = (8 * errors[0] + errors[1]) / (6 * h * products.min())
        return dict(
            h=h,
            means=[x.tolist() for x in means],
            errors=errors,
            slopes=slopes.tolist(),
            bias=bias,
        )
    return -q[1].imag, -(q[3] - 3 * q[2] * q[1] + 2 * q[1] ** 3).imag


def predict(rate, setting, chi):
    _, mu, _, gamma = weights()
    a, b, c = rate
    if setting == 0:
        f = 4 * (0.5 + b + c)
        return -chi * f, f
    f = 4 * (a + b - 1)
    return -chi * f - 2.5 * mu * (a - c - 1.5) / gamma, f


def row(M, program, cov):
    _, mu, eta, gamma = weights()
    setting = r.PROGRAMS.index(program)
    rates, third = derivatives(M, program, cov)
    left, u = np.exp(-0.5 * np.diag(cov)) / r.V
    chi = mu * (2 * left**9 + 2 * left + 4 * u) / 8
    prediction, f = predict(rates, setting, chi)
    frac = rates[[0, 2]] / [1.5 + 2 * (eta - gamma), 2 * (eta - gamma)] - 1
    beat = np.array([1, 3, -4])
    return dict(
        beat=beat @ rates,
        fractional_beat=beat @ rates / (12 * (gamma - eta)) - 1,
        third_beat=beat @ third,
        rates=rates.tolist(),
        fractional=frac.tolist(),
        third=third.tolist(),
        speed=8 * chi,
        price=f,
        predicted=prediction,
    )


def impulse(M, setting, cov):
    # A phase slope measures the speed scale at one kick.
    # The held kicks predict it independently from the velocity.
    p = r.PROGRAMS[setting]
    left, u = np.exp(-0.5 * np.diag(cov)) / r.V
    w = weights()[1] * (2 * left**9 + 2 * left + 4 * u)

    def beat(k):
        return np.array([1, 3, -4]) @ derivatives(M, p, cov, k)[0]

    omega = beat(0)
    speed = w * np.sin(3 / 8) / np.sqrt(1 - (beat(3) / omega) ** 2)
    rows = []
    for k in (-5, 1.5, 8):
        v = w * np.sin(k / 8)
        observed = beat(k)
        prediction = omega * np.sqrt(1 - (v / speed) ** 2)
        np.testing.assert_allclose(observed, prediction, atol=1e-12, rtol=0)
        rows.append(dict(kick=k, velocity=v, prediction=prediction, beat=observed))
    return dict(speed=speed, measured=rows)


def report():
    matrices, escape = moments()
    _, mu, eta, gamma = weights()
    fixed = json.loads((r.HERE / "readings.json").read_text())
    leading = -((8 * mu) ** 2) * r.modes.coefficient() / (2 * r.K**2)
    runs = {}
    for harmonic in (0, -1, 1, 2, -2):
        rows = {}
        for R in (96, 120, 128, 160):
            cov = covariance(R, harmonic)
            data = [row(matrices, p, cov) for p in r.PROGRAMS]
            observed = fixed["readings"][str(harmonic)][str(R)]["acceleration"]
            np.testing.assert_allclose(
                [c["predicted"] for c in data], observed, atol=2e-15, rtol=0.0
            )
            difference = (
                2.5 * mu * (data[0]["beat"] - data[1]["beat"]) / (7 * eta - 2 * gamma)
            )
            np.testing.assert_allclose(
                difference, observed[1] - observed[0], atol=2e-15, rtol=0
            )
            rows[str(R)] = dict(
                settings=data, direct=observed, differential_prediction=difference
            )
        runs[str(harmonic)] = rows
    checks = {}
    for R in (96, 128):
        outer = 5 * R // 4
        checks[str(R)] = []
        for i in (0, 1):

            def rate(x, setting=i):
                return runs["0"][str(x)]["settings"][setting]["fractional_beat"]

            inferred = -((8 * mu) ** 2) * (rate(outer) - rate(R)) / (1 / R - 1 / outer)
            actual = runs["0"][str(R)]["direct"][i] * R**2
            checks[str(R)].append(dict(from_rates=inferred, direct=actual))
    return dict(
        finite_96=[
            derivatives(matrices, p, covariance(96, 0), counts=True) for p in r.PROGRAMS
        ],
        kick_test=impulse(matrices, 1, covariance(96, 0)),
        eta=eta,
        gamma=gamma,
        blank_speed=8 * mu,
        clock_coefficient=leading,
        acceleration_ratio=5 / (256 * mu),
        direct_coefficient=fixed["coefficient"],
        blank=row(matrices, r.PROGRAMS[1], blank()),
        unique_exits=np.count_nonzero(
            escape[np.count_nonzero(escape, axis=1) == 1], axis=0
        ).tolist(),
        radial_secants=checks,
        readings=runs,
    )


def verify(actual, expected):
    if isinstance(actual, dict):
        assert actual.keys() == expected.keys()
        for key in actual:
            verify(actual[key], expected[key])
    elif isinstance(actual, list):
        for x, y in zip(actual, expected, strict=True):
            verify(x, y)
    else:
        np.testing.assert_allclose(actual, expected, rtol=1e-9, atol=2e-14)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    rec = report()
    if p.parse_args().verify:
        verify(rec, json.loads((HERE / "readings.json").read_text()))
        print("Verified internal phase rates and comparison with the measured release.")
    else:
        print(json.dumps(rec, indent=2, allow_nan=False))
