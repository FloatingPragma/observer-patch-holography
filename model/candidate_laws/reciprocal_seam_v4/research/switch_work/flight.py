"""Outgoing probes of the four-arm comparison. Bound the infinite time tail separately."""

from math import pi, factorial

import numpy as np

from ..free_records.box import cli
from .unit import cis
from .early import run as cone

SIZE = 262144
STOP = 32768
START = 10
CUT = 1.53

# A test vector for a norm inequality only. No launch or local gate uses it.
# Coefficients are fixed decimal rationals in increasing harmonic order -12,...,12.
HARMONICS = (
    -0.207011291 + 0.427204542j,
    0.737615049 - 1.543851857j,
    -1.609500295 + 3.415824354j,
    2.746161325 - 5.908846814j,
    -3.990072983 + 8.704367390j,
    5.123343309 - 11.334231314j,
    -5.895947211 + 13.235474049j,
    6.062298771 - 13.828060184j,
    -5.427703881 + 12.620367162j,
    3.907795245 - 9.351137735j,
    -1.608242250 + 4.186789619j,
    -1.053331764 + 1.972877384j,
    3.086063344 - 6.858235754j,
    -1.436137565 + 3.485902447j,
    0.217744262 - 0.613538958j,
    0.115103037 - 0.276687591j,
    0.026664641 - 0.063812663j,
    -0.019314784 + 0.046160445j,
    0.012600284 - 0.030071774j,
    -0.007782998 + 0.018489176j,
    0.004391909 - 0.010357270j,
    -0.002238191 + 0.005250207j,
    0.000993410 - 0.002318885j,
    -0.000351900 + 0.000817145j,
    0.000077721 - 0.000179318j,
)


def envelope(z):
    y = (pi / CUT) * z
    e = cis(y)
    total = HARMONICS[12]
    power = e
    for j in range(1, 13):
        total = total + HARMONICS[12 + j] * power + HARMONICS[12 - j] * power.conj()
        power = power * e
    return total * cis(y / 2).real ** 3


def error_bounds(radius, magnitude):
    c, d, e = (factorial(j) * magnitude / radius**j for j in (3, 4, 5))
    distance = SIZE - STOP
    alias = 4 * (c / distance**4 + (d + e) / distance**5)
    tail = c / (3 * (STOP - 1) ** 3) + (d + e) / (4 * (STOP - 1) ** 4)
    return alias, tail


def coefficients(x, roots):
    """Negative-exponent radix two transform with means at every butterfly."""
    a = x.copy()
    n = len(a)
    while n > 1:
        v = a.reshape(n, -1)
        half = n // 2
        a = np.concatenate(
            (
                (v[:half] + v[half:]) / 2,
                (v[:half] - v[half:]) * roots[:: len(x) // n, None][:half] / 2,
            ),
            axis=1,
        )
        n = half
    return a.ravel()


def packet(q):
    b = q * q / 108
    g = pi / 4
    w = np.sqrt(g * g + b * b / 4)
    s = g * cis(w).imag / w
    c = cis(-b / 2) * (cis(w).real + 0.5j * b * cis(w).imag / w)
    freq = (np.arange(SIZE) - SIZE // 2) * (2 * pi / SIZE)
    kept = np.abs(freq) < CUT
    z = freq[kept]
    phase = cis(0.5 * z)
    d = np.sqrt(s * s - phase.imag**2)
    rot = (d + 1j * phase.imag) / s
    denom = phase.real + d
    h = envelope(z)
    norm2 = float(np.sum(abs(h) ** 2 * 2 * d / denom) / SIZE)
    p = h * c * phase.conj() / denom
    roots = cis(-freq[: SIZE // 2] - pi)

    def temporal(f):
        x = np.zeros(SIZE, complex)
        x[kept] = f
        return coefficients(np.roll(x, SIZE // 2), roots)[: STOP + 1]

    # Site amplitudes on the part that overlaps the initial cone.
    v1 = 1j * c * cis(b / 2) * rot / denom
    advance = -cis(2 * b) * rot**2
    wave = h
    for _ in range(2 * START):
        wave = wave * phase.conj()
    sites = []
    for _ in range(START + 1):
        sites.extend([np.sum(wave) / SIZE, np.sum(wave * v1) / SIZE])
        wave = wave * advance
    return np.array(sites[:-1]), temporal(h), temporal(p), norm2


def read(mounted=False):
    # The construction is an assigned family of trees. No archive is used.
    low, u, p, norm_low = packet(-3)
    col, v, r, norm_col = packet(1)
    np.testing.assert_array_equal(u, v)
    initial = cone(START)
    outgoing = np.einsum("i,j,k,l->ijkl", low, col, col, col)
    overlap = abs(np.vdot(outgoing, initial))
    minus = cis(-pi / 4) * u[START + 1 : STOP + 1]
    mismatch = abs(p[START:STOP] - minus) + 3 * abs(r[START:STOP] - minus)
    junction = 4 * abs(minus)
    finite = mismatch.sum() + junction.sum()
    assert len(HARMONICS) == 25 and sum(map(abs, HARMONICS)) < 108
    assert max(norm_low, norm_col) + 1e-5 < 1
    temporal, remainder = error_bounds(0.03, 500)
    spatial, _ = error_bounds(0.005, 500)
    norm, _ = error_bounds(0.03, 200000)
    assert temporal < 2e-13 and spatial < 2e-10 and norm < 1e-10
    fft = 12 * STOP * 1e-8
    sites = 4 * np.sqrt(21) * 2e-6 * (1 + np.sqrt(21) * 2e-6) ** 3
    tail = 12 * remainder
    assert overlap - sites - 1e-5 > 0.264
    assert finite + fft < 0.0115
    assert tail < 0.0001
    return dict(
        first_sweeps=START,
        grid=SIZE,
        tail_from=STOP,
        norm_squared=[norm_low, norm_col],
        overlap=float(overlap),
        boundary=float(mismatch.sum()),
        junction=float(junction.sum()),
        tail_bound=float(tail),
        margins=dict(
            overlap_above=0.264,
            through_32767_below=0.0115,
            tail_below=0.0001,
            retained_above=0.252,
            escaping_probability_above=1 / 16,
        ),
    )


if __name__ == "__main__":
    cli(read, __file__)
