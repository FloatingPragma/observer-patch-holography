"""All-positive static magnetic response of a neutral six-owner exchange ring."""

import argparse
from fractions import Fraction
from itertools import permutations
import json
from math import factorial
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium import (
    response,
)

HERE = Path(__file__).resolve().parent
WORDS = sorted(set(permutations((5, 1, 1, 1, 4, 4))))
N = len(WORDS)
UNIT = np.arange(N)
LIMIT = 18


def actions():
    image = np.zeros((6, N), int)
    flux = np.zeros((6, N), int)
    for e in range(6):
        f = (e + 1) % 6
        for i, w in enumerate(WORDS):
            x = list(w)
            step = swap_term(w[e], w[f])
            x[e], x[f] = step.left, step.right
            image[e, i] = WORDS.index(tuple(x))
            flux[e, i] = step.flux
    return image, flux


IMAGE, FLUX = actions()


def operator(angles):
    H = 3 * np.eye(N, dtype=complex)
    for e in range(6):
        H[IMAGE[e], UNIT] -= np.exp(1j * angles[e] * FLUX[e]) / 2
    return H


def curvature(angles, axis):
    values, basis = np.linalg.eigh(operator(angles))
    first = np.zeros((N, N), complex)
    second = np.zeros_like(first)
    for e in range(6):
        phase = np.exp(1j * angles[e] * FLUX[e])
        q = axis[e] * FLUX[e]
        first[IMAGE[e], UNIT] -= 1j * q * phase / 2
        second[IMAGE[e], UNIT] += q**2 * phase / 2
    weights = np.exp(-values)
    weights /= weights.sum()
    # Logarithmic mean extends the difference quotient across degeneracies.
    t = (values[:, None] - values) / 2
    integral = np.sqrt(weights[:, None] * weights) * np.divide(
        np.sinh(t), t, out=np.ones_like(t), where=t != 0
    )
    J = basis.conj().T @ first @ basis
    bare = weights @ np.diag(basis.conj().T @ second @ basis).real
    induced = (integral * abs(J) ** 2).sum() - (weights @ np.diag(J).real) ** 2
    return np.array([bare, induced, bare - induced])


def walks():
    # Integer powers of the sum of the six swaps. Count net current at seam 0.
    width = 4 * LIMIT
    assert N * 6**LIMIT < 2**63
    now = np.zeros((N, N, 2 * width + 1), dtype=np.int64)
    now[UNIT, UNIT, width] = 1
    trace = []
    for length in range(LIMIT + 1):
        counts = now[UNIT, UNIT].sum(axis=0)
        assert np.array_equal(counts, counts[::-1])
        trace.append({int(k - width): int(counts[k]) for k in np.flatnonzero(counts)})
        if length == LIMIT:
            break
        step = np.zeros_like(now)
        for perm in IMAGE[1:]:
            step += now[perm]
        for i in UNIT:
            step[IMAGE[0, i]] += np.roll(now[i], FLUX[0, i], axis=1)
        assert step.sum() == N * 6 ** (length + 1)
        now = step
    return trace


def certificate():
    trace = walks()
    zero = other = Fraction(0)
    for n, counts in enumerate(trace):
        scale = N * 2**n * factorial(n)
        zero += Fraction(counts[0], scale)
        other += Fraction(sum(counts.values()) - counts[0], scale)
    tail = Fraction(3 ** (LIMIT + 1), factorial(LIMIT + 1)) / (
        1 - Fraction(3, LIMIT + 2)
    )
    budget = (other + tail) / zero
    assert zero + tail < 4 and budget < Fraction(7, 100000)
    # For 7/100 <= V <= 8/100 bound n^4 exp(-V n²/2) by 3200.
    linear = Fraction(2 * trace[7][1], N * 2**7 * factorial(7)) * Fraction(24, 25) / 4
    lower = linear - 3200 * budget**2 / (2 * (1 - budget))
    assert lower > Fraction(1, 50000)
    return dict(
        first=next(i for i, c in enumerate(trace) if len(c) > 1),
        counts7={str(i): v for i, v in trace[7].items()},
        counts8={str(i): v for i, v in trace[8].items()},
        zero=float(zero),
        tail=float(tail),
        budget=float(budget),
        lower=float(lower),
    )


def modes_filtered(n, variance):
    phase = np.arange(n) * 2 * np.pi / n
    logZ = np.array(
        [
            np.log(np.exp(-np.linalg.eigvalsh(operator(np.ones(6) * a / 6))).sum())
            for a in phase
        ]
    )
    modes = np.fft.fftfreq(n, 1 / n)
    fourier = np.fft.fft(logZ).real / n
    filtered = fourier * np.exp(-variance * modes**2 / 2)
    return modes, filtered


def angular(n, variance):
    modes, filtered = modes_filtered(n, variance)
    return float(filtered @ modes**2), float(filtered @ modes**4)


def finite(variance, prediction):
    # Hold one sharp neutral ring through reception. The conditional test
    # then uses all 60 words at fixed magnetic phase, on the same register.
    g = response.g
    E, _, _, G = g.grids(1024)
    radii = [32, 48, 64]
    offsets = np.array([[r, 0] - x for r in radii for x in g.SITES])
    F, _, (D, Y) = g.propagate(G, offsets, max(g.TIMES), single=True)
    loops = (D + 1j * Y).sum(axis=-1).reshape(len(D), len(radii), 4, 6)
    mean = np.array([g.ring_pair(E, d) @ [-3, 1, 1, 1, 0, 0] for d in offsets]).reshape(
        len(radii), 4, 6
    )
    jump = (np.roll(mean, 1, axis=-1) - mean) * g.Q[:, None]
    src = F ** (g.Q**2 / 16) / 6
    freq, filtered = modes_filtered(128, variance)
    rows = []
    for t in g.TIMES:
        s = t - np.arange(t + 1)
        window = g.window(s * g.C / 64)
        gate = window[:, None, None, None] * np.cos(s[:, None, None, None] * jump)
        amp = loops[: t + 1] * g.Q[:, None]
        total = 0
        for n in range(1, 25):
            pulse = (gate * np.cosh(n * amp).imag).sum(axis=(0, 3)) @ src
            total += 2 * n * n * filtered[n] * pulse
            if n == 8:
                short = total.copy()
        for i, r in enumerate(radii):
            rows.append(
                dict(
                    wait=t,
                    radius=r,
                    shift=total[i],
                    ratio=total[i] * r**3 / prediction,
                    eight_turn_ratio=short[i] / total[i],
                )
            )
    return rows


def measure():
    dark = json.loads((HERE.parent / "response.json").read_text())
    variance = -2 * np.log(dark["circulation"]) / 16
    assert 0.07 <= variance <= 0.08
    axes = np.array([[1, -1, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0], np.ones(6) / 6])
    readings = []
    for angle in [0.0, 0.61]:
        values = np.array([curvature(np.ones(6) * angle / 6, u) for u in axes])
        assert abs(values[0, -1]) < 1e-12
        assert abs(values[1, -1] - values[2, -1]) < 1e-12
        readings.append(dict(flux=angle, terms=np.round(values, 13).tolist()))
    blank, slope = angular(128, variance)
    np.testing.assert_allclose(
        [blank, slope], angular(64, variance), atol=1e-12, rtol=0
    )
    bounds = certificate()
    return dict(
        words=N,
        axes=axes.tolist(),
        readings=readings,
        variance=variance,
        mean_curvature=blank,
        finite=finite(variance, dark["source"] * response.LOOP * slope),
        weighted=slope,
        stiffness_coefficient=dark["source"] * response.LOOP * slope,
        certificate=bounds,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks need assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = measure()
    if args.verify:
        expected = json.loads((HERE / "ring.json").read_text())
        response.g.verify(data, expected)
        for x, y in zip(data["finite"], expected["finite"], strict=True):
            np.testing.assert_allclose(x["shift"], y["shift"], rtol=2e-6, atol=0)
        print("Verified the static ring response and integer walk certificate.")
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
