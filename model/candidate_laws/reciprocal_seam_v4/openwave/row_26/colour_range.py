"""Track a moving colour mark on the six-holder guide without using position in the estimator."""

from functools import cache
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ... import charts
from . import charge_profile as cp

OUT = Path(__file__).with_suffix(".json")
EDGES = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (2, 6))
CENTRES = (2, 3)
N = 2**48
SEED = 123507


def adj(x):
    return x.swapaxes(-1, -2).conj()


@cache
def word(p):
    """One axis p. Rows choose q, columns the signed angle."""
    opp = charts._opposites()
    a = np.stack(
        [
            charts.pulse(p, t * pi / 6) @ charts.pulse(opp[p], -t * pi / 6)
            for t in range(12)
        ]
    )
    b = np.stack(
        [charts.pulse(q, pi) @ charts.pulse(r, pi) for q, r in enumerate(opp) if q < r]
    )[:, None]
    w = a @ b @ adj(a) @ adj(b)
    assert np.max(abs(w[..., 3:, 3:] - np.eye(2))) < 1e-12
    c = w[..., :3, :3]
    assert np.max(abs(c.imag)) < 1e-12 and np.max(abs(np.linalg.det(c) - 1)) < 1e-12
    return c.real


def frames(sheet):
    ports = [sheet[1][i + 1, (j + 1) % 7][-1] for i, j in EDGES]
    frames = [np.broadcast_to(np.eye(3), word(0).shape)]
    for (i, j), p in zip(EDGES, ports, strict=True):
        assert j == len(frames)
        frames.append(word(p) @ frames[i])
    return ports, np.stack(frames)


def angles():
    j = np.arange(1, 12)
    return np.r_[-73 / 6, (-1.0) ** (j + 1) / (2 * np.sin(j * pi / 12) ** 2)]


def readings(frames):
    """Expected sign for each endpoint by direct preparation and analysis."""
    h = charts.booked_generators()[:, :3, :3]
    sign = h - h[list(charts._opposites())]
    out = []
    for origin in CENTRES:
        t = frames @ adj(frames[origin])
        y = np.einsum(
            "mij,...jk,mkl,...li->...m", sign, t, h, adj(t), optimize=True
        ).real.mean(axis=-1)
        np.testing.assert_allclose(
            y, t.trace(axis1=-1, axis2=-2) / 3, atol=1e-13, rtol=0
        )
        out.append(y.mean(axis=1))
    return np.stack(out)


def stops(sheet):
    s, cal, a, loc = cp.guide.open_guide(sheet, [3], [1])
    gates = cp.guide.gates(s)
    for i in range(6):
        a = cp.guide.advance(gates[i % len(cal)], a)
    ask = loc[:, 4] == 1

    def seventh(x):
        return cp.guide.advance(gates[0], x)

    branches = [
        [a],
        [seventh(a)],
        [seventh(a * ask[:, None]), seventh(a * ~ask[:, None])],
    ]
    return np.stack(
        [
            [sum(cp.guide.effect(x, mask) for x in panel) for mask in (loc == 1).T]
            for panel in branches
        ]
    )


def trials(means):
    # Binary signs after drawing the angle with probability proportional to |a|.
    gain = 9 / 16 * abs(angles()).sum()
    assert abs(gain - 20.25) < 1e-12
    p = np.round((1 + means / gain) / 2, 11)
    assert p.shape == (2, 2, 2)
    plus = np.random.default_rng(SEED).binomial(N, p)
    sampled = gain * (2 * plus / N - 1)
    half = gain * (sqrt(2 * log(2 * p.size / 0.001) / N) + 1e-11)
    d = sampled[0] - sampled[1]
    assert abs(d[0, 1]) > 2 * half
    bounds = [
        1 + (d[0, 0] + u * 2 * half) / (d[0, 1] + v * 2 * half)
        for u in (-1, 1)
        for v in (-1, 1)
    ]
    return dict(
        seed=SEED,
        draws_per_arm=N,
        plus=plus.tolist(),
        contrasts=d.tolist(),
        radius_per_mean=half,
        interval=[min(bounds), max(bounds)],
    )


def report():
    sheet = cp.guide.registration()["1235"]
    ports, g = frames(sheet)
    f = readings(g)
    d = -9 / 16 * (f @ angles())
    e = stops(sheet)
    u = cp.directions()[-1]
    rho = np.stack([np.eye(20) / 20 + sign * u / 40 for sign in (1, -1)])
    # Pool the terminal signs over all sites, then differentiate the pooled means.
    signs = np.einsum("skij,bji,akt->bsat", e, rho, f).real
    means = -9 / 16 * (signs @ angles())
    delta = means[0] - means[1]
    rates = np.einsum("skij,ji->sk", e, u / 20).real
    change = np.einsum(
        "skij,bji,ak->bsa",
        e,
        cp.directions() / np.array([2048, 2048, 2048, 20])[:, None, None],
        d,
    ).real
    np.testing.assert_allclose(delta, change[-1], rtol=0, atol=3e-14)
    assert abs(delta[[0, 2]]).max() < 5e-14
    return dict(
        manifest=json.loads(cp.guide.guide.OUT.read_text())["manifest"],
        ports=ports,
        arms=["F", "R", "V0", "U"],
        stops=["six", "seven", "seven_after_question"],
        centres=[3, 4],
        squares=d.tolist(),
        mixed_changes=change.tolist(),
        complement_rates=rates.tolist(),
        signed_means=signs[:, 1:].tolist(),
        recovered_square=float(1 + delta[1, 0] / delta[1, 1]),
        simulation=trials(means[:, 1:]),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
