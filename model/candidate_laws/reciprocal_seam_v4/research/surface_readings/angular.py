"""Replay omitted-pair, timing and angular tests on registered surface responses."""

import json
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from scipy.optimize import minimize
from scipy.special import erf, ellipe, j0

HERE = Path(__file__).resolve().parent
LEFT, RIGHT = np.triu_indices(10, 1)
EDGE = np.arange(len(LEFT))
STEP = 0.1
RAD = np.arange(0, 320 + STEP / 2, STEP)


def fit(loss, rank, omit):
    active = EDGE[EDGE != omit]
    a, b = LEFT[active], RIGHT[active]
    d = np.zeros((10, 10))
    d[a, b] = d[b, a] = RAD[loss[active].argmin(1)]
    if omit >= 0:
        i, j = LEFT[omit], RIGHT[omit]
        keep = np.setdiff1d(np.arange(10), [i, j])
        # A value within or halfway between triangle bounds, using only other edges.
        d[i, j] = d[j, i] = (
            abs(d[i, keep] - d[j, keep]).max() + (d[i, keep] + d[j, keep]).min()
        ) / 2
    centre = np.eye(10) - 0.1
    eig, U = np.linalg.eigh(-0.5 * centre @ (d**2) @ centre)
    start = U[:, ::-1][:, :rank] * np.sqrt(np.maximum(eig[::-1][:rank], 0.01))

    # Uniform cubic interpolation of each low-band mean squared error.
    def objective(vector):
        q = vector.reshape(10, rank)
        v = q[a] - q[b]
        length = np.sqrt((v * v).sum(1) + 1e-26)
        t = np.minimum(length, RAD[-2]) / STEP
        k = t.astype(int)
        t = t - k
        fm = loss[active, abs(k - 1)]
        f = loss[active, k]
        fp = loss[active, k + 1]
        f2 = loss[active, np.minimum(k + 2, len(RAD) - 1)]
        w = (fp - fm) / 2
        z = fm - 2.5 * f + 2 * fp - 0.5 * f2
        y = 0.5 * (f2 - fm) + 1.5 * (f - fp)
        excess = np.maximum(0, length - RAD[-2])
        value = (f + t * (w + t * (z + t * y)) + excess**2).sum()
        grad = np.where(excess > 0, 2 * excess, (w + t * (2 * z + 3 * y * t)) / STEP)
        g = np.zeros_like(q)
        offset = v * (grad / length)[:, None]
        np.add.at(g, a, offset)
        np.add.at(g, b, -offset)
        return value, g.ravel()

    rng = np.random.default_rng(20261216 + omit)
    best = None
    for guess in [start, start + rng.normal(size=start.shape) * 3]:
        out = minimize(
            objective,
            guess.ravel(),
            jac=True,
            method="L-BFGS-B",
            options=dict(maxiter=1800, ftol=1e-13, gtol=1e-9),
        )
        if best is None or out.fun < best.fun:
            best = out
    points = best.x.reshape(10, rank)
    return dict(
        coords=points.tolist(),
        converged=bool(best.success),
        cost=float(np.sqrt(best.fun / len(active))),
        iterations=int(best.nit),
        lengths=np.linalg.norm(points[LEFT] - points[RIGHT], axis=1).tolist(),
    )


def ring(phase):
    # Angular average directly on one plane.
    v = 0.0
    for phi in np.arange(128) * (2 * np.pi / 128):
        v += np.cos(phase * np.cos(phi)) / 128
    return v


def double(v):
    return np.array([(v[: j + 1] * v[j::-1]).sum(0) for j in range(160, 321)])


def score(q, ref):
    return np.mean((ref - q) ** 2, axis=0) ** 0.5


def timings(p, signals):
    window = p * np.exp(-0.5 * ((p - 0.24) * 16) ** 2)
    window[[0, -1]] *= 0.5
    q = np.exp(-1j * np.outer(np.arange(161), p)) * window
    return np.abs(q @ signals).argmax(0)[RIGHT == 9]


def local_modes(u):
    # Convert second-kind polynomials back to first-kind cosine returns.
    a = u.diagonal(axis1=1, axis2=2)[:, :3].copy()
    a[2:] -= a[:-2].copy()
    a[0] = 1
    n = np.arange(len(a))
    x = np.arange(641) * 0.0005
    taper = np.exp(-0.5 * (0.032 * n) ** 2)
    modes = np.cos(np.outer(x, n)) @ (a * taper[:, None])
    m = 18 * u[:-1] - 9 * (u[1:] + np.concatenate([0 * u[:1], u[:-2]]))
    flux = np.sin(np.outer(x, n[1:])) @ (
        m.diagonal(axis1=1, axis2=2)[:, :3] * taper[1:, None]
    )
    for signal in [modes, flux]:
        masses = [np.trapezoid(signal[j : 2 * j + 1], axis=0) for j in (80, 160, 320)]
        print("Band ratios", masses[1] / masses[0], masses[2] / masses[1])


def angular(u, saved, refit, areas):
    width = 0.032
    n = np.arange(1, 211)
    p = np.arange(321) / 1000
    w = np.arange(609) / 1000
    G = np.exp(-0.5 * ((p[:, None] - w) / width) ** 2) - np.exp(
        -0.5 * ((p[:, None] + w) / width) ** 2
    )
    y = (np.sin(np.outer(p, n)) * np.exp(-0.5 * (width * n) ** 2)) @ u.reshape(210, 100)
    y = y.reshape(-1, 10, 10)

    def normalize(c):
        d = c.diagonal(axis1=1, axis2=2)
        return c[:, LEFT, RIGHT] / np.sqrt(d[:, LEFT] * d[:, RIGHT])

    obs = normalize(double(y))
    lengths = np.array(saved["T"])
    if refit:
        # The independent pulse file is rounded to 1e-9. Verify the calibration
        # with each missing pair removed, using the original fit for table replay.
        g = G[40:160]
        model = (g @ j0(np.outer(w, RAD))) / g.sum(1, keepdims=True)
        loss = np.array(
            [
                np.mean((model - col[:, None]) ** 2, axis=0)
                for col in normalize(y[40:160]).T
            ]
        )
        estimates = []
        for k in range(45):
            hidden = loss.copy()
            hidden[k] = np.nan
            estimates.append(fit(hidden, 2, k)["lengths"][k])
        print("Largest distance change after refit", max(abs(lengths - estimates)))
        np.testing.assert_allclose(estimates, lengths, rtol=0, atol=0.001)
    v = np.outer(w, lengths)
    circle = ring(v)
    np.testing.assert_allclose(circle, j0(v), rtol=0, atol=2e-14)
    g = G[160:] * w
    g /= g.sum(1, keepdims=True)
    sphere = g @ np.sinc(v / np.pi)
    one = g @ circle
    pair = double(G @ circle) / double(G.sum(1))[:, None]
    fixed = (G @ circle)[80:161] / G.sum(1, keepdims=True)[80:161]
    equal = np.array([np.interp(p[160:] / 2, p[80:161], col) ** 2 for col in fixed.T]).T

    def rms(x):
        return np.mean(x**2) ** 0.5

    result = [rms(obs - pred) for pred in (one, sphere, pair, equal)]
    counts = [sum(score(sphere, x) < score(one, x)) for x in (obs, pair)]
    counts.append(sum(score(pair, obs) < score(sphere, obs)))
    print("Angular", result, counts)
    np.testing.assert_allclose(
        result, [0.15143, 0.03405, 0.02292, 0.09247], rtol=0, atol=6e-6
    )
    assert counts == [44, 45, 36]

    def convolution(a):
        return 0.001 * fftconvolve(a, a, axes=0)[: len(a)]

    z = convolution(y)
    four = convolution(z)
    template = convolution(G.sum(1))
    shape = (
        convolution(convolution(G @ circle))[160:] / convolution(template)[160:, None]
    )
    rms4 = rms(normalize(four[160:]) - shape)
    print("Fourth power", rms4)
    assert abs(rms4 - 0.00699) < 5e-6
    reference = convolution(template)[80:] / template[80:]
    second = z.diagonal(axis1=1, axis2=2) / areas**2
    fourth = four.diagonal(axis1=1, axis2=2) / areas**4
    weighted = second[80:] * reference[:, None]
    pilot = fourth[80:160].sum(0) / weighted[:80].sum(0)
    transfer = fourth[160:].sum(0) / weighted[80:].sum(0)
    print("Relative gains", transfer / pilot[0])
    print("Incident faces at local gain", (transfer / pilot)[:3])
    stretched = double(G @ j0(1.17 * v)) / double(G.sum(1))[:, None]
    t = timings(p[160:], obs)
    times = [rms(t - timings(p[160:], s)) for s in (pair, sphere, stretched)]
    print("Delay discrepancies", times)
    np.testing.assert_allclose(times, [2.16, 4.35, 8.91], rtol=0, atol=0.005)
    for key, v in saved["driven"].items():
        a, b = [np.array(v[name])[RIGHT == 9] for name in ["single", "product"]]
        print(key, "driven slope", a @ b / (a @ a))


def directions(u):
    n = np.arange(1, 211)
    terms = u.diagonal(axis1=1, axis2=2) * np.exp(-0.5 * (n[:, None] * 0.032) ** 2)
    z, v = np.polynomial.legendre.leggauss(192)
    t = (1 + z) * np.pi / 4
    x = np.sin(t) ** 2
    weights = v * np.sin(2 * t) * np.pi / 4
    m = 4 * x * (1 - x)
    gains = np.stack([np.sqrt(m) / np.pi, 2 * ellipe(m) / np.pi**2])
    for correction in (False, True):

        def leg(q):
            a = np.sin(np.outer(q, n)) @ terms
            if correction:
                a /= erf(q[:, None] / (np.sqrt(2) * 0.032))
            return a

        samples = []
        for p in np.arange(16, 33) / 100:
            mass = leg(p * x) * leg(p * (1 - x)) * weights[:, None]
            samples.append(gains @ mass / mass.sum(0))
        print("Directional means", correction, np.mean(samples, axis=(0, 2)))
        if correction:
            np.testing.assert_allclose(
                np.mean(samples, axis=(0, 2)), [0.250665, 0.249588], rtol=0, atol=6e-7
            )


def main():
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--refit", action="store_true")
    settings = p.parse_args()
    data = json.loads((HERE.parent / "carrier_motion/angular_pulses.json").read_bytes())
    saved = json.loads((HERE / "paths.json").read_bytes())
    assert data["manifest_sha256"] == saved["manifest"]
    assert saved["edges"] == np.column_stack([LEFT, RIGHT]).tolist()
    u = np.array(data["cumulative"])[:, :10, :10] / data["denominator"]
    local_modes(u)
    angular(u, saved, settings.refit, np.array(data["areas"][:10]))
    directions(u)


if __name__ == "__main__":
    main()
