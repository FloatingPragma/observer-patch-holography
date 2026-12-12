"""C5 energy saved by two separate absences, directly and from the one-cut responses."""

import argparse
import json
from math import pi, sqrt

import numpy as np
from scipy.special import roots_legendre

from ....receipts import matches
from .common import HERE, Wiring, inputs


def nodes(n):
    a, b = roots_legendre(n)
    # s from zero to infinity, and u(36+u)=36s².
    s = (1 + a) / (1 - a)
    w = b / (pi * (1 - a) ** 2)
    u = 2 * s**2 / (np.sqrt(1 + s**2 / 9) + 1)
    return s, w, u


def c5(w, cuts):
    """Conserved energy divided by κ from all non-uniform mode variances."""
    _, _, lam, _ = w.detector(cuts)
    return np.sum(np.sqrt(lam * (1 - lam / 36))) / 2


def sphere(w, n):
    # Low and complementary high parts of the factorization of
    # s²+M(1-M/36). Each sees exactly the same two seam constraints.
    _, _, lam, V = w.detector([])
    left = w.C[w.core] @ V
    right = w.C[w.remotes] @ V
    assert np.max(abs(left @ right.T)) < 1e-10
    shape = len(w.core), len(w.remotes)
    total = np.zeros(shape)
    s, weights, params = nodes(n)
    for price, u in zip(weights, params, strict=True):
        for denom in (lam + u, 36 + u - lam):
            a = left / np.sqrt(denom)
            b = right / np.sqrt(denom)
            cosine = (a @ b.T) / np.outer(
                np.linalg.norm(a, axis=1), np.linalg.norm(b, axis=1)
            )
            assert np.max(abs(cosine)) < 1
            total += price * np.log1p(-(cosine**2))
    return total


def receipts(w):
    first, second = sphere(w, 80), sphere(w, 160)
    assert np.max(abs(first - second)) < 1e-11
    full = c5(w, [])
    single = {i: c5(w, [i]) for i in w.core + w.remotes}
    direct = np.array(
        [
            [c5(w, [i, j]) + full - single[i] - single[j] for j in w.remotes]
            for i in w.core
        ]
    )
    assert np.max(abs(direct - second)) < 1e-10
    assert np.max(second) < -1e-12
    # Compare each of the equal-degree closures with the same receiver.
    contrast = second[0] - second[2]
    places = np.array([min(w.dist[x] for x in w.base.seams[j]) for j in w.remotes])
    extremes = [int(np.argmin(contrast)), int(np.argmax(contrast))]
    summary = []
    for k, i in enumerate(w.core):
        vector = second[k]
        summary.append(
            dict(
                edge=w.base.seams[i],
                single=round(float(single[i]), 12),
                minimum=round(float(min(vector)), 12),
                maximum=round(float(max(vector)), 12),
            )
        )
    return dict(
        full=round(float(full), 12),
        cuts=summary,
        receivers=len(w.remotes),
        negative_pairs=int(np.sum(second < 0)),
        more_negative_under_Y_cut=int(np.sum(contrast < 0)),
        more_negative_under_C_cut=int(np.sum(contrast > 0)),
        examples=[
            dict(
                endpoint=w.base.seams[w.remotes[i]],
                hops=int(places[i]),
                interaction=second[:, i].round(12).tolist(),
                Y_minus_C=round(float(contrast[i]), 12),
            )
            for i in extremes
        ],
    )


def regular(n):
    r = np.array([2, 3, 4, 5, 8, 9, 16, 17, 32, 33, 64, 65, 128, 129])
    s, w, u = nodes(n)
    # Integrate the first wave number by residues. The remaining angle
    # is sampled more strongly near zero. Avoid losing its small square.
    z, v = roots_legendre(n)
    q = pi * ((z + 1) / 2) ** 2
    angle_weight = v * (z + 1) / 2
    cs = np.cos(q / 2)
    sn = np.sin(q / 2)
    phase = np.exp(0.5j * q)
    total = np.zeros(len(r))
    for price, m2 in zip(w, u, strict=True):
        for high in (False, True):
            if high:
                a = 32 + m2 - 4 * sn**2
                D = np.sqrt(a * a - 16 * cs**2)
                t = -4 * cs * phase / (a + D)
            else:
                a = 4 + 4 * sn**2 + m2
                D = np.sqrt((4 * sn**2 + m2) * (8 + 4 * sn**2 + m2) + 16 * sn**2)
                t = 4 * cs * phase / (a + D)
            d = angle_weight / D
            self_term = 2 * np.sum(d * (1 - t.real))
            # 2t^R-t^(R+1)-t^(R-1) = -t^(R-1)(1-t)^2.
            g = -np.sum(
                ((1 - t) ** 2 * d)[:, None] * t[:, None] ** (r - 1), axis=0
            ).real
            assert np.max(abs(g)) < self_term
            total += price * np.log1p(-((g / self_term) ** 2))
    assert np.all(total < 0) and np.min(np.diff(total)) > 0
    return r, total


def prediction(n):
    # No finite-R energy enters. In the small angle limit the decay
    # exponent is z/R and the two neighboring differences supply R^-2.
    t, w, _ = nodes(n)
    y = t[None, :]
    z = np.sqrt(t[:, None] ** 2 / 2 + 3 * y**2 / 4)
    d = z - 0.5j * y
    # w carries 1/(2π). The integral for the transfer has factor 1/(4π).
    transfer = -0.5 * np.sum(w * (d**2 * np.exp(-d) / z).real, axis=1)
    return np.sum(w * (3 * transfer) ** 2)


def continuation():
    forecast = prediction(224)
    assert abs(forecast - prediction(128)) < 1e-11
    assert abs(forecast - 369 * sqrt(3 / 2) / (4096 * pi)) < 1e-11
    r, values = regular(224)
    low = regular(144)[1]
    assert max(abs((values - low) / values)) < 2e-5
    results = []
    for j in range(0, len(r), 2):
        x = int(r[j])
        a, b = values[j : j + 2]
        results.append(
            dict(
                radius=x,
                energy=round(float(a), 17),
                magnitude_times_R5=round(float(-a * x**5), 10),
                gain_toward_source=round(float(b - a), 17),
                gain_over_R5_drop=round(float((b - a) / (x**-5 - (x + 1) ** -5)), 10),
            )
        )
    assert abs(results[-1]["magnitude_times_R5"] / forecast - 1) < 0.001
    return dict(prediction=round(float(forecast), 11), pairs=results)


def run():
    return dict(meta=inputs(), finite=receipts(Wiring()), regular=continuation())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    result = run()
    if args.verify:
        assert matches(HERE / "interaction.json", result)
        print(
            "Verified all four-term energies and their independent transfer predictions."
        )
    else:
        print(json.dumps(result, indent=2))
