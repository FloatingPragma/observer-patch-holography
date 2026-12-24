"""Pointwise checks on the first closing and full low-band meter tests on the fresh panel."""

import json
import numpy as np
from scipy.stats import chi2

from ...unison_loom import moment_map, relativity as kg
from .. import field_transfer as transfer
from ..dipole_clock import bulk
from . import collar, power


def chart(n):
    x, y, z = n
    return np.array(
        [x, y, z, x * x - z * z, y * y - z * z, 2 * x * y, 2 * x * z, 2 * y * z]
    )


def moments(c):
    a, b, x, y, z = c[3:]
    return c[:3], np.array([[a, x, y], [x, b, z], [y, z, -a - b]])


def first_closing(info, inst, source, model):
    # Orient the real harmonics exactly as in the two-interior comparison.
    directions = np.vstack(
        [np.eye(3), -np.eye(3), (np.ones((3, 3)) - np.eye(3)) / np.sqrt(2)]
    )
    basis = np.stack([bulk.trace(info, inst, model, n) for n in directions])
    to_chart = np.linalg.lstsq(
        np.stack([chart(n) for n in directions]), basis, rcond=None
    )[0]
    args = dict(x0=source["x0"][:8], j=source["j"][:1, :8], m=source["m"][:1, :8])
    observed, B = bulk.evolve(model, **args)
    P = observed[2]
    X = args["x0"] + kg.H * P
    velocity = B * (kg.H * P / 2 - X) * kg.H / model["speed"]
    F = moments(to_chart @ (P / B))
    D = moments(to_chart @ velocity)
    wave = dict(roots=model["roots"][:2], beta=model["beta"], value=F, rate=D)
    for n in moment_map.bearings(info)[::59]:
        check = bulk.trace(info, inst, model, n)
        np.testing.assert_allclose(chart(n) @ to_chart, check, atol=1.0e-11)
    return wave


def meter(info, tape, model):
    inst, source, errors = transfer.prepare(info, tape["lo"][0] - tape["hi"][0])
    wave = first_closing(info, inst, source, model)
    forecast, _ = bulk.evolve(model, **{k: v[..., :8] for k, v in source.items()})
    y = transfer.projected(tape, inst)[:, :8]
    scale = kg.S * np.array([np.ones(8), 1 / inst["alpha"][:8], np.ones(8)])
    r = (forecast - y).reshape(-1, 3, 8)
    loss = (scale * r**2).sum()
    diff = abs(kg.propagate(**source, k=inst["k"])[:, :8] - forecast).max()
    if diff > 1.0e-7:
        raise ValueError("different coordinate map")
    return wave, dict(
        n=y.size,
        loss=loss,
        upper=chi2.sf(loss, y.size),
        surface_error=diff,
        source=errors,
    )


def quadrature(wave):
    """Inner product against the trace-free Hessian of each degree-four test function."""
    d, Q = wave["value"]
    samples, weights = np.polynomial.legendre.leggauss(12)
    az = 2 * np.pi * np.arange(25) / 25
    x, y = (
        np.outer(np.sqrt(1 - samples**2), np.cos(az)),
        np.outer(np.sqrt(1 - samples**2), np.sin(az)),
    )
    n = np.stack([x, y, np.broadcast_to(samples[:, None], x.shape)], axis=2).reshape(
        -1, 3
    )
    w = np.repeat(weights / 50, 25)
    # Degree-four tests from nine independent real homogeneous harmonics.
    from itertools import product
    import math

    exps = [a for a in product(range(5), repeat=3) if sum(a) == 4]
    rows = [a for a in product(range(3), repeat=3) if sum(a) == 2]
    lap = np.zeros((len(rows), len(exps)))
    for i in range(3):
        for j, a in enumerate(rows):
            p = list(a)
            p[i] += 2
            lap[j, exps.index(tuple(p))] = p[i] * (p[i] - 1)
    u = np.linalg.svd(lap, full_matrices=True)[2][6:]

    def second(p, i, j):
        q = list(p)
        q[i] -= 1
        q[j] -= 1
        if min(q) < 0:
            return np.zeros(len(n))
        c = math.prod(
            math.factorial(a) // math.factorial(b) for a, b in zip(p, q, strict=True)
        )
        return c * np.prod(n ** np.array(q), axis=1)

    D = np.array(
        [[[second(p, i, j) for j in range(3)] for i in range(3)] for p in exps]
    )
    L = np.eye(3) - n[:, :, None] * n[:, None, :]

    def tf(H):
        A = L @ H @ L
        return A - 0.5 * L * np.trace(A, axis1=-2, axis2=-1)[..., None, None]

    H = tf(np.einsum("ji,iabt->jtab", u, D))
    G = d + 2 * n @ Q
    f = n @ d + np.sum((n @ Q) * n, axis=1)
    stress = tf((2 / 3) * (G[:, :, None] * G[:, None, :] - f[:, None, None] * Q))
    form = np.einsum("itab,jtab,t->ij", H, H, w)
    coeff = np.einsum("itab,tab,t->i", H, stress, w)
    norm = np.sqrt(coeff @ np.linalg.solve(form, coeff))
    square = w @ (np.sum((n @ Q) * n, axis=1) ** 2)
    np.testing.assert_allclose(norm, power.SHAPE * square, rtol=1.0e-11, atol=1.0e-13)
    return dict(degree_four=norm, quadrupole_power=square)


def run():
    model = json.loads((power.HERE / "power.json").read_bytes())["calibration"]["model"]
    rows = {}
    angles = None
    for key, info, tape, *_ in power.receipts("fresh"):
        wave, reading = meter(info, tape, model)
        n = moment_map.bearings(info)
        if angles is None:
            angles = n
        np.testing.assert_array_equal(angles, n)
        rows[key] = dict(fit=reading, wave=wave, angular=quadrature(wave))
        print(key, reading, flush=True)
    # One common example value for all 1,280 points. No gain is estimated.
    for j in range(32):
        g = 2.0 ** (-j)
        try:
            output = {
                k: [collar.point(r["wave"], n, g) for n in angles]
                for k, r in rows.items()
            }
        except ValueError:
            continue
        break
    else:
        raise ArithmeticError("no example")
    for k, points in output.items():
        results = [collar.check(p, g) for p in points]
        rows[k].update(
            example=points[0],
            observer_zero=results[0],
            checks=dict(
                n=len(points),
                min_F=min(r["F"] for r in results),
                error=max(r["error"] for r in results),
                max_abs_acceleration=max(abs(r["wall_acceleration"]) for r in results),
            ),
        )
    return dict(
        pin=power.FRESH,
        coupling=g,
        direction=angles[0],
        frame=collar.frame(angles[0]),
        cases=rows,
    )


if __name__ == "__main__":
    data = run()
    (power.HERE / "examples.json").write_text(
        json.dumps(data, indent=2, allow_nan=False, default=lambda x: x.tolist()) + "\n"
    )
    print("coupling", data["coupling"])
