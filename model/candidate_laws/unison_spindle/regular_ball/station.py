"""Fixed-area volume comparisons using only the two electric meters and the opening."""

from functools import lru_cache
import json
import numpy as np
from scipy.special import spherical_jn
from scipy.stats import chi2

from ...unison_loom import moment_map, relativity as kg
from ..wall_balance import power
from . import drive

RADIUS = 0.05
COUNT = 5655


def harmonics(x):
    return np.hstack([moment_map.basis(x, d) for d in (1, 2)]) / np.sqrt(4 * np.pi)


def orientations(info, inst):
    """Map the delivered eight coordinates to normalized real harmonics."""
    xyz = kg.chart(info["faces"]).xyz
    M = abs(inst["C"]).sum(0) / 6
    out = np.zeros((8, 8))
    for d in (1, 2):
        block = kg.band(d)
        u, _, vt = np.linalg.svd(
            moment_map.basis(xyz, d).T @ (M[:, None] * inst["V"][:, block])
        )
        out[block, block] = u @ vt
    return out


def sphere_rule(order):
    z, w = np.polynomial.legendre.leggauss(order)
    phi = 2 * np.pi * np.arange(2 * order + 1) / (2 * order + 1)
    r = np.sqrt(1 - z * z)
    x, y = np.outer(r, np.cos(phi)), np.outer(r, np.sin(phi))
    n = np.column_stack([x.ravel(), y.ravel(), np.repeat(z, len(phi))])
    return n, np.repeat(w * 2 * np.pi / len(phi), len(phi))


def profiles(x, params):
    ell, q, _, _, radial_norm, _, _ = params
    r = np.linalg.norm(x, axis=1, keepdims=True)
    return (
        harmonics(x / r) * spherical_jn(ell.astype(int), r * q) / np.sqrt(radial_norm)
    )


def integrate(centre, R, params, order=10):
    """Integrate on an offset ball, reducing its gradient term by parts."""
    q2 = params[1] ** 2
    n, w = sphere_rule(order)
    t, a = np.polynomial.legendre.leggauss(order)
    grid = R * (1 + t) / 2

    def matrix(d):
        y = profiles(centre + d * n, params)
        return y.T @ (w[:, None] * y) * d * d

    base = np.stack([matrix(d) for d in grid])
    plain = np.einsum("i,ijk->jk", a * R / 2, base)
    weighted = np.einsum("i,ijk->jk", a * R / 2 * (R * R - grid**2), base)
    sym = weighted * (q2[None, :] + q2[:, None]) / 2
    grad = R * matrix(R) - 3 * plain + sym
    return (grad / 6 + sym / 3) / 4, weighted / 8


@lru_cache(maxsize=1)
def local_forms(encoded, rotation, bearings):
    """One quadrature about the north pole, rotated to each station."""
    p = np.frombuffer(encoded).reshape(7, 8)
    alignment = np.frombuffer(rotation).reshape(8, 8)
    cuts = np.frombuffer(bearings).reshape(-1, 3)
    north = np.array([0.0, 0.0, 1.0])
    ref = integrate(north, RADIUS, p)
    n, w = sphere_rule(4)
    transpose = harmonics(n).T * w
    groups = []
    for direction in cuts:
        delta = direction - north
        reflection = np.eye(3)
        if delta @ delta > 1e-24:
            reflection -= 2 * np.outer(delta, delta) / (delta @ delta)
        T = transpose @ harmonics(n @ reflection) @ alignment
        groups.append([T.T @ H @ T for H in ref])
    for index in [0, 67, 319]:
        check = integrate(cuts[index], RADIUS, p, 14)
        for A, B in zip(groups[index], check, strict=True):
            np.testing.assert_allclose(A, alignment.T @ B @ alignment, atol=2e-18)
    # The last entry is the entire wall, with a separate radius and centre.
    groups.append(integrate(np.zeros(3), 1.0, p, 18))
    return np.array(groups).transpose(1, 0, 2, 3)


def bounds(forms, gain, x, errors):
    """Propagate a Euclidean confidence ball through signed quadratic forms."""
    matrices = forms * gain[:, None] * gain[None, :]
    lam, axes = np.linalg.eigh(matrices)
    low, high = 0, 0
    for sign in [1, -1]:
        A = np.maximum(sign * lam, 0)
        K = (axes * A[:, None, :]) @ axes.transpose(0, 2, 1)
        norms = np.sqrt(
            np.maximum(
                0, K.reshape(-1, 64) @ (x[:, :, None] * x[:, None, :]).reshape(-1, 64).T
            )
        )
        delta = np.sqrt(A.max(1)[:, None]) * errors
        a, b = np.maximum(0, norms - delta) ** 2, (norms + delta) ** 2
        low = low + (a if sign > 0 else -b)
        high = high + (b if sign > 0 else -a)
    return low, high


def separated(low, high):
    """Best lower bound with the second cut strictly after the first."""
    envelope = np.minimum.accumulate(high, axis=1)
    diff = low[:, 1:] - envelope[:, :-1]
    final = diff.argmax(axis=1) + 1
    return [
        (int(high[i, :j].argmin() + 1), int(j + 1), diff[i, j - 1])
        for i, j in enumerate(final)
    ]


def read(info, opening, close, following, cal, inst):
    v, _, (_, _, _, B, *_) = cal
    P = inst["P"][:, :8]
    x0 = np.sqrt(kg.S) * opening @ P / 2
    electric = (close + following) @ P / 2
    t = np.arange(1, len(electric) + 1)
    accumulated = x0 / kg.H + np.cumsum(electric, axis=0) - electric / 2
    radius = np.sqrt(1.5 * chi2.isf(0.01 / (2 * COUNT), 8))
    A, D = local_forms(
        cal[2].tobytes(),
        orientations(info, inst).tobytes(),
        moment_map.bearings(info).tobytes(),
    )
    a, b = bounds(A, 1 / B, electric, radius)
    c, d = bounds(D, kg.H**2 * B / v, accumulated, radius * np.sqrt(t - 0.75))
    lower, u = a + c, b + d
    if not np.all(lower <= u):
        raise ArithmeticError("signs")
    out = {}
    for label, rows in [("rise", separated(lower, u)), ("fall", separated(-u, -lower))]:
        stations = np.array([z > 0 for _, _, z in rows[:-1]])
        out[label] = dict(
            stations=int(stations.sum()),
            whole=rows[-1],
            home0=rows[0],
            home319=rows[319],
            resolved=np.packbits(stations).tobytes().hex(),
        )
    return out


def run():
    out = dict(
        pins={**power.PINS, "sample": drive.SAMPLE},
        radius=RADIUS,
        paired=COUNT,
        cases={},
    )
    total = 0
    for _, key, info, tape in drive.receipts():
        inst = kg.instrument(info)
        cal = drive.scales(inst)
        row = read(
            info,
            tape["lo"][0] - tape["hi"][0],
            tape["close"][:-1],
            (tape["lo"][1:] + tape["hi"][1:]) / 2,
            cal,
            inst,
        )
        out["cases"][key] = row
        total += len(tape["close"]) - 1
        print(
            key, *((k, r["stations"], r["whole"]) for k, r in row.items()), flush=True
        )
    if total != COUNT:
        raise ArithmeticError(total)
    return out


if __name__ == "__main__":
    report = run()
    (drive.HERE / "stations.json").write_text(
        json.dumps(report, indent=1, allow_nan=False) + "\n"
    )
