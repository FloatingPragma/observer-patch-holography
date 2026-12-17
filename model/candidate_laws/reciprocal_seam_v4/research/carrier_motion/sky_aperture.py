"""A passive aperture on one measured PV transfer and a two-line control."""

import json
from fractions import Fraction as F
from itertools import combinations
from math import asin, log, sqrt

import numpy as np

from . import sky_frame, wave_source
from .registration import HERE, digest

P = 1000003
CHART = "1915765265cbfa72a7f72335c40ed8d6e82d2fa953276f256d2bf4e62d9a2310"
TAPES = "0d8daed3416a42187726613af131ef0ffc57b8e41550908bd535c7f441306a4a"


def inputs():
    for name, pin in (("phase_chart", CHART), ("sky_aperture_tapes", TAPES)):
        assert digest(HERE / (name + ".json")) == pin
    tape = json.loads((HERE / "sky_aperture_tapes.json").read_bytes())
    chart = json.loads((HERE / "phase_chart.json").read_bytes())
    assert (
        chart["manifest_sha256"] == wave_source.fork.MANIFEST == tape["manifest_sha256"]
    )
    assert chart["compass_sha256"] == digest(wave_source.tree.FILE)
    assert tape["chart_sha256"] == CHART and tape["sites"] == "PWTX"
    assert tape["kicks"] == [-1, 1, 0]
    assert tape["blank_max"] == tape["reverse_sum_max"] == 0
    assert np.array_equal(np.array(tape["first"]), -np.array(tape["reverse_first"]))
    cfg = chart["support"]
    d = np.array(cfg["areas"], dtype=np.int64)
    eye = np.vstack((np.eye(len(d), dtype=np.int64), np.zeros(len(d), dtype=np.int64)))
    c = np.array([eye[i] - eye[j] for *_, i, j in cfg["field"]])
    rays = []
    for s, slot, (j, r) in zip(
        "PVWZTX", (2, 1, 1, 2, 1, 2), tape["ports"], strict=True
    ):
        a, p, b, q, _, _ = cfg["field"][j]
        assert {p, q} == {1, 2}
        assert tape["holders"][s] == (a if p == slot else b)
        assert r == (1 if p == 2 else -1)
        rays.append(r * c[j])
    assert np.array_equal(rays[0], rays[1]) and np.array_equal(rays[2], rays[3])
    raw = np.array(rays)[[0, 2, 4, 5]]
    lap = c.T @ c
    degree = lap.diagonal()
    assert np.all(degree <= 6 * d)
    # Every retained component reaches a seam with just one active face.
    grounded = lap.sum(axis=1) > 0
    for _ in d:
        grounded |= (lap[:, grounded] != 0).any(axis=1)
    assert grounded.all()
    return tape, d, lap, raw, cfg["upto"]


def cyclic(d, lap, a):
    """Determinant of [u,Lu,...] over the prime field, without square roots."""
    n = len(d)
    assert n * P**2 < 2**63 and np.max(abs(lap)) < P
    inv = np.array([pow(int(x), -1, P) for x in d])
    mat = (inv[:, None] * lap) % P
    block = np.empty_like(lap)
    block[:, 0] = inv * a % P
    for j in range(1, n):
        block[:, j] = mat @ block[:, j - 1] % P
    det = 1
    for j in range(n):
        ix = np.flatnonzero(block[j:, j])
        if not len(ix):
            return 0
        i = j + int(ix[0])
        if i != j:
            block[[j, i]] = block[[i, j]]
            det = -det
        diag = int(block[j, j])
        det = det * diag % P
        factor = (block[j + 1 :, j] * pow(diag, -1, P)) % P
        block[j + 1 :, j:] = (block[j + 1 :, j:] - factor[:, None] * block[j, j:]) % P
    return det


def aperture_bound(tape, d, lap, raw, upto):
    """A local polynomial certificate independent of the exterior."""
    a, w, t, x = raw
    area = [int(q) for q in d]
    c = [2134, -5604, -806, 799, 152]
    chart = json.loads((HERE / "phase_chart.json").read_bytes())["support"]
    assert all(i >= upto[3] for *_, i, j in chart["field"] if j < 0)
    v = np.array([F(int(q)) for q in a], dtype=object)
    r = 4 * w + 5 * t
    r = np.array([F(int(q)) for q in r], dtype=object)
    # v represents D^(1/2) times the physical vector. All input faces of
    # a multiplication are strictly inside the surveyed neighbourhood.
    extra = [F(0)] * len(d)
    for h, coefficient in enumerate(c):
        assert not any(v[upto[h] :])
        r -= F(coefficient, 1000) * v
        if h in [1, 2]:
            extra = extra + (-45 if h == 1 else 32) * v
        if h < 4:
            v = lap @ (v / area) - 6 * v
    extra = extra - F(509, 12) * a - F(323, 12) * w - F(205, 6) * t
    assert all(sum(extra * z / area) == 0 for z in raw)
    extra_norm = sum(extra * extra / area)
    assert extra_norm == F(6442759, 240)
    lower = (F(323, 12) * F(".910") + F(205, 6) * F(".719")) ** 2 / extra_norm
    assert lower > F(".299") ** 2
    residual = sum(r * r / area)
    assert residual < F(3292, 100)
    assert not a @ x and sum(
        F(int(b * b), h) for b, h in zip(x, area, strict=True)
    ) == F(3, 2)
    assert sum(F(int(b * b), h) for b, h in zip(a, area, strict=True)) == 2
    frame = sky_frame.make()
    assert frame["manifest_sha256"] == tape["manifest_sha256"]
    geom = json.loads(sky_frame.OUT.read_bytes())
    for lab, rec in frame["homes"].items():
        tests = rec["predictions"]
        assert tests["W"]["aligned_minimum"] >= 0.910
        assert tests["T"]["aligned_minimum"] >= 0.719
        a1, a2, a3 = map(sky_frame.interval, geom["homes"][lab]["coordinates"]["X"])
        assert a3.lo == a3.hi == 0
        assert (a1.square() + a2.square()).root().hi < F(1702, 1000)
    x_phase = F("3.1") * F("1.702") / 10 + F(".1")
    assert 1 - x_phase * x_phase / 2 > F(".80")
    cost = (4 * F(".910") + 5 * F(".719")) ** 2 / F("32.92")
    ceilings = [1 / (cost + F(1, 2) + extra) for extra in [0, F(".80") ** 2 / F("1.5")]]
    assert ceilings[0] < F(".48") and ceilings[1] < F(".40")
    return {
        "extra_norm_squared": str(extra_norm),
        "minimum_extra_ratio": sqrt(float(lower)),
        "centered_polynomial_milli": c,
        "residual_squared": str(residual),
        "residual_decimal": float(residual),
        "mass_P": 2,
        "core_lower_W_T_X": [0.910, 0.719, 0.80],
        "upper_gain_WT_WTX": [float(z) for z in ceilings],
    }


def rank_certificate(inc, bound):
    """Exact rational left inverse of rounded meter means, with an error budget."""
    rounded = np.rint(1e7 * inc[:, [0, 2, 4, 5]]).astype(int)
    assert bound + 5.01e-8 < 6e-6
    mat = [
        [F(int(x), 10**7) for x in row] + [F(j == i) for j in range(4)]
        for i, row in enumerate(rounded)
    ]
    for j in range(4):
        mat[j] = [x / mat[j][j] for x in mat[j]]
        for i in range(4):
            if i != j:
                mat[i] = [
                    x - mat[i][j] * y for x, y in zip(mat[i], mat[j], strict=True)
                ]
    norm = max(sum(map(abs, row[4:])) for row in mat)
    factor = norm * 4 * F(6, 10**6)
    assert factor < F(2, 3)
    return {
        "rounded_times_1e7": rounded.tolist(),
        "inverse_inf": float(norm),
        "matrix_perturbation": float(factor),
    }


def meters(tape):
    m = tape["meters"]
    counts = np.asarray(m["counts"])
    xy = counts * (2 / m["trials"]) - 1
    z = xy[..., 0] + 1j * xy[..., 1]
    mag = float(abs(z).min())
    # Two-sided Hoeffding for each Bernoulli sign. Controls share the bound.
    risk = 1e-6
    delta = sqrt(2 * log(2 * counts.size / risk) / m["trials"]) + 2e-13
    radius = asin(sqrt(2) * delta / mag)
    scale = m["angle"]
    assert radius < 1e-5 and scale == 1 / 8
    seen = np.stack(
        [np.angle(z[:, :, i] / z[:, :, j]) / scale for i, j in ((1, 0), (3, 2), (4, 0))]
    )
    assert abs(seen).max() < 2
    inc = 9 * np.diff(seen, axis=1)
    predicted = np.array(tape["first"])[:4, [0, 0, 1, 1, 2, 3]]
    err = [
        float(np.max(abs(y - e * predicted)))
        for y, e in zip(inc, [1, -1, 0], strict=True)
    ]
    bound = 36 * radius / scale
    assert max(err) < bound
    return {
        "rank_certificate": rank_certificate(inc[0], bound),
        "risk": risk,
        "min_visibility": mag,
        "increment_radius": bound,
        "forward_reverse_held_error": err,
        "measured_PVWZTX": inc[0].tolist(),
    }


def recover(tape, k, rays):
    val, U = np.linalg.eigh(k)
    assert val[0] > 0 and val[-1] < 12
    theta = np.arccos(1 - val / 18)
    m = tape["length"]
    b = np.sin(np.outer(np.arange(1, m + 1), theta))
    gram = (b.T @ b) / m
    bounds = np.linalg.eigvalsh(gram)
    observed = np.linalg.solve(gram, np.array(tape["sine_means"]))
    direct = U.T @ rays.T
    expected = direct * (direct[:, 0] / np.sin(theta))[:, None]
    reserved = np.sin(np.outer(np.arange(m + 1, m + 9), theta)) @ observed
    err = float(abs(observed - expected).max())
    forecast = float(abs(reserved - tape["reserved"]).max())
    assert err < 1e-9 and forecast < 1e-8
    return (
        theta,
        observed,
        {
            "sine_gram": [float(bounds[0]), float(bounds[-1])],
            "coefficient_error_below": 1e-9,
            "eight_stop_error_below": 1e-8,
            "minimum_spacing": float(np.diff(theta).min()),
        },
    )


def beat(theta, observed):
    # Selection uses T and P alone. Both the sequence and the stop are searched.
    epochs = np.arange(1, 1025)
    choices = []
    for i, j in combinations(range(len(theta)), 2):
        gap = theta[j] - theta[i]
        if gap > 0.02 or theta[j] * 29 > theta[i] * 31:
            continue
        a, b = observed[[i, j], 0]
        if min(a, b) <= 0:
            continue
        u = np.exp(-1j * gap * epochs)
        p = a + b * u
        valid = abs(p) > 0.25 * (a + b)
        if not valid.any():
            continue
        t = observed[i, 2] + observed[j, 2] * u
        loss = np.where(valid, abs(t / p - 1j), np.inf)
        n = int(loss.argmin())
        choices.append((float(loss[n]), i, j, n + 1))
    choices.sort()
    loss, i, j, n = choices[0]
    gap = float(theta[j] - theta[i])

    def report(h):
        z = observed[i] + observed[j] * np.exp(-1j * gap * h)
        return {
            "stop": h,
            "visibility": float(abs(z[0]) / sum(observed[[i, j], 0])),
            "W_T_X": [[float(w.real), float(w.imag)] for w in z[1:] / z[0]],
        }

    return {
        "pairs": len(choices),
        "lines": [i, j],
        "radians_per_write": theta[[i, j]].tolist(),
        "min_T_error": loss,
        "next_pair_error": choices[1][0],
        "selected": report(n),
        "half_beat_later": report(n + round(np.pi / gap)),
    }


def triangle(k, rays):
    # Same edge readings with a different imposed boundary.
    assert np.array_equal(k[:3, :3], 7 * np.eye(3) - 1)
    a, b, t, _ = rays[:, :3]
    proj = np.eye(3) - np.ones((3, 3)) / 3
    assert np.allclose(proj @ (2 * t + a + b), 0)
    u = proj @ a / np.linalg.norm(proj @ a)
    v = proj @ b / np.linalg.norm(proj @ b)
    assert abs(u @ v) < 1e-12
    g = (u + 1j * v) / sqrt(2)
    gate = np.outer(g, g.conj())
    assert np.allclose(gate + gate.conj(), proj)
    y = rays[:, :3] @ gate @ a
    z = y[1:3] / y[0]
    return {
        "faces": [0, 1, 2],
        "eigenvalue": 7,
        "gain_P": float(y[0].real),
        "W_T": [[float(w.real), float(w.imag)] for w in z],
    }


def make():
    tape, d, lap, raw, upto = inputs()
    cert = [cyclic(d[:i], lap[:i, :i], raw[0, :i]) for i in upto]
    assert all(cert)
    k = lap / np.sqrt(d[:, None] * d)
    rays = raw / np.sqrt(d)
    theta, observed, accuracy = recover(tape, k, rays)
    return {
        "manifest_sha256": tape["manifest_sha256"],
        "tapes_sha256": TAPES,
        "chart_sha256": CHART,
        "booked_signs": tape["kicks"],
        "meters": meters(tape),
        "depth_faces": upto,
        "modulus": P,
        "krylov_determinants": cert,
        "native_gram_PWTX": (rays @ rays.T).tolist(),
        "any_exterior": aperture_bound(tape, d, lap, raw, upto),
        "long_clamp": accuracy,
        "two_line_control": beat(theta, observed),
        "clamped_triangle": triangle(k, rays),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2, allow_nan=False))
