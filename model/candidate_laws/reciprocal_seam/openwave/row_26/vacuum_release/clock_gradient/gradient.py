"""Clock and impulse forecasts from binary hands and directional echoes."""

from math import exp, log, pi, cos, cosh, sin, sqrt
import numpy as np
from scipy.integrate import quad

from ..boundary import HEIGHT, KAPPA, TAGS, G, images
from ..cone.lattice import BEARINGS, VERTICES
from .reader import COUNTER

C2 = 1 / 6  # squared long-wave speed at one exchange exposure per field comparison


def compose(F):
    ring, tip = F
    return (ring * np.roll(ring, -1)) ** 2 / tip


def hand(record):
    counts = {k: np.asarray(v) for k, v in record.items()}
    assert np.all(counts["half"] == COUNTER // 2)
    F = (counts["quarter"] - counts["reversed"]) / COUNTER
    assert np.max(abs((2 * counts["one"] / COUNTER - 1) - F * sin(1))) < 2.01 / COUNTER
    # Bracket both the incorporated six seams and the omitted tip seams.
    lo, hi = F - 1 / COUNTER, F + 1 / COUNTER
    L = compose(F)
    a, b = compose([lo[0], hi[1]]), compose([hi[0], lo[1]])
    v = -VERTICES[:, 1] / 12
    error = np.abs(v) @ np.maximum(b - L, L - a)
    return (
        F,
        L,
        dict(
            inward=v @ L,
            transverse=(VERTICES[:, 0] @ L) / 12,
            rounding_bound=error,
            no_tip=v @ compose([F[0], np.ones(6)]),
        ),
    )


def moment(F, L, q):
    m = F.mean()
    E = 1.5 + (24 if q == 0 else 0) - m
    V = 0.75 + L.mean() / 2 - m * m
    B = F @ (BEARINGS[:, 0] ** 2) / 18
    tensor = np.eye(2) / 8
    for v, w in zip(VERTICES, L, strict=True):
        tensor += w * (np.outer(v, v) - np.eye(2) / 4) / 12
    return dict(
        phase=E,
        spread=sqrt(V),
        phase_difference=2 * m,
        switch_frequency=1.0,
        escape=0.5,
        inverse_recoil=1 / B,
    ), tensor


def echoes(data):
    x, y, d = 3 * np.array(data) / (4 * COUNTER)
    return np.array([[x, d - (x + y) / 2], [d - (x + y) / 2, y]])


def local(row, q):
    F, L, motion = hand(row["edges"]["samples"][str(q)])
    moments, T = moment(F[0], L, q)
    assert np.max(abs(T - echoes(row["centre_echo"][str(q)]))) < 5 / COUNTER
    # No central readings in this stencil. Estimate the two Cartesian
    # derivatives from echoes at the six surrounding faces.
    others = np.array([echoes(z["echo"][str(q)]) for z in row["nearby"]])
    dx, dy = np.einsum("ia,ibc->abc", BEARINGS, others - others[0]) / 3
    gradient = 5 / 4 * np.trace(dy) - 1.5 * (dx[0, 1] + dy[1, 1])
    return dict(
        clocks=moments,
        motion=motion,
        echo_gradient=gradient,
        fraction=gradient / motion["inward"] if q else None,
    )


def intervals(rows):
    results = []
    seq = sorted(rows, key=lambda f: rows[f]["depth"])
    for i, j in zip(seq, seq[1:]):
        h, k = rows[i], rows[j]
        x, y = h["depth"] * HEIGHT, k["depth"] * HEIGHT
        change = 1 / x - 1 / y
        tags = {}
        for q in TAGS:
            inner, outer = h["tags"][str(q)], k["tags"][str(q)]
            c, d = inner["clocks"], outer["clocks"]
            signals = {m: C2 * log(d[m] / c[m]) / change for m in c}
            tags[str(q)] = dict(
                inner=x * x * inner["motion"]["inward"],
                outer=y * y * outer["motion"]["inward"],
                clock_coefficients=signals,
                work_per_inertia=(d["phase"] - c["phase"])
                / change
                * (1 / d["inverse_recoil"] + 1 / c["inverse_recoil"])
                / 2,
            )
        results.append(dict(faces=[i, j], tags=tags))
    return results


def waves():
    p = 6 / 5

    def W(u):
        return -p * sin(p * pi) / (pi * (cosh(p * u) - cos(p * pi)) * cosh(u / 2))

    A = quad(W, 0.0, 100.0, epsabs=1e-13, epsrel=1e-13)[0]
    D = quad(lambda u: W(u) * cosh(u), 0.0, 100.0, epsabs=1e-13, epsrel=1e-13)[0]
    K = images(576)[0]
    assert abs(K[3] - 3 * K[0]) < 1e-10
    tags = {}
    for q in TAGS:
        alpha = q * q / (4 * KAPPA)
        h = alpha * G / 4
        t = exp(-alpha * K[0])
        w = t**3
        m = 1.5 + (24 if q == 0 else 0) - t
        V = 0.75 + w / 2 - t * t
        # Radial inverse-square coefficients, all in the same hand and pitch.
        motion = h * w * (9 * A + 6 * D) / 48
        forecasts = dict(
            phase=C2 * h * t * D / m,
            spread=C2 * h * (2 * t * t - 1.5 * w) * D / (2 * V),
            phase_difference=-C2 * h * D,
            switch_frequency=0.0,
            escape=0.0,
            inverse_recoil=C2 * h * (D + A / 2),
            transverse_inverse_recoil=C2 * h * (D - A / 2),
            work_per_inertia=h * t * t * D / 6,
        )
        # V_ii = V_0 - v_i/r + O(r^-2).
        vr = h * w * (D + A) / 8
        vt = h * w * (D - A) / 8
        assert abs((5 * vr - vt) / 4 - motion) < 1e-15
        sign_control = {}
        for name, b in (("all_alike", 1.0), ("two_separated", -1 / 3)):
            Vmix = 0.75 + b * w / 2 - (t / 3) ** 2
            sign_control[name] = dict(
                motion=b * motion,
                phase=C2 * h * t * D / 3 / (m + 2 * t / 3),
                inverse_recoil=forecasts["inverse_recoil"],
                spread=C2 * h * (2 * t * t / 9 - 1.5 * b * w) * D / (2 * Vmix),
                echo_gradient=b * (5 * vr - vt) / 4,
            )
        tags[str(q)] = dict(
            motion=motion,
            forecasts=forecasts,
            ratios={k: v / motion for k, v in forecasts.items()} if q else {},
            sign_control=sign_control,
            radial_echo=vr,
            transverse_echo=vt,
            recoil_energy_product=m * t / 6,
        )
    return dict(moment0=A, moment1=D, c_squared=C2, tags=tags)
