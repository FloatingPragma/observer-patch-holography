"""Recover a regular field mean from unit releases without a strict-write lottery."""

import json
from hashlib import sha256
from math import asin, cos, exp, pi, prod, sin, sqrt, tan

import numpy as np

from .registration import HERE

GAIN = sqrt(sqrt(1.5) * sqrt(3) / 36)
SIDE = 4 * pi / sqrt(3)
G = pi / 4
CHI = 1 / 108
EPS = 4e-10


def gaussian(degree=24):
    x, w = np.polynomial.hermite_e.hermegauss(degree)
    return x, w / sqrt(2 * pi)


def occupation(x):
    d = CHI * (1 + 2 * x) / 2
    w = np.hypot(G, d)
    p = (G * np.sin(w) / w) ** 2
    t = (G / w) ** 2 * (1 - np.sin(2 * w) / (2 * w)) / 2
    n10 = 1j * G * np.sin(2 * w) / (2 * w) - d * p / G
    t10 = 1j * p / (2 * G) - d * t / G
    return p, t, n10, t10


def moments(v):
    x, w = gaussian()
    p, t, *_ = occupation(x * sqrt(v))
    return w @ p, w @ t


def covariances(n, delay):
    # A second derivation sums the diagonal symbol and opposite row
    # by parity. The transform over the row gives every pair separation.
    k = 2 * pi * np.arange(n) / n
    spec = np.zeros((2, n))
    for i in range(0, n, 32):
        a = k[i : i + 32, None]
        lam = 4 * (np.sin(a / 2) ** 2 + np.sin(k / 2) ** 2 + np.sin((a - k) / 2) ** 2)
        if i == 0:
            lam[0, 0] = 1
        v = 36 * np.sin(a / 2) ** 2 / np.sqrt(lam * (1 - lam / 36))
        phase = np.cos(2 * delay * np.arcsin(np.sqrt(lam) / 6))
        spec[0] += v.sum(axis=0) / n
        spec[1] += ((v * phase)[::2] - (v * phase)[1::2]).sum(axis=0) / n
    return np.fft.ifft(spec).real


def displacement_variance(cov, count, k, arms):
    # Cross-row spacelike field probes commute. Only the diagonal
    # needs the full transfer and residence matrices.
    v = cov[0, 0]
    x, w = gaussian()
    q = x * sqrt(v)
    p, t, u, r = occupation(q)
    means = []
    total = 0.0
    for i, (a, b) in enumerate(arms):
        f = a * p + b * t
        means.append(w @ f)
        total += count * (w @ ((f - w @ f) ** 2 + abs(a * u + b * r) ** 2))
        for j, (c, d) in enumerate(arms[: i + 1]):
            for shift in range(1 if i == j else 0, count):
                rho = cov[int(i != j), 8 * shift] / v
                if i != j:
                    rho = -rho
                pj, tj, *_ = occupation(q[:, None] * rho + q * sqrt(1 - rho**2))
                pair = (w * (f - means[i])) @ (c * pj + d * tj - means[j]) @ w
                total += 2 * (count - shift) * pair * (2 if i != j and shift else 1)
    return k * k * total


def clip(cap, delta, v, scale, order=12):
    # Normal-order the unbounded Gaussian to the right.
    weights = [1.0]
    for p in range(order):
        weights = [
            left + right * (cap + (p - j) * delta)
            for j, (left, right) in enumerate(
                zip([0.0] + weights, weights + [0.0], strict=True)
            )
        ]
    bound = sum(
        t * sqrt(prod(range(1, 2 * j, 2)) * v**j) for j, t in enumerate(weights)
    )
    return bound**2 / scale ** (2 * order - 1)


def read_local(counts, trials):
    (p1, e1), (p2, e2) = counts
    p = (p1 + p2) / (2 * trials)
    return p, 4.5 * (p - 64 * (e1 - e2) / trials)


def read(row, trials):
    n = row["side"]
    count = row["pairs_per_group"]
    l = SIDE / n
    tick = l * sqrt(1.5) / 3
    delay = row["delay"]
    stop = row["stop"]
    assert delay == round(0.5 / tick) and stop == round(1.75 / tick)
    assert delay + 2 < n // 2 and count * 8 <= n
    cov = covariances(n, delay)
    v = cov[0, 0]
    pt, tt = moments(v)
    p, t = read_local(row["local"], trials)
    lam = 8 * sin(pi / n) ** 2
    theta = 2 * asin(sqrt(lam) / 6)
    nu = sqrt(lam * (1 - lam / 36))
    k = GAIN * l**1.5 * 2 * sin(pi / n) / lam
    arms = [
        (
            cos(j * theta) + tan(theta / 2) * sin(j * theta),
            -2 * tan(theta / 2) * sin(j * theta),
        )
        for j in (stop + delay, stop)
    ]
    coeff = k * count * np.array(arms)

    def predict(q, r):
        a, b = coeff @ [q, r]
        return np.array([a + b, a - b, b])

    field = predict(p, t)
    exact = predict(pt, tt)
    observed = 512 * np.array([(2 * y - trials) / trials for y in row["field"]])
    vac = GAIN**2 * l**3 * n**2 * 18 / (4 * nu)
    var = displacement_variance(cov, count, k, arms)
    x, w = gaussian()
    f = x * sqrt(v)
    occ, res, *_ = occupation(f)
    cross = (
        2
        * k
        * count
        * sum(
            9 * lam * k / nu * cos(j * theta) * ((w * f) @ (a * occ + b * res)) / v
            for j, (a, b) in zip((stop + delay, stop), arms, strict=True)
        )
    )
    norm = abs(coeff).sum(axis=0)
    clip_e = clip(1 + 2 / 9, 4 * CHI * 12, v, 64)
    clip_q = clip(norm.sum(), 4 * CHI * 18 * lam * k / nu, vac, 512)
    e_err = 64 * EPS + clip_e
    q_err = 512 * EPS + clip_q
    p_err = EPS / 2
    tol = q_err + norm @ [p_err, 4.5 * (p_err + e_err)]
    local = max(abs(i / trials - pt) for i, j in row["local"])
    near = max(
        abs(64 * (2 * j - trials) / trials - s * (pt - 2 * tt / 9))
        for s, (i, j) in zip((1, -1), row["local"], strict=True)
    )
    assert local < p_err and near < e_err
    return {
        "side": n,
        "tick": tick,
        "V": v,
        "gaussian": [pt, tt],
        "pilot": [p, t],
        "predicted": field.tolist(),
        "observed": observed.tolist(),
        "exact": exact.tolist(),
        "held_gap": max(abs(field - observed)),
        "tol": tol,
        "clip_error": [clip_e, clip_q],
        "local_gap": [local, near],
        "displacement_variance": var,
        "free_variance": vac,
        "mixed_term": cross,
        "total_variance": vac + var + cross,
        "controls": {
            "instant": abs(predict(p, p)[0] - observed[0]),
            "half": abs(predict(0.5, t)[0] - observed[0]),
            "no_residence": abs(predict(p, 0)[0] - observed[0]),
            "equal": abs(field[1] - observed[0]),
            "late_only": abs(field[2] - observed[0]),
        },
    }


def make():
    data = (HERE / "wick_release_signs.json").read_bytes()
    raw = json.loads(data)
    prior = (HERE / "wick_motion_signs.json").read_bytes()
    assert sha256(prior).hexdigest() == raw["reference"]
    pilot = json.loads(prior)
    assert raw["manifest_sha256"] == pilot["manifest_sha256"]
    pk = moments(18)[0]
    p0 = pilot["records"][0]["occupancy"] / pilot["trials"]
    rows = [read(row, raw["trials"]) for row in raw["rows"]]
    p = rows[-1]["gaussian"][0]
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "receipt": sha256(data).hexdigest(),
        "PK": [pk, p0],
        "rows": rows,
        "limit_estimate": p
        * GAIN
        * SIDE**1.5
        / (pi * sqrt(32))
        * (cos(1.75) + cos(2.25)),
        "sampling_risk": 2 * 29 * exp(-raw["trials"] * (EPS - 2e-13) ** 2 / 2),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
