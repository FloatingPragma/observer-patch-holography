"""Transverse survivor comparison on the law. No metric or curvature fitted to the readings."""

import argparse
import json
from fractions import Fraction as F
from math import pi, prod, sqrt
from pathlib import Path

import numpy as np

from ..scatter import path, phase, radii, shells
from ..scatter import redistribution as red

HERE = Path(__file__).parent
SEED = 202612171355
ORDERS = (2, 4, 8, 16, 32)
SHOTS = 1 << 24
WORDS = 1 << 16
NAMES = ("centre", "plus", "minus")


def close(a, b, atol=2e-11):
    np.testing.assert_allclose(a, b, atol=atol, rtol=0)


def moments(m):
    """Full sphere beta moments, computing both harmonic slopes independently."""
    cp = prod(F(2 * j + 3, 2 * j + 6) for j in range(m))
    z = [
        prod(F(2 * j + 3 + 2 * m, 2 * j + 6 + 2 * m) for j in range(l))
        for l in range(1, 4)
    ]
    a, b, c = 2 * z[0] - 1, 4 * z[1] - 4 * z[0] + 1, 8 * z[2] - 12 * z[1] + 6 * z[0] - 1
    dipole = (4 * b - 1) / (3 * a)
    quad = (2 * c - a) / a
    assert a == F(m, m + 3) and dipole == F(m - 1, m + 4)
    assert quad == F((m - 1) * (m - 2), (m + 4) * (m + 5))
    return cp, a, dipole, quad


def green(m):
    # Entire odd spectrum. Only the sign of the first coordinate is reflected.
    rho = F(1)
    squared = F(0)
    gains = []
    for ell in range(2, m + 2):
        rho *= F(m - ell + 1, m + ell + 2)
        D = (ell - 1) * (ell + 3)
        gain = rho / (m * (1 - rho))
        assert 0 <= gain <= F(1, D)
        gains.append(float(gain))
        squared += (ell + 1) ** 2 * (F(1, D) - gain) ** 2
    tail = F(1, m + 2) / (1 - F(4, (m + 3) ** 2)) ** 2
    # For sigma = (delta_plus - delta_minus)/2 the squared norm factor is 1/2.
    return {
        "post_launch_first_six": gains[:6],
        "L2_error_upper": sqrt(float((squared + tail) / 2)),
    }


def clock(u):
    return np.sqrt(np.maximum(0.0, 1 - (u * u).sum(axis=-1)))


def point(v):
    return path.BASIS.T @ phase.raw(v) @ path.BASIS[:, 0]


def record():
    info = phase.setup()
    launch = path.prepare()
    routes = [radii.BALANCED[name] for name in NAMES]
    stock = np.array([point(w) for w in routes])
    u = np.array([red.projected(w) for w in routes])
    close(u, np.array([radii.VECTORS[i] for i in NAMES]))
    close(shells.angular(stock), u)
    rng = np.random.default_rng(SEED - 1)
    codes = np.array(phase.codes())
    assert codes.shape == (3, 64)
    targets = [phase.word(k) for k in codes.tolist()]
    read = []
    for w, z, loc in zip(routes, stock, u, strict=True):
        anchors = [red.clock(rng, j, 1 / 4) for j in loc]
        tick = sqrt(max(0, 2 * (sum(x["rate"] ** 2 for x in anchors) - 1)))
        close(tick, clock(loc), 0.001)
        v = phase.raw(w) @ launch
        data = []
        for w2 in targets:
            _, adj = phase.prepare_echo(w2)
            end = abs(adj @ v) ** 2
            close(end.sum(), 1)
            raw = end[:2].sum()
            close(raw, abs(np.vdot(point(w2), z)) ** 2)
            data.append(raw)
        read.append(
            {
                "clock_rates": [x["rate"] for x in anchors],
                "clock_norm": tick,
                "raw_return_probabilities": data,
            }
        )
    flip = (path.move(0, 2) + path.move(1, 3)) * 2
    twist = (path.phase(2) + path.phase(3)) * 2
    for seq, sign in [(flip, [1, -1, -1]), (twist, [-1, -1, 1])]:
        t = path.BASIS.T @ phase.raw(seq) @ path.BASIS
        z = np.array([point(w) for w in targets])
        close(shells.angular(z @ t.T), sign * shells.angular(z))
    return info, read, stock, u


def gate(dot, prod_n, m):
    plus = np.clip((1 + dot + prod_n) / 2, 0.0, 1.0)
    minus = np.clip((1 + dot - prod_n) / 2, 0.0, 1.0)
    return plus**m - minus**m


def cubature(m, u):
    """A deterministic half of a normalized whole-S3 product rule."""
    k = m + 4
    c = np.arange(1, k // 2 + 1) * pi / (k + 1)
    z, w = np.polynomial.legendre.leggauss(k // 2)
    p = np.arange(2 * k) * pi / k
    c, z, p = np.meshgrid(c, z, p, indexing="ij")
    mass = (2 * np.sin(c) ** 2 / (k + 1)) * w[None, :, None] / (4 * k)
    b = np.sqrt(1 - z * z)
    v = (
        np.stack([b * np.cos(p), b * np.sin(p), z], axis=-1) * np.sin(c)[..., None]
    ).reshape(-1, 3)
    n = np.cos(c).ravel()
    weights = mass.ravel() * n
    cp, a, dipole, quad = map(float, moments(m))
    got = (gate(u @ v.T, np.outer(clock(u), n), m) * weights) @ features(v)
    expected = (
        cp
        * a
        * clock(u)[:, None]
        * features(u)
        * [1, dipole, dipole, dipole, quad, quad, quad]
    )
    close(got, expected, 3e-15)
    return np.max(abs(got - expected))


def features(u):
    x, y, z = u.T
    return np.stack([np.ones(len(u)), x, y, z, x * y, y * z, z * x], axis=1)


def candidates(rng, count):
    v = np.zeros((count, 4), dtype=complex)
    v[:, 0] = 1
    for _ in range(64):
        shells.step(v, rng.integers(2048, size=count, dtype=np.uint16))
    close((abs(v) ** 2).sum(axis=1), np.ones(count))
    return v


def measured(rng, v):
    u = shells.angular(v)
    p = np.clip((1 + u) / 2, 0, 1)
    signs = 2 * rng.binomial(SHOTS, p) / SHOTS - 1
    # Marginal law of independent renewal success counts, checked in record().
    ticks = rng.binomial(SHOTS, np.sqrt(2 * p * (1 - p))) / SHOTS
    n = np.sqrt(np.clip(2 * ((ticks**2).sum(axis=1) - 1), 0.0, 1.0))
    # Keep every proposal. A clipped zero clock has zero reflected weight.
    return signs, n


def row(m, stock, u, v, signs, ticks, rng):
    cp, a, di, qu = map(float, moments(m))
    angles = signs @ u.T
    product = np.outer(ticks, clock(u))
    k = gate(angles, product, m)
    # Coupled fair tickets. Using a single max of m uniforms gives the same law.
    b = rng.random(k.shape) ** (1 / m)
    success = (2 * b <= 1 + angles + product) & (2 * b > 1 + angles - product)
    n = success.sum(axis=0)
    f = features(signs)
    realized = (success.T @ f) / n[:, None]
    exact = k.T @ f / k.sum(axis=0)[:, None]
    bare = abs(v @ stock.conj().T) ** (2 * m)
    assert (n > 0).all()
    return {
        "order": m,
        "point_source_green": green(m),
        "sphere_cubature_max_error": cubature(m, np.vstack([u, shells.angular(v[:6])])),
        "eigenvalue": a,
        "row_perfect": [3 * pi / 2 * cp * a * float(x) for x in clock(u)],
        "predicted_plus_xy": [0.5 * di, 0.25 * qu],
        "scaled_gaps": [m * (1 - di), m * (1 - qu)],
        "mean_ticket": k.mean(axis=0).tolist(),
        "successes": n.tolist(),
        "admitted_x_xy": realized[:, [1, 4]].tolist(),
        "weighted_x_xy": exact[:, [1, 4]].tolist(),
        "bare_pair_mean": bare.mean(axis=0).tolist(),
        "bare_pair_perfect": 6 / ((m + 1) * (m + 2) * (m + 3)),
        "bare_x_xy": ((bare.T @ f) / bare.sum(axis=0)[:, None])[:, [1, 4]].tolist(),
        "bare_predicted_plus_xy": [
            0.5 * m / (m + 4),
            0.25 * m * (m - 1) / ((m + 4) * (m + 5)),
        ],
    }


def held(rng, q, admit, x):
    # First two marked transitions. Aggregate geometric waits by start setting.
    count = 1 << 18
    endpoints = []
    failures = []
    for start in (1, 2):
        visits = np.zeros(len(x), dtype=int)
        visits[start] = count
        lost = []
        for _ in range(2):
            lost.append(
                int(
                    rng.negative_binomial(visits.clip(min=1), np.minimum(1, admit))[
                        visits > 0
                    ].sum()
                )
            )
            visits = sum(
                rng.multinomial(j, a) for j, a in zip(visits, q, strict=True) if j
            )
            assert visits.sum() == count
        endpoints.append(int(rng.binomial(visits, np.clip((x + 1) / 2, 0, 1)).sum()))
        failures.append(lost)
    observed = (endpoints[0] - endpoints[1]) / count
    ideal = 0.5 * ((q[1] - q[2]) @ (q @ x))
    erased = np.diff(rng.binomial(count, 0.5, size=2))[0] / count
    return {
        "per_start": count,
        "misses": failures,
        "plus_sign_counts": endpoints,
        "predicted_two_hop_dipole": ideal,
        "observed_two_hop_dipole": observed,
        "pauli_scramble": erased,
    }


def killed(m, k, t):
    # Genuine finite killing. Measured catalogue need not be a sphere design.
    p = k / t[None, :] / (m * len(t))
    assert p.sum(axis=1).max() <= 1
    sym = p * np.sqrt(t[None, :] / t[:, None])
    close(sym, sym.T)
    e, z = np.linalg.eigh(sym)
    h = np.abs(z[:, -1]) * np.sqrt(t)
    q = p * h[None, :] / (e[-1] * h[:, None])
    close(q.sum(axis=1), 1.0)
    return (
        q,
        z[:, -1] ** 2,
        {
            "max_survive": max(p.sum(axis=1)),
            "ground": e[-1],
            "clock_cosine": h @ t / (np.linalg.norm(h) * np.linalg.norm(t)),
        },
    )


def panel(m, stock, v, signs, ticks):
    # Finite measured catalogue. Reference sites use their calibrated matched means.
    a = shells.angular(stock)
    idx = np.flatnonzero(ticks > 0)[:253]
    loc = np.vstack([a, signs[idx]])
    t = np.r_[clock(a), ticks[idx]]
    z = np.vstack([stock, v[idx]])
    source = np.zeros(len(t))
    source[1:3] = [0.5, -0.5]
    out = {}
    rng = np.random.default_rng(SEED + 1)
    for rule in ("reflected", "survived", "race", "raw"):
        extra = {}
        if rule == "reflected":
            k = gate(loc @ loc.T, np.outer(t, t), m)
            weights = k.sum(axis=1)
            q = k / weights[:, None]
            speed = m
            admit = weights / len(t)
            reflected = k
        elif rule == "survived":
            q, weights, extra = killed(m, reflected, t)
            speed = m
            # A finite long-survivor row can be replayed from its calibrated table.
            admit = np.ones(len(t))
        else:
            k = abs(z @ z.conj().T) ** (2 * m)
            weights = k.sum(axis=1)
            q = k / weights[:, None]
            speed = m
            admit = weights / len(t)
            if rule == "race":
                weights *= t
                q *= t[None, :] / (t[:, None] + t[None, :])
                q += np.diag(1 - q.sum(axis=1))
                speed *= 2
        eq = weights / weights.sum()
        assert q.min() >= 0.0
        close(q.sum(axis=1), np.ones(len(t)))
        close((q * eq[:, None]).T, q * eq[:, None])
        op = speed * (np.eye(len(t)) - q)
        rhs = (16 / pi) * source / eq
        H = np.linalg.solve(op + np.ones((len(t), 1)) * eq, rhs)
        close(eq @ H, 0)
        restored = pi / 16 * eq * (op @ H)
        close(restored, source)
        # A signed polar moment, independently of the scalar charge.
        close(loc.T @ restored, [0.5, 0.5, 0.0])
        close(np.ones(len(t)) @ restored, 0)
        # Same signs at both launch settings fail the closed-graph solvability test.
        close(eq @ op, np.zeros(len(t)))
        close(eq @ (abs(rhs)), 16 / pi)
        inside = np.linalg.norm(loc, axis=1) < 7 / 8
        assert inside[:3].all() and not inside.all()
        paid = abs(source[inside])
        stay = q[inside][:, inside]
        visits = np.linalg.solve((np.eye(len(stay)) - stay).T, paid)
        exit_profile = visits @ q[inside][:, ~inside]
        close(exit_profile.sum(), 1)
        out[rule] = {
            "stopped_positive_source": {
                "inside": int(inside.sum()),
                "total_visits": visits.sum(),
                "total_outflow": exit_profile.sum(),
                "largest_exit": exit_profile.max(),
            },
            **extra,
            "held": held(rng, q, admit, shells.angular(z)[:, 0]),
            "size": len(t),
            "minimum_weight": eq.min(),
            "constraint_error": max(abs(restored - source)),
            "restored_vector": (loc.T @ restored).tolist(),
            "normalized_visit_contrast": source @ H,
            "opposite_contrasts": (H[1:3] - H[0]).tolist(),
            "same_sign_defect": pi / 16 * (eq @ abs(rhs)),
        }
    return out


def continuum(rng, z, n=1 << 16):
    # Independent continuous-limit control, not a claim about finite word support.
    # Conditional on m pair returns, squared projection has Beta(m+1,3) law.
    out = []
    u = shells.angular(z[None, :])[0]
    x, y, _ = u
    for m in (16, 64, 256, 1024):
        q = rng.standard_normal((n, 4)) + 1j * rng.standard_normal((n, 4))
        q -= np.outer(q @ z.conj(), z)
        q /= np.linalg.norm(q, axis=1)[:, None]
        s = rng.beta(m + 1, 3, size=(n, 1))
        proposal = shells.angular(np.sqrt(s) * z + np.sqrt(1 - s) * q)
        new = clock(proposal)
        shift = m * (features(proposal)[:, [1, 4]] - [x, x * y])
        race = 2 * new / (clock(u) + new)
        row = {}
        for key, estimate in [("raw", shift), ("race", race[:, None] * shift)]:
            row[key] = {
                "mean": estimate.mean(axis=0).tolist(),
                "se": (estimate.std(axis=0, ddof=1) / sqrt(n)).tolist(),
            }
        out.append({"order": m, **row})
    return out


def run():
    rng = np.random.default_rng(SEED)
    info, read, stock, u = record()
    v = candidates(rng, WORDS)
    signs, ticks = measured(rng, v)
    return {
        "job": "20261216-v5-r13952-02",
        "registration": info,
        "calibration": read,
        "sites": NAMES,
        "seed": SEED,
        "proposals": WORDS,
        "rounds": 64,
        "pilot_per_axis": SHOTS,
        "zero_clipped_clocks": int((ticks == 0).sum()),
        "moments": [row(m, stock, u, v, signs, ticks, rng) for m in ORDERS],
        "reversible_panel_m4": panel(4, stock, v, signs, ticks),
        "continuum_check": continuum(rng, stock[1]),
    }


def stable(data):
    if isinstance(data, dict):
        return {k: stable(v) for k, v in data.items()}
    if isinstance(data, (tuple, list)):
        return [stable(x) for x in data]
    if isinstance(data, float):
        return round(float(data), 10) if abs(data) > 5e-11 else 0.0
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = stable(run())
    output = HERE / "receipt.json"
    if args.write:
        output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(output.read_text()) == result
    print(
        "Verified three matched routes, five nonspherical steps and the finite signed response."
    )
