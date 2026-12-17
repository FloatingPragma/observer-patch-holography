"""Match the measured radial and signed sphere modes independently of killing."""

import argparse
import json
from fractions import Fraction as F
from math import cos, expm1, log, log1p, pi, prod, sin, sqrt

import numpy as np

from ..survival import audit
from . import kernel as k

SEED = 202612171417
DEPTH = 12
OFFER = 1 << 20
AFTER = 1 << 22
M = 29
COIN = 15 / 16
OUT = k.HERE / "rates.json"


def harmonic(m, ell):
    return prod(F(m - j, m + 3 + j) for j in range(1, ell))


def radial(n):
    t = pi / n
    z = cos(t)
    rho = 2 * z * z / (1 + z)
    high = (1 + cos(3 * t)) / (1 + z)
    loss = sin(t / 2) ** 2
    mode = (2 * loss * (1 + 2 * z) / (1 + z)) / 12
    flux = t * loss / (4 * sin(t))
    return {
        "grid": n,
        "b3": rho,
        "b5": high,
        "gap_ratio": 4 * z * (1 + z) / (1 + 2 * z),
        "c_mode": mode,
        "c_flux": flux,
        "flux_from_mode": mode / flux,
        "cost_loss": loss,
        "cost_loss_thinned": 1 - COIN * (1 - loss),
    }


def two_rates(n):
    # Mix entire admitted steps. The fraction of the low-order ticket is
    # determined before seeing any transport, area or source response.
    r = radial(n)
    target = r["gap_ratio"]

    def residual(j):
        return float(1 - harmonic(j, 5)) - target * float(1 - harmonic(j, 3))

    lo, hi = 29, 30
    while residual(hi) < 0:
        lo, hi = hi, 2 * hi
    while lo + 1 < hi:
        j = (lo + hi) // 2
        if residual(j) < 0:
            lo = j
        else:
            hi = j
    p = 1.0 if n == 4 else residual(hi) / (residual(hi) - residual(lo))
    assert 0 <= p <= 1
    gap = sum(a * float(1 - harmonic(j, 3)) for a, j in ((p, lo), (1 - p, hi)))
    speed = min(gap, 12 * r["c_mode"])
    return {
        "grid": n,
        "orders": [lo, hi],
        "first": p,
        "radial_move": speed / (12 * r["c_mode"]),
        "angular_move": speed / gap,
        "common_gap": speed,
    }


def bridge():
    a, b, d = [harmonic(M, i) for i in (3, 5, 9)]
    x = radial(4)
    retain = float(1 - a) / (1 - x["b3"])
    k.close(1 - retain * (1 - x["b5"]), float(b))
    return {
        "m": M,
        "retention": retain,
        "b3": str(a),
        "b5": str(b),
        "b9": str(d),
        "slope_ratio": str((1 - b) / (1 - a)),
        "c_mode": float(1 - a) / 12,
        "c_flux": x["c_flux"] * retain,
        "response_gain_mode": float(1 - a) / (3 * a_price()),
        "response_gain_flux": float(1 - a) / 2,
        "loss": 3 / (M + 3),
        "loss_thinned": 1 - COIN * M / (M + 3),
    }


def a_price():
    assert k.phase.K == pi / 4
    return k.phase.K


def transitions(tape, station, keep=1.0):
    # Replay first steps of successful strings. No endpoint conditioning
    # on a continuously surviving trajectory after the first move.
    alive = np.full(OFFER, station, np.int8)
    for i in range(DEPTH + 1):
        move, _ = tape.marks(len(alive))
        alive += move
        if i == 0:
            first = alive.copy()
        mask = (alive > 0) & (alive < 4)
        alive = alive[mask]
        first = first[mask]
    if keep < 1:
        first = first[tape.rng.random(len(first)) < keep ** (DEPTH + 1)]
    counted = np.bincount(first, minlength=4)[1:]
    return counted


def ac():
    tape = audit.Tape(np.random.default_rng(SEED))
    K = np.array([[2, 1, 0], [1, 2, 1], [0, 1, 2]], dtype=np.int64)
    h = np.linalg.matrix_power(K, DEPTH) @ np.ones(3, dtype=np.int64)
    rows = K * h / (K @ h)[:, None]
    r = transitions(tape, 1)
    killed = transitions(tape, 1, COIN)

    def describe(counts):
        return {
            "counts": counts.tolist(),
            "b3": float(counts[0] / sum(counts)),
            "error": sqrt(log(6 / 0.001) / (2 * sum(counts))),
        }

    return {
        "offered": OFFER,
        "depth": DEPTH,
        "ideal_rows": rows.tolist(),
        "h": h.tolist(),
        "rate": describe(r),
        "thinned": describe(killed),
    }, tape


def probes(u):
    z = 1 - 2 * (u * u).sum(axis=1)
    return np.c_[z, 4 * z**2 - 1, 16 * z**4 - 12 * z**2 + 1, u[:, 0] * u[:, 1]]


def second_read(rng, u):
    # Fresh independent shot banks, including disjoint factors of z^4.
    def sign():
        p = np.clip((1 + u) / 2, 0, 1)
        return 2 * rng.binomial(k.SHOTS, p) / k.SHOTS - 1

    first = sign()
    z = 1 - 2 * (first * sign()).sum(axis=1)
    z2 = z * (1 - 2 * (sign() * sign()).sum(axis=1))
    z4 = (
        z2
        * (1 - 2 * (sign() * sign()).sum(axis=1))
        * (1 - 2 * (sign() * sign()).sum(axis=1))
    )
    return np.c_[z, 4 * z2 - 1, 16 * z4 - 12 * z2 + 1, first[:, 0] * first[:, 1]]


def killed_control(stars, signs, ticks, u):
    # Same 256 columns at both orders. Compare the Doob law itself
    # before and after independent 1/16 attrition at every attempt.
    idx = np.flatnonzero(ticks > 0)[:253]
    loc = np.vstack([stars, signs[idx]])
    t = np.r_[k.clock(stars), ticks[idx]]
    g = probes(np.vstack([stars, u[idx]]))[:, 0]
    out = {}
    for order in (4, M):
        gate = k.gate(loc @ loc.T, np.outer(t, t), order)
        q, eq, row = k.killed(order, gate, t)
        thinned, other, control = k.killed(order, gate * COIN, t)
        assert q.min() >= 0
        k.close(q.sum(axis=1), np.ones(len(q)))
        k.close(thinned, q)
        k.close(eq, other)
        k.close(control["ground"], COIN * row["ground"])
        f = g - eq @ g
        rho = eq @ (f * (q @ f)) / (eq @ (f * f))
        residual = sqrt((eq @ ((q @ f - rho * f) ** 2)) / (eq @ (f * f)))
        source = np.zeros(len(q))
        source[:2] = [0.5, -0.5]
        visits = np.linalg.solve(np.eye(len(q)) - q + eq, source / eq)
        field = (1 - rho) / (3 * a_price()) * visits
        observed = eq @ (field * f)
        ideal = (source @ f) / (3 * a_price())
        correction = eq @ (field * (q @ f - rho * f)) / (1 - rho)
        k.close(observed, ideal + correction, 1e-10)
        out[str(order)] = {
            "mode_response": float(observed),
            "ideal": float(ideal),
            "residual_bias": float(correction),
            "ground": float(row["ground"]),
            "ground_after": float(control["ground"]),
            "clock_cosine": float(row["clock_cosine"]),
            "g3_mean": float(eq @ g),
            "g3_projected_factor": float(rho),
            "g3_relative_residual": residual,
            "survivor_g3": (q[:3] @ g).tolist(),
            "direct_g3": ((gate[:3] @ g) / gate[:3].sum(axis=1)).tolist(),
        }
    return out


def angular():
    info, _, stock, stars = k.record()
    rng = np.random.default_rng(k.SEED)
    v = k.candidates(rng, k.WORDS)
    signs, ticks = k.measured(rng, v)
    k.close(k.shells.angular(stock), stars)
    frozen = json.loads((k.HERE / "receipt.json").read_text())
    assert frozen["registration"]["manifest"] == info["manifest"]
    assert frozen["zero_clipped_clocks"] == sum(ticks == 0)
    weights = k.gate(signs @ stars.T, np.outer(ticks, k.clock(stars)), M)
    rng = np.random.default_rng(SEED + 1)
    u = k.shells.angular(v)
    fresh = second_read(rng, u)
    exact = probes(u)
    rows = {}
    for name, w in zip(k.NAMES, weights.T, strict=True):
        p = w / w.sum()
        shots = rng.multinomial(AFTER, p)
        scores = shots @ fresh / AFTER
        # Conditional on the accepted indices, bound the shot contribution.
        var = 8 / k.SHOTS + 12 / k.SHOTS**2
        sd = lambda d, var=var: sqrt(expm1(d * log1p(var)))
        shot = np.array(
            [
                sd(1),
                4 * sd(2),
                16 * sd(4) + 12 * sd(2),
                sqrt(2 / k.SHOTS + 1 / k.SHOTS**2),
            ]
        )
        pilot = shot * np.linalg.norm(shots / AFTER) * sqrt(12 / 0.004)
        bank = np.array([1.0, 2.0, 3.125, 0.5]) * sqrt(2 * log(24 / 0.004) / AFTER)
        assert (abs(scores - p @ exact) < bank + pilot).all()
        rows[name] = {
            "misses": int(rng.negative_binomial(AFTER, w.mean())),
            "admitted": AFTER,
            "means": scores.tolist(),
            "finite_rows": (p @ exact).tolist(),
            "error": (bank + pilot).tolist(),
        }
    primary = 24 * k.WORDS * k.SHOTS
    return {
        "manifest": info["manifest"],
        "panel_256": killed_control(stars, signs, ticks, u),
        "terminal_odd_launch_misses": int(rng.negative_binomial(primary, 0.5)),
        "terminal_stock_misses": [
            int(rng.negative_binomial(primary, min(1.0, row[-1])))
            for row in k.path.hardware()[2]
        ],
        "extract": info["extract"],
        "word_seed": k.SEED,
        "word_count": k.WORDS,
        "terminal_shots_per_bank": k.SHOTS,
        "clipped": int(sum(ticks == 0)),
        "terminal_signs": 24 * k.WORDS * k.SHOTS,
        "columns": ["g3", "g5", "g9", "xy"],
        "settings": rows,
    }


def run():
    w, tape = ac()
    s = angular()
    centre = s["settings"]["centre"]
    b = centre["means"][0]
    r = w["rate"]["b3"]
    # Only the two g3 frequency estimates set this hold probability.
    move = (1 - b) / (1 - r)
    assert 0 < move < 1
    independent = transitions(tape, 2)
    hit = tape.rng.binomial(independent, move)
    leave = int(hit[0] + hit[-1])
    observed = 1 - 2 * leave / int(sum(independent))
    w.update(
        {
            "pairs": tape.pairs,
            "sha256": tape.sha.hexdigest(),
            "move": move,
            "move_interval": [
                (1 - b - sgn * centre["error"][0]) / (1 - r + sgn * w["rate"]["error"])
                for sgn in (1, -1)
            ],
            "middle_proposals": independent.tolist(),
            "kept": hit.tolist(),
            "b5_held": observed,
            "error_held": sqrt(2 * log(6 / 0.001) / sum(independent)),
        }
    )
    w["matched_rate"] = float((1 - b) / 12)
    w["flux_gain"] = float((1 - b) / 2)
    return {
        "seed": SEED,
        "extra_survival": COIN,
        "link": bridge(),
        "ac": w,
        "angular": s,
        "finite_spacing": [radial(n) for n in (4, 6, 12, 24, 48, 96)],
        "two_rates": [two_rates(n) for n in (4, 6, 12, 24, 48, 96)],
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    row = k.stable(run())
    if ap.parse_args().write:
        OUT.write_text(json.dumps(row, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(OUT.read_text()) == row
