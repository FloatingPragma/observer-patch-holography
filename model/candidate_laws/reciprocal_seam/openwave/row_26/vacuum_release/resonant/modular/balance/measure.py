"""Three transition thermometers from one orientation report on the L4 rim."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from ......receipts import matches
from ....band_drift.measure import clean
from ....boundary import KAPPA
from ...shell import RING, bound, require

HERE = Path(__file__).resolve().parent
N = 2**32
SHOTS = 2**38
SEED = 261215
COUNT = sqrt(2 * log(2 * 64 / 0.01) / SHOTS) + 1e-9
TIMES = (Q(1, 2), Q(2), Q(3))
EYE = np.eye(10)
Z = np.diag([1, -1] * 5)
D = np.array([1, 2, 2])


def source():
    raw = (HERE.parents[1] / "readings.json").read_bytes()
    data = json.loads(raw)
    reg, c = data["run"], data["calibration"]
    folder = HERE.parents[5] / "runs"
    for key, name in [
        ("manifest_sha256", "manifest.json"),
        ("archive_sha256", "level4-seed2026120113.npz"),
    ]:
        require(sha256((folder / name).read_bytes()).hexdigest() == reg[key], name)
    require(
        reg["release"] == "20261203-electric-seams-v1"
        and reg["level"] == 4
        and reg["seed"] == 2026120113
        and data["signal"]["links"] == N,
        "Different preparation",
    )
    # The simulator uses the c5 norm. The decoder sees only the unit meter.
    f = np.exp(-np.mean(c["kernel"]) / (4 * KAPPA))
    rim = {frozenset((RING[i - 1], RING[i])): (i - 1) % 5 for i in range(5)}
    P = np.zeros((5, 10, 10))
    for m in data["shell"]["moves"]:
        if frozenset(m["edge"]) in rim:
            edge = rim[frozenset(m["edge"])]
            i, j = m["start"], m["end"]
            P[edge, i, i] += 0.5
            if j is not None:
                P[edge, i, j] -= f ** (m["write"] ** 2) / 2
    B = P.sum(axis=0) - 2 * EYE
    require(np.allclose(P, P.transpose(0, 2, 1)), "Contact reversal")
    require(np.max(abs(Z @ B + B @ Z)) < 1e-12, "Wrong chirality")
    lo, hi = c["one"]
    require(lo < f < hi, "Meter missed")
    mid = (lo + hi) / 2
    g = abs(mid**16 + mid * np.exp(2j * np.pi * np.arange(3) / 5))
    delta = 17 * ((hi - lo) / 2 + 1e-10)
    return reg, sha256(raw).hexdigest(), P, g, delta


def launches(B):
    # Endpoints of a randomly chosen rim exchange. The sign of its
    # superposition is the report of an independent even/odd comparison.
    rho = np.zeros_like(B)
    for i, j in zip(*np.where(np.triu(B) < 0)):
        for sign in [-1, 1]:
            pair = (EYE[i] + sign * EYE[j]) / sqrt(2)
            rho += ((1 - 2 * sign * B[i, j]) / 20) * np.outer(pair, pair)
    require(np.max(abs(10 * rho - (EYE - B))) < 1e-12, "Independent parity")
    v = (EYE[0] + EYE[1]) / sqrt(2)
    yield "uniform", EYE / 10, Q(0), 1.0
    yield "local_plus", np.outer(v, v), Q(0), 1.0
    yield "local_minus", np.outer(Z @ v, Z @ v), Q(0), 1.0
    yield "parity_sign", rho, Q(0), 1.0
    for t in (Q(1, 4), Q(1, 2)):
        M = expm(-float(t) * (2 * EYE + B))
        output = M @ (EYE / 10) @ M.T
        yield (
            ("quiet_short" if t == Q(1, 4) else "quiet_long"),
            output / output.trace(),
            t,
            output.trace(),
        )


def monitor_error(t):
    """Unnormalized operator error of five weak odd tests per c2 step."""
    return float(t * Q(5, 100000) + t / N * (1800 * (2 + 8 * t) + Q(29, 2) * t))


def reports(B, rho, u):
    """Terminal means of the sign product and of the two phase arms."""
    U = expm(-1j * float(u) * B)

    def sign(V):
        return np.trace(Z @ U @ V @ rho @ V.conj().T @ U.conj().T).real

    correlation = sign((EYE + Z) / 2) - sign((EYE - Z) / 2)
    return [correlation] + [sign((EYE + s * 1j * Z) / sqrt(2)) for s in (1, -1)]


def decode(data, g, delta, prep_error):
    u = np.array(TIMES, float)
    reads = np.array(data) * (2 / SHOTS) - 1
    radii = (
        COUNT
        + u * delta
        + 2 * (prep_error + np.array([float(bound(N)(t)) for t in TIMES]))
    )

    def invert(f, y):
        A = np.linalg.inv(f(np.outer(u, g)))
        return A @ y, abs(A) @ radii + 1e-9

    p, dp = invert(np.cos, reads[:, 0])
    w, dw = invert(np.sin, (reads[:, 1] - reads[:, 2]) / 2)
    lo, hi = (p + w) / 2, (p - w) / 2
    e = (dp + dw) / 2
    bands = []
    for low, h, r, x in zip(lo, hi, e, g):
        require(low + r > 0 and h + r > 0, "Negative population")
        lower = None
        if low > r:
            a = log((low - r) / (h + r))
            lower = a / (x + np.sign(a) * delta)
        upper = None
        if h > r:
            b = log((low + r) / (h - r))
            upper = b / (x - np.sign(b) * delta)
        bands.append([lower, upper])
    work = -w @ g / 2
    radius = (dw @ g + delta) / 2
    return dict(
        low=lo.tolist(),
        high=hi.tolist(),
        radius=e.tolist(),
        beta=bands,
        internal_shift=[work - radius, work + radius],
    )


def from_success(count, g, delta, eps):
    """Independent exposure reading from the retained fraction alone."""

    def port(b):
        return np.exp(-2 * b) * (D @ np.cosh(g * b / 2)) / 5

    rate = count / SHOTS
    err = 2 * eps + COUNT / 2 + delta / 2
    return [
        brentq(lambda b: port(b) - target, 0, 2) for target in (rate + err, rate - err)
    ]


def experiment():
    reg, digest, P, g, delta = source()
    B = P.sum(axis=0) - 2 * EYE
    rng = np.random.default_rng(SEED)
    result = {}
    for name, rho, t, prob in launches(B):
        eps = monitor_error(t)
        counts = [
            [
                int(rng.binomial(SHOTS, round((1 + m) / 2, 12)))
                for m in reports(B, rho, u)
            ]
            for u in TIMES
        ]
        item = decode(counts, g, delta, eps / sqrt(prob))
        item.update(
            plus_counts=counts,
            hand_shift=np.trace(rho @ B),
            stationary=bool(np.linalg.norm(B @ rho - rho @ B) < 1e-12),
        )
        if t:
            kept = int(rng.binomial(SHOTS, round(prob, 12)))
            item.update(
                filter_t=float(t),
                norm_error=eps,
                projected_retained=prob,
                retained_count=kept,
                beta_from_port=from_success(kept, g, delta, eps),
            )
        result[name] = item
    low = result["local_plus"]["internal_shift"]
    high = result["local_minus"]["internal_shift"]
    return clean(
        dict(
            run=reg,
            source_sha256=digest,
            steps=N,
            shots=SHOTS,
            seed=SEED,
            times=list(map(float, TIMES)),
            gaps=g.tolist(),
            gap_error=delta,
            mean_count_error=COUNT,
            opposite_sign_work=[high[0] - low[1], high[1] - low[0]],
            results=result,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    if parser.parse_args().verify:
        require(matches(HERE / "readings.json", experiment()), "Changed balance")
        print("Verified the three line comparisons and independent quiet rates.")
    else:
        print(json.dumps(experiment(), indent=2))
