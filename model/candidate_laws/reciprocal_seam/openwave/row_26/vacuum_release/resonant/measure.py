"""An electrically stationary pair and its full ten-word release."""

import argparse
import json
from math import cos, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ....receipts import matches
from ....row_27.pentagon_light.measure import receipt
from ..band_drift.measure import clean
from ..sphere import Survey, Vacuum, KAPPA
from .shell import bound, certificate, require, Q, RING

HERE = Path(__file__).resolve().parent
N = 2**32
SHOTS = 2**38
SEED = 126271
EPS = sqrt(log(2 * 16 / 0.01) / (2 * SHOTS)) + 1e-13


def calibration(v, cert):
    """Read one odd contact. Hold back the four-charge and collective records."""
    norm = []
    for a, b in zip(RING, RING[1:] + RING[:1]):
        k = v.kick(a, b)
        norm.append(float(k @ k))
    require(max(norm) - min(norm) < 1e-10, "Rim rotation")
    H = 52 * np.eye(10)
    for row in cert["moves"]:
        i, j = row["start"], row["end"]
        if j is not None and i != j:
            k = v.kick(*row["edge"])
            H[i, j] = -0.5 * np.exp(-(k @ k) * row["write"] ** 2 / (4 * KAPPA))
    rng = np.random.default_rng(SEED)

    def observe(y):
        count = int(rng.binomial(SHOTS, round(y, 13)))
        lo, hi = count / SHOTS - EPS, count / SHOTS + EPS
        require(lo <= y <= hi, "Count interval")
        return dict(count=count, probability=[lo, hi])

    meter = observe(0.5 + H[0, 9])
    u, w = meter["probability"]
    one = 1 - 2 * w, 1 - 2 * u
    four = tuple(x**16 for x in one)
    checks = {}
    for q, j in ((1, 9), (4, 1)):
        low = observe(0.5 + H[0, j])
        high = observe(0.5 - H[0, j])
        a, b = low["probability"]
        c, d = high["probability"]
        checks[str(q)] = dict(low=low, high=high, gap=[c - b, d - a])
    detuned = observe(0.5)
    # Local split at 512 instead of separate radiative minima. The
    # signed visibility is bounded uniformly in the unknown wait.
    mu = -32 * log(one[0])
    require(mu < 0.078, "Large displacement")
    local_gap = one[0] ** 64 * cos(mu)
    return H, dict(
        shots=SHOTS,
        seed=SEED,
        error=EPS,
        unit_meter=meter,
        one=list(one),
        four=list(four),
        stationary=checks,
        word_copy=detuned,
        local_floor=local_gap,
        kernel=norm,
    )


def read(c):
    lo, hi = c["one"]
    return [(x + x**16) for x in (lo, hi)]


def release(H, c):
    plus = np.ones(10) / sqrt(10)
    minus = plus.copy()
    minus[1::2] *= -1
    left = (plus + minus) / sqrt(2)
    local = np.eye(10)[0]

    def spectrum(y):
        e = y @ H @ y
        require(np.linalg.norm(H @ y - e * y) < 1e-11, "Collective energy")
        return float(e)

    low, high = map(spectrum, (plus, minus))
    gap = read(c)
    require(gap[0] < high - low < gap[1], "Held gap")
    out = []
    for t in [Q(2, 5), Q(4, 5), Q(8, 5), Q(12, 5), Q(16, 5)]:
        u = expm(-1j * float(t) * (H - 52 * np.eye(10)))
        a, b = (float(t) * x / 2 for x in gap)
        points = [a, b] + [y * pi / 2 for y in range(1, 4) if a <= y * pi / 2 <= b]
        ideal = [sin(x) ** 2 for x in points]
        p = float(np.linalg.norm((u @ left)[1::2]) ** 2)
        require(min(ideal) - 1e-12 <= p <= max(ideal) + 1e-12, "Held population")
        err = float(bound(N)(t))
        envelope = [max(0, min(ideal) - err - 1e-9), min(1, max(ideal) + err + 1e-9)]
        out.append(
            dict(
                t=float(t),
                hand=sin(float(t) / 2) ** 2,
                vector_error=err,
                right_band=envelope,
                right_projected=p,
                local_projected=list(abs(u @ local) ** 2),
            )
        )
    # Distinct angular waves, each with two branches. Kinematics check
    # only. Phase around a discrete ring is not a momentum calibration.
    r, u = -2 * H[0, 1], -2 * H[0, 9]
    freq = [sqrt(r * r + u * u + 2 * r * u * cos(k * 2 * pi / 5)) for k in range(3)]
    return dict(links=N, low=low, high=high, forecast=gap, gaps=freq, release=out)


def experiment():
    s = Survey(4)
    reg = receipt(s)
    cert = certificate(s)
    H, c = calibration(Vacuum(s.full), cert)
    return clean(
        dict(
            run={k: v for k, v in reg.items() if k != "packet_overlap"},
            shell=cert,
            calibration=c,
            signal=release(H, c),
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    result = experiment()
    if args.verify:
        require(matches(HERE / "readings.json", result), "Changed source")
        print("Verified the ten charge placements, odd readings and finite release.")
    else:
        print(json.dumps(result, indent=2))
