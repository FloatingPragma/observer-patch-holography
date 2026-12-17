"""Independent reports by disjoint accepted triples, versus reusing the last two signs."""

import json
from fractions import Fraction as F
from itertools import product
from math import exp

import numpy as np
from flint import arb, ctx

from ..sky import report, sky
from ..skystress import transport

A = F(23, 64)
E = F(55, 64)
M = F(37, 192)
N = 2**17
SEED = 202612171237


def register():
    archive = sky.registration()
    check = report.channel.registration()
    assert check["manifest"] == archive["manifest"]
    before = report.ready((1, 1))
    assert before == report.ready((3, 2))
    fair = abs(report.channel.pulse(0, 1)[:, 2]) ** 2
    assert np.max(abs(fair - [0, 0.5, 0.5, 0])) < 1e-13
    trial = transport.tagged()
    for data in trial["outside_and_inside"]:
        for s in (-1, 1):
            assert abs(data[f"Z{s}"][2] - (0.875 + s / 16)) < 1e-12
            assert abs(data[f"X{s}"][2] - 0.875) < 1e-12
    shifted = np.mean(
        [trial["outside_and_inside"][0][a] for a in ("X-1", "X1")], axis=0
    )
    hidden = np.array(trial["outside_and_inside"][0]["X1"])
    assert abs(hidden[2] - shifted[2]) < 1e-13
    assert abs(((hidden @ hidden) - (shifted @ shifted)) / 4 - 1 / 1024) < 1e-13
    # Use the first three fair primary endpoints and three private fair turns.
    codes = [(0,) * 7, *[(1, *a) for a in product([0, 1], repeat=6)]]
    for code in codes:
        heard = report.send(code)
        assert heard[::2] == code and heard[1::2] == (0,) * 7
    return {
        "manifest": check["manifest"],
        "extract": archive["extract"],
        "off_axis_missed_T_at_half": 1 / 1024,
        "receiver": report.R + sky.s.SHORT,
        "ready_probability": float(np.prod([a[-1] for a in before])),
        "transcripts": len(codes),
        "length": len(heard),
        "pair_transcripts": len(
            {
                report.send(c)
                for c in [(0,) * 5, *[(1, *a) for a in product([0, 1], repeat=4)]]
            }
        ),
    }


def flag(q, r):
    return A + q * r * r / 2


def slide(q, r):
    v = (1 - r * r) * (1 + 7 * r * r) / 36
    w = (1 - r * r) * r * r / 9
    return v, w, q * q * v


def exhaustive_signs(r):
    p = (1 + r) / 2
    gains = [F(0)] * 4
    for x in product((False, True), repeat=6):
        wt = p ** sum(x) * (1 - p) ** (6 - sum(x))
        h = [E if x[j] == x[j + 1] == x[j + 2] else M for j in range(4)]
        gains[0] += wt * h[0]
        for lag in (1, 2, 3):
            gains[lag] += wt * h[0] * h[lag]
    v, w, _ = slide(F(1), r)
    assert gains[0] == flag(F(1), r)
    assert [g - gains[0] ** 2 for g in gains[1:]] == [v, w, 0]


def entropy_control():
    # Whole-primary lag one, at the fair centre along the constant volume tangent.
    with ctx.workprec(128):
        q = arb(1) / 2
        r = arb(3) / 4
        c = (1 - r * r).sqrt()
        dy = 3 * (r.asin() - r * c) * c / (2 * q * r)
        v, w, k = slide(q, r)
        dk = -2 * k / q + q * q * (6 - 14 * r * r) * dy / 36
        a, b = 1 + 4 * k, 1 - 4 * k
        info = (a * a.log() + b * b.log()) / 2
        slope = 2 * dk * (a / b).log()
        assert info > arb(".0018") and -slope / 2 > arb(".00866")
        return {
            "AC_lags": [float(v), float(w)],
            "primary_lag_one": float(k),
            "pair_information_nats": float(info),
            "pair_information_derivative": float(slope),
            "two_round_residual_per_primary": float(-slope / 2),
        }


def block_cost(q, n):
    # Deficit 3 * activated blocks - accepted signs on the first 3 n primaries.
    # Exact one-block distribution. Extra arrivals occur with probability q.
    step = {}
    for selector, toss in ((0, 0), (1, 0), (1, 1)):
        p = (1 - q) if not selector else (q * F(2, 3) if toss else q / 3)
        for k, freq in [(0, (1 - q) ** 2), (1, 2 * q * (1 - q)), (2, q * q)]:
            x = 3 * toss - selector - k
            step[x] = step.get(x, 0) + p * freq
    law = {0: F(1)}
    for _ in range(n):
        new = {}
        for i, s in law.items():
            for j, p in step.items():
                new[i + j] = new.get(i + j, 0) + s * p
        law = new
    assert sum(law.values()) == 1 and sum(i * p for i, p in law.items()) == -n * q
    return sum(p for i, p in law.items() if i > 0), sum(
        i * p for i, p in law.items() if i > 0
    ) / q


def decode(admitted, signs, j, k):
    """No q, axis or r here. Raise on an insufficient reserve instead of reusing signs."""
    active = admitted[::3]
    need = active & (j >= 37) & (j < 165)
    count = int(need.sum()) * 3
    if len(signs) < count:
        raise ValueError("reserve exhausted")
    triple = signs[:count].reshape(-1, 3)
    out = np.where(active, j < 37, k < 23)
    out[need] = (triple[:, 0] == triple[:, 1]) & (triple[:, 0] == triple[:, 2])
    return out


def sample(q, r, rng):
    # Draws from the specified prepared law. Arm/coordinate settings enter only here.
    adm = rng.random(3 * N) < q
    j = rng.integers(192, size=N)
    k = rng.integers(64, size=N)
    need = 3 * int(np.sum(adm[::3] & (j >= 37) & (j < 165)))
    deficit = max(0, need - int(adm.sum()))
    extra = 0 if not deficit else deficit + int(rng.negative_binomial(deficit, q))
    signs = rng.random(int(adm.sum()) + deficit) < (1 + r) / 2
    out = decode(adm, signs, j, k)
    # Independent primary endpoints and the fresh auxiliary answers.
    letter = rng.integers(64, size=N)
    reports = np.where(out, 0, 1 + letter)
    bins = np.bincount(reports, minlength=65)
    pairs = np.bincount((out[::2] * 2 + out[1::2]).astype(int), minlength=4)
    h = float(flag(q, r))
    dist = np.r_[h, np.full(64, (1 - h) / 64)]
    assert np.max(abs(bins / N - dist)) < 0.01
    assert (
        np.max(
            abs(
                pairs / (N / 2)
                - np.array([(1 - h) ** 2, h * (1 - h), h * (1 - h), h * h])
            )
        )
        < 0.01
    )
    return {
        "q": q,
        "signed_mean": r,
        "T": h,
        "supply": int(adm.sum()),
        "used": need,
        "extra": extra,
        "receiver_counts": bins.tolist(),
        "pair_counts": pairs.tolist(),
    }


def pair_decode(admitted, signs, j, k):
    active = admitted[::2]
    out = np.where(active, j < 37, k < 23)
    i = 0
    for index in np.flatnonzero(active & (j >= 37) & (j < 165)):
        if i + 2 > len(signs):
            raise ValueError("reserve exhausted")
        first, second = signs[i : i + 2]
        i += 2
        if first != second:
            out[index] = False
        else:
            if i >= len(signs):
                raise ValueError("reserve exhausted")
            out[index] = bool(signs[i] == first)
            i += 1
    return out, i


def pair_sample(q, r, rng):
    adm = rng.random(2 * N) < q
    j = rng.integers(192, size=N)
    k = rng.integers(64, size=N)
    # Virtual iid accepted list. Charge only its consumed prefix or all supplied signs if larger.
    signs = rng.random(3 * N) < (1 + r) / 2
    out, need = pair_decode(adm, signs, j, k)
    deficit = max(0, need - int(adm.sum()))
    extra = 0 if not deficit else deficit + int(rng.negative_binomial(deficit, q))
    letter = rng.integers(16, size=N)
    bins = np.bincount(np.where(out, 0, 1 + letter), minlength=17)
    h = float(flag(q, r))
    assert abs(bins[0] / N - h) < 0.01
    assert np.max(abs(bins[1:] / N - (1 - h) / 16)) < 0.01
    return {
        "q": q,
        "signed_mean": r,
        "T": h,
        "supply": int(adm.sum()),
        "used": need,
        "extra": extra,
        "receiver_counts": bins.tolist(),
    }


def pair_bound():
    z = F(101, 100)
    w = (1 + F(15, 16) ** 2) / 2
    factor = F(4, 3) / z + F(2, 3) * z * (1 - w + w * z) - 2
    assert factor < 0
    prob = exp(float(factor) * 2**20 / 4)
    return {
        "blocks": 2**20,
        "factor": str(factor),
        "shortage": prob,
        "expected_extra": 400 * prob,
    }


def run():
    registered = register()
    for i in range(-16, 17):
        exhaustive_signs(F(i, 16))
    rng = np.random.default_rng(SEED)
    banks = [
        sample(q, r, rng)
        for q, r in [(0.5, 0.75), (0.5, 0.875), (0.25, 0.6875), (0.75, 0.9375)]
    ]
    pairs = [
        pair_sample(q, r, rng)
        for q, r in [(0.5, 0.75), (0.5, 0.875), (0.25, 0.6875), (0.75, 0.9375)]
    ]
    q = 0.25
    n = 1024
    bound = exp(-43 * q * n / 450)
    short = [tuple(map(str, block_cost(F(1, 2), m))) for m in (1, 2, 4)]
    assert block_cost(F(1, 2), 1) == (F(1, 4), F(2, 3))
    return {
        "source": registered,
        "blocks": N,
        "seed": SEED,
        "banks": banks,
        "pair_banks": pairs,
        "pair_bound": pair_bound(),
        "sliding": entropy_control(),
        "shortage_and_mean_extra_at_half_1_2_4": short,
        "reserve_1024_q_quarter": {
            "probability_below": bound,
            "expected_extra_below": 5 * bound / q,
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
