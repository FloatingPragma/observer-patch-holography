"""Positive differential delays between D receipts, timed independently."""

import json
from hashlib import sha256
from math import atanh, log, sqrt

import numpy as np

from ..skyflight import shared
from . import frame as f

SEED = 202612171249
N = 2**17
V = sqrt(0.5)
B = (1 - V) ** 2 / (2 * V)
CASES = (
    ("dark", -1, "off"),
    ("quarter", 1, "minus"),
    ("low", 0, "minus"),
    ("high", 0, "plus"),
)


def relay():
    # After the shutter read, return the stock to A. In the AC controller
    # write continue on A or finish on C. DB sees every forwarded verdict.
    route = f.s.product(f.s.ROUTE)
    inverse = f.s.product(tuple(j for i in reversed(f.s.ROUTE) for j in (i,) * 3))
    assert abs(abs(inverse[2, 0]) - 1) < 1e-12
    for pos in (2, 4, 5):
        recover = f.s.product(tuple(j for j in range(pos - 1, 1, -1) for _ in range(2)))
        for end in (0, 1):
            deliver = route @ f.s.product((2, 2) * end) @ recover[:, pos]
            assert abs(abs(deliver[end]) - 1) < 1e-12
            home = f.s.product((0, 0) * end) @ deliver
            assert abs(abs(home[0]) - 1) < 1e-12
    for j in (0, 2):
        assert abs(abs(f.s.product((j,))[j, j : j + 2]) ** 2 - 0.5).max() < 1e-12
    return {
        "open": "D",
        "continue": "D",
        "stop": "B",
        "recoverable_positions": [2, 4, 5],
    }


def link(index, side, source):
    # The positive Z launch survives every successful operation at A.
    # The reverse comparison uses the registered inverse pulse.
    if index < 0:
        word = (2, 2, 3, 3, 2, 2)
        measured = 0.0
        eps = 0.0
    else:
        branch = f.WORDS[index][int(side == "minus")]
        word = (2, 2) + tuple(3 + int(k) for k in branch) + (2, 2)
        counts = source["banks"][index]["survey"][side]["bright_counts"][0][2]
        n = sum(counts[:4])
        measured = (counts[0] - counts[1] + counts[2] - counts[3]) / n
        eps = sqrt(2 * log(2 * 3 / 0.001) / n)
    rev = tuple(j for i in reversed(word) for j in (i,) * 3)
    states = [f.s.product(w)[:, 2] for w in (word, rev)]
    rates = [float(abs(v[2]) ** 2) for v in states]
    assert abs(rates[0] - rates[1]) < 1e-12
    for v in states:
        assert abs(v[[0, 1, 3]]).max() < 1e-12
    if index < 0:
        assert max(rates) < 1e-25
        rates = [0.0, 0.0]
    return rates, measured, eps


def service(rng, rates, rule):
    # Trigger reception, first test, then always complete both comparisons
    # in a pair, including when the first has lost. No tests for a clock tick.
    first = rng.random(N) < rates[0]
    live = np.flatnonzero(first)
    legs = np.ones(N, dtype=int)
    rank = rng.bit_generator.random_raw(N)
    leg_pass = int(first.sum())
    tied = 0
    while len(live):
        legs[live] += 2
        hits = rng.random((len(live), 2)) < rates
        leg_pass += int(hits.sum())
        if rule == "absorbing":
            break
        rival = (
            rank[live] if rule == "fixed" else rng.bit_generator.random_raw(len(live))
        )
        fresh = rng.bit_generator.random_raw((len(live), 2))
        tied += int((fresh == rival[:, None]).sum())
        live = live[np.all(hits & (fresh < rival[:, None]), axis=1)]
    assert tied == 0
    return legs, leg_pass


def dates(rng, legs):
    # Independent central DB turns after each reply. One clock across all
    # trials in this bank. Re-index the actual tick dates only at stop flags.
    n = int(legs.sum())
    fresh = abs(f.s.product((0,))[0, 0]) ** 2
    assert abs(fresh - 0.5) < 1e-12
    z = rng.random(2 * n) < fresh
    t = rng.random(2 * n) < fresh
    clock = shared.dates(z, t)
    dates = np.r_[0, clock[2 * legs.cumsum() - 1]]
    cut = (legs.cumsum() - legs) + 1 + 2 * (legs > 1)
    early = clock[2 * cut - 1] - dates[:-1]
    assert min(early) >= 0 and min(np.diff(dates) - early) >= 0
    return np.diff(dates), early


def prediction(p, rule, size=N):
    if rule == "fixed":
        mean, second = atanh(p), p / (1 - p * p)
    else:
        y = p * p / 3 if rule == "redraw" else 0.0
        mean, second = p / (1 - y), p * (1 + y) / (1 - y) ** 2
    expected = 1 + 2 * mean
    spread = 2 * sqrt(max(0.0, second - mean**2) / size)
    renewal = sqrt((V * size * expected + B) * (1 - V) / V) / (size * V)
    return expected, sqrt(spread**2 + renewal**2) + B / (size * V)


def trial(rng, source, case, rule):
    label, index, side = case
    rates, r, eps = link(index, side, source)
    legs, hits = service(rng, rates, rule)
    ticks, early = dates(rng, legs)
    stop = legs > 1
    baseline = 1 + 2 * stop.astype(int)
    excess = legs - baseline
    assert min(excess) >= 0

    expected, error = prediction(rates[0], rule)
    wait = float(ticks.mean() / V)
    half = sqrt(6 / 0.008) * error
    assert abs(wait - expected) < half
    return {
        "setting": label,
        "rule": rule,
        "leg_survival": rates,
        "measured_r": r,
        "radial_error": eps,
        "replies": int(legs.sum()),
        "passed": hits,
        "coupled_flat_replies": int(baseline.sum()),
        "additional_replies": int(excess.sum()),
        "survival_orders": [int((legs >= 1 + 2 * i).sum()) for i in (1, 2, 3)],
        "ticks": int(ticks.sum()),
        "ticks_through_first_pair": int(early.sum()),
        "extra_ticks": int((ticks - early).sum()),
        "zero_tick_intervals": int((ticks == 0).sum()),
        "first_pairs": list(zip(legs[:12].tolist(), ticks[:12].tolist(), strict=True)),
        "mean_interval": wait,
        "predicted": expected,
        "rms_bound": error,
        "half_width": half,
    }


def run():
    path = f.HERE / "result.json"
    source = json.loads(path.read_bytes())
    current = f.s.registration()
    assert source["manifest"] == current["manifest"]
    assert source["extract"] == current["extract"]
    rng = np.random.default_rng(SEED)
    records = [trial(rng, source, case, "fixed") for case in CASES]
    records.extend(
        trial(rng, source, CASES[-1], rule) for rule in ("redraw", "absorbing")
    )
    start, cal, _, high = records[:4]
    base = start["mean_interval"]
    slope_hi = (
        cal["mean_interval"] - base + cal["half_width"] + start["half_width"]
    ) / (cal["measured_r"] - cal["radial_error"])
    slope_lo = (
        high["mean_interval"] - base - high["half_width"] - start["half_width"]
    ) / (high["measured_r"] + high["radial_error"])
    assert slope_lo > slope_hi
    for item in records[2:]:
        x = item["measured_r"]
        item["flat_forecast"] = (
            base + (cal["mean_interval"] - base) * x / cal["measured_r"]
        )
        item["static_forecast"] = base + (cal["mean_interval"] - base) * atanh(
            x
        ) / atanh(cal["measured_r"])
    return {
        "manifest": source["manifest"],
        "extract": source["extract"],
        "homes": source["homes"],
        "relay": relay(),
        "angular_sha256": sha256(path.read_bytes()).hexdigest(),
        "seed": SEED,
        "trials": N,
        "flat_slope_ceiling": slope_hi,
        "flat_slope_floor": slope_lo,
        "records": records,
    }


if __name__ == "__main__":
    (f.HERE / "delay.json").write_text(json.dumps(run(), indent=2) + "\n")
