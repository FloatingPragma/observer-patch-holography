"""Matched openings. The search receives only first-window detector intervals."""

from hashlib import sha256
import json
import math
from pathlib import Path
from unittest.mock import patch

import numpy as np

from ..unison import observer
from . import candidate, probe, receive, test_roll

SEED = 25501
EPS = 1 / 32
LOW, HIGH = -1 / 16, -1 / 64
CASES = {"rise": -3 / 4, "null": -5 * math.sqrt(369) / 128, "positive": -49 / 64}
OUTPUT = Path(__file__).with_suffix(".json")


def opening(p, beta):
    q = 5 / 4
    if beta is None:
        return q + EPS * p, p + EPS * ((3 * q**5 - q) / 4 - q / 2)
    return (1 + beta / 2) * q, (1 + 1.5 * beta) * p


def acquire(p, beta, stream):
    start = opening(p, beta)
    with patch.dict(candidate.STARTS, {"selection": start}):
        log, tape, book = candidate.simulate(SEED, 0, "selection", stream)
    info, data, _, home = observer.delivered(log, tape, book, 0, corner_bundle=True)
    relay = observer.delivered(log, tape, book, 15, corner_bundle=True)[-1]
    if home["active_sha256"] != relay["active_sha256"]:
        raise ValueError("different active commitments")
    surface, du, active, counts, wave = receive.laboratory(info, data["lab"])
    if len(active) != 37 or not active.all():
        raise ValueError("missing service window")
    shared = sha256(
        b"".join(data[k].tobytes() for k in ("lo", "hi", "rate", "close"))
    ).hexdigest()
    return dict(beta=beta, stream=stream, home=home, relay=relay, field=shared), (
        surface,
        du,
        counts,
        wave,
    )


def measure(source, end):
    surface, du, counts, wave = source
    m2, err, *_ = probe._analyse(surface, wave[:end])
    # Upper bound on the integration error per optical interval is checked
    # independently on each trial after the bracket is frozen.
    width = 1e-9 / du + 1e-12
    low = m2[-3:, 0] - err[-3:, 0]
    high = m2[-3:, 0] + err[-3:, 0]
    if np.any(low <= 0) or np.any(abs(m2[-3:, 1]) > err[-3:, 1]):
        raise ValueError("unresolved mass or failed massless control")
    return dict(
        mass=[float(np.sqrt(low).mean() - width), float(np.sqrt(high).mean() + width)],
        pooled=counts[end - 3 : end].sum(axis=(0, 1)).tolist(),
    )


def calibrate(read):
    """Tune a dyadic knob on the first three wave measurements only."""
    a0, a1 = read(None)
    cache = {}

    def evaluate(x):
        x = round(x * (1 << 30)) / (1 << 30)
        if x not in cache:
            u, v = read(x)
            cache[x] = (u - a1, v - a0)
        return x

    left, right = evaluate(LOW), evaluate(HIGH)
    if cache[left][1] >= 0 or cache[right][0] <= 0:
        raise ValueError("first window not bracketed")
    for _ in range(5):
        yl, yr = np.mean(cache[left]), np.mean(cache[right])
        mid = evaluate(float((left * yr - right * yl) / (yr - yl)))
        u, v = cache[mid]
        if u <= 0 <= v:
            pad = 1.5 * (v - u) * (right - left) / (yr - yl)
            for direction in (-1, 1):
                for i in range(6):
                    x = evaluate(min(HIGH, max(LOW, mid + direction * pad * 2**i)))
                    if cache[x][1] < 0 or cache[x][0] > 0:
                        break
            break
        if v < 0:
            left = mid
        else:
            right = mid
        if right - left < 1e-7:
            break
    left = max(x for x, y in cache.items() if y[1] < 0)
    right = min(x for x, y in cache.items() if y[0] > 0)
    if not LOW < left < right < HIGH:
        raise ValueError("missing outer controls")
    return left, right


def held_interval(held, left, right):
    """Enclose B at every first-window match by convexity in the opening knob."""
    l0, l1 = held[left]
    r0, r1 = held[right]
    # Exterior secants bound slopes from the left and right.
    lower_left = l0 + min(0, (l0 - held[LOW][1]) / (left - LOW)) * (right - left)
    lower_right = r0 - max(0, (held[HIGH][1] - r0) / (HIGH - right)) * (right - left)
    below = max(lower_left, lower_right)
    above = max(l1, r1)
    if below > above or lower_left > r1 or lower_right > l1:
        raise ValueError("convexity incompatible with data")
    return [held[None][0] - above - 1e-12, held[None][1] - below + 1e-12]


def run_case(p, offset):
    trials = {}

    def first(beta):
        row, source = acquire(p, beta, offset + len(trials))
        row["first"] = measure(source, 3)
        trials[beta] = (row, source)
        return row["first"]["mass"]

    left, right = calibrate(first)
    # No held window is decoded before this point.
    held = {}
    max_error = 0
    for beta, (row, source) in trials.items():
        row["held"] = measure(source, 37)
        held[beta] = row["held"]["mass"]
        n, _, errors = test_roll.certificate(3, *opening(p, beta))
        if n < 37 or errors["interval"] * 10**9 >= test_roll.B:
            raise ValueError("integration error allowance exceeded")
        max_error = max(max_error, errors["interval"] / test_roll.B)
    return dict(
        p=p,
        bracket=[left, right],
        gap=held_interval(held, left, right),
        max_integral_error=max_error,
        trials=[r for r, _ in trials.values()],
    )


def run():
    results = {
        name: run_case(p, 200 + 100 * i) for i, (name, p) in enumerate(CASES.items())
    }
    if len({r["field"] for c in results.values() for r in c["trials"]}) != 1:
        raise ValueError("changed Arc field")
    return dict(seed=SEED, epsilon=EPS, cases=results)


if __name__ == "__main__":
    OUTPUT.write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n")
