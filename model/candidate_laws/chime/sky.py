"""Clock and echo comparisons on a sealed Chime sphere. See SKY.md."""

from __future__ import annotations

from collections import deque
from math import acosh, cosh, sqrt


def _pulse(links, sender, start):
    """First copy of one fresh tag. Remember the gateway that supplied it."""
    times = [None] * len(links)
    parent = [None] * len(links)
    times[sender] = start
    waiting = deque([sender])
    while waiting:
        u = waiting.popleft()
        for v in links[u]:
            if times[v] is None:
                times[v] = times[u] + 1
                parent[v] = u
                waiting.append(v)
    if None in times:
        raise ValueError("incomplete flood")
    return times, parent


def _reply(parent, sender, tick):
    """Send a tagged reply to 0 along recorded gateways, one receipt per hop."""
    while sender != 0:
        sender = parent[sender]
        tick += 1
    return tick


def _relays(echo, via_far):
    # Selection uses no reports of travel between the candidate relays.
    longest = max(echo)
    near = longest // 4
    return [i for i, t in enumerate(echo) if t == 2 * near and via_far[i] == longest]


def measure(log):
    """Fresh probes on the same sealed contacts. All reported returns are at 0."""
    links = log["neighbors"]
    if len(links) != len(log["faces"]) or any(
        len(set(row)) != 3 or any(i not in links[j] for j in row)
        for i, row in enumerate(links)
    ):
        raise ValueError("expected a full reciprocal sphere")
    sent = [0, 7, 23]
    stamps, parents = _pulse(links, 0, sent[0])
    echo = [_reply(parents, i, t) for i, t in enumerate(stamps)]
    far = echo.index(max(echo))

    def via(i, wait=0):
        # 0 -> i -> each responding j -> 0. Channel tags distinguish all copies.
        next_times, _ = _pulse(links, i, stamps[i] + wait)
        return [_reply(parents, j, t) for j, t in enumerate(next_times)]

    via_far = via(far)
    candidates = _relays(echo, via_far)
    if len(candidates) < 2:
        raise ValueError("no two equal-range relays on this path")
    first = candidates[0]
    via_first = via(first)
    delayed = via(first, wait=1)
    # Independent tagged transmissions. Compare intervals only.
    receivers = [first, far]
    tags = [stamps] + [_pulse(links, 0, tick)[0] for tick in sent[1:]]
    return {
        "centre": 0,
        "source_sha256": log["records_sha256"],
        "journal_arrivals": log["flood"]["observer_0_arrivals"],
        "sent": sent,
        "receipts": [
            {"relay": i, "received": [t[i] - stamps[i] for t in tags]}
            for i in receivers
        ],
        "echo": echo,
        "far": far,
        "via_far": via_far,
        "first": first,
        "via_first": via_first,
        "via_first_wait_one": delayed,
    }


def _tolerance(a, b, length, cross):
    """Lower bound on uniform optical-distance error from comparison triangles."""
    t = a / length
    lo, hi = 0.0, cross
    for _ in range(60):
        err = (lo + hi) / 2
        radius2 = (
            (1 - t) * (a + err) ** 2
            + t * (b + err) ** 2
            - t * (1 - t) * max(0, length - err) ** 2
        )
        if cross - err > 2 * sqrt(max(0, radius2)):
            lo = err
        else:
            hi = err
    return lo


def decode(raw):
    """Read only event tags, observer labels and counted intervals."""
    echo = raw["echo"]
    far = raw["far"]
    diameter = echo[far] / 2
    first = raw["first"]
    candidates = _relays(echo, raw["via_far"])
    if first != candidates[0] or echo[far] != max(echo):
        raise ValueError("relay selection disagrees with training records")
    a = echo[first] / 2
    b = diameter - a
    returns = raw["via_first"]
    # Predict ALL selected returns before comparing, including the self control.
    residuals = [returns[i] - 2 * a for i in candidates]
    largest = max(residuals)
    witness = candidates[residuals.index(largest)]
    calibration, held = raw["receipts"]
    if (calibration["relay"], held["relay"]) != (first, far):
        raise ValueError("clock and echo relays disagree")
    sent = raw["sent"]

    def relative_rate(row):
        x, y, z = row["received"]
        if (z - x) * (sent[1] - sent[0]) != (y - x) * (sent[2] - sent[0]):
            raise ValueError("third tag rejects constant relative rate")
        return (y - x) / (sent[1] - sent[0])

    q = relative_rate(calibration)
    q_far = relative_rate(held)
    # Units of central clock ticks for R/c. q = sech(a c/R).
    inverse_radius = acosh(1 / q) / a
    return {
        "origin_count": len(echo),
        "echo_matches_journal": (
            sorted((i, t * 2) for i, t, _ in raw["journal_arrivals"])
            == list(enumerate(echo))
        ),
        "clock_test": {
            "training_relay": first,
            "training_rate": q,
            "inverse_radius": inverse_radius,
            "held_relay": far,
            "held_rate": q_far,
            "held_range": diameter,
            "predicted_held_rate": 1 / cosh(diameter * inverse_radius),
            "finite_static_radius": inverse_radius > 0,
        },
        "cross_echo_test": {
            "relays": candidates,
            "central_range": a,
            "remaining_range": b,
            "predicted_return": 2 * a,
            "observed_returns": [returns[i] for i in candidates],
            "failures": sum(r != 0 for r in residuals),
            "largest_excess": largest,
            "largest_excess_relay": witness,
            "optical_error_floor": _tolerance(a, b, diameter, largest),
            "self_return": returns[first],
            "all_waits_resolved": all(
                d == t + 1
                for t, d in zip(returns, raw["via_first_wait_one"], strict=True)
            ),
        },
        "scope": "Only the identification of post-seal tag traffic with direct light "
        "between static sites. Independent physical clocks and rulers remain open.",
    }


def audit(log):
    raw = measure(log)
    return {"raw": raw, "analysis": decode(raw)}
