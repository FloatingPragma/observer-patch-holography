"""Infer a field interval from two reciprocal readings, then unseal clocks.

The decoder receives no areas, signed incidences, schedule, pulse strength,
action unit, passive phase price or correspondence between the two series.
"""

import json
from itertools import pairwise, permutations
from math import atanh, exp

import numpy as np

from . import clock_triangle as ct
from . import seam_return as prior
from . import seam_ruler as base
from .contrast_bounds import Bounds
from .registration import HERE, digest

INPUT = HERE / "seam_clock_signs.json"
ERR = base.ERR
ANGLE = 9e-7
TWO = ct.multiple(2)


def overlaps(a, b):
    return a.lo <= b.hi and b.lo <= a.hi


def intersects(boxes):
    lo = max(x.lo for x in boxes)
    hi = min(x.hi for x in boxes)
    if lo > hi:
        raise ValueError("No common price")
    return Bounds(lo, hi)


def misses(x):
    return float(max(0, x.lo, -x.hi))


def rows(tours, leg):
    a, b = leg

    def part(t):
        edges = set(pairwise(t + t[:1]))
        return int((b, a) in edges) - int((a, b) in edges)

    return np.array([part(t) for t in tours])


def old_signs(u, series, held=False):
    y = np.zeros((len(series), len(u)))
    for j, s in enumerate(series):
        for k in range(len(u)):
            if u[k] or k in (0, 6) or (held and k in (7, 8)):
                y[j, k] = prior.signed([s["blank"], *s["circuits"][k]])
    candidates = []
    for i, z in enumerate(y):
        gain = z @ u / 2
        if (
            gain > 0.105
            and np.max(abs(z[[0, 6]])) < ANGLE
            and np.max(abs(z[u != 0] - u[u != 0] * gain)) < 2 * ANGLE
        ):
            candidates.append((i, gain))
    if len(candidates) != 1:
        raise ValueError("Unit lap")
    j, gain = candidates[0]
    if np.max(abs(y)) > 1.1 * gain:
        raise ValueError("Sign range")
    return j, y / gain


def reverse(tours, u, receiver, held=False):
    ign = receiver["strength"]
    t = prior.signed(ign["counts"]) * u[ign["pilot"]]
    if t <= ANGLE:
        raise ValueError("No calibrated pulse")
    gains = {}
    columns = [0, 6, 7, 8] if held else [0, 6]
    for entry in receiver["calibration"]:
        edge = tuple(entry["edge"])
        v = rows(tours, edge)
        if not v[columns].any():
            continue
        a = prior.signed(entry["counts"]) * v[entry["pilot"]]
        if a <= 0.105 or edge in gains or edge[::-1] in gains:
            raise ValueError("Contact calibration")
        gains[edge] = a
    replies = []
    for shot in receiver["series"]:
        terms = {}
        for tap in shot["taps"]:
            edge = tuple(tap["edge"])
            if not rows(tours, edge)[columns].any():
                continue
            x = prior.signed(tap["reading"]) / gains[edge]
            if abs(x) > 1.1 or edge in terms:
                raise ValueError("Contact range")
            terms[edge] = x
        if set(terms) != set(gains):
            raise ValueError("Incomplete contacts")
        v = np.array([rows(tours, e) for e in terms])
        if not np.all(abs(v[:, columns]).sum(axis=0) == 6):
            raise ValueError("Open tour")
        r = v.T @ np.array(list(terms.values()))
        replies.append(r)
    return ct.cover(t, ANGLE), np.array(replies)


def rbox(x):
    return ct.cover(x, 6 * ERR)


def dy(x):
    return ct.cover(x, 2 * ERR)


def identify(y, R, t):
    # Tour 0 gives a candidate positive price for each ordered pair.
    # Only tour 6 tests the resulting price before unsealing.
    edges = []
    margin = []
    for a, b in permutations(range(len(y)), 2):
        d = y[a] - y[b]
        s = ct.multiple(1 if R[0] > 0 else -1)
        if (rbox(R[0]) * s).lo <= 0:
            raise ValueError("Unresolved pulse")
        p = t * (dy(d[0]) * s) / (TWO * rbox(R[0]) * s)
        if p.hi <= 0:
            continue
        if p.lo <= 0:
            raise ValueError("Unresolved price")
        residual = dy(d[6]) - TWO * p * rbox(R[6]) / t
        if misses(residual):
            margin.append(misses(residual))
        else:
            edges.append((a, b, p))
    if len(edges) != 1 or not margin:
        raise ValueError("Ambiguous predecessor")
    return *edges[0], min(margin)


def match(first, y, r, t):
    """No clock or reference mixture is available in this inversion."""
    links = {}
    zeros = []
    for index, response in enumerate(r):
        if max(abs(response[[0, 6]])) <= 6 * ERR:
            zeros.append(index)
            continue
        a, b, p, gap = identify(y, response, t)
        if a in links:
            raise ValueError("Two successors")
        links[a] = (index, b, p, gap)
    if len(zeros) != 1 or len(links) != 3:
        raise ValueError("Incomplete comparison")
    original = [first]
    fresh = zeros
    prices = []
    gaps = []
    while links:
        if original[-1] not in links:
            raise ValueError("Disconnected chain")
        i, b, p, gap = links.pop(original[-1])
        if b in original:
            raise ValueError("Duplicate mark")
        fresh.append(i)
        original.append(b)
        prices.append(p)
        gaps.append(gap)
    return original, fresh, prices, min(gaps)


def phases(series, order, key):
    marks = [series[i][key] for i in order]
    return [ct.difference(b, a) for a, b in pairwise(marks)]


def delayed(tours, u, panel, laps, t, price):
    # Specialize the earlier composite law to one held tour. No passive
    # readings, old stop three, or reverse readings on tour 8 enter.
    edges = {tuple(sorted(leg)) for p in tours for leg in pairwise(p + p[:1])}
    V = np.array([rows(tours, e) for e in sorted(edges)])
    K = V.T @ V
    assert all(z[8] == 0 for z in (u, K @ u, K @ K @ u))
    q = K @ u - 7 * u
    sign = int(q @ np.array(laps) // 6)
    if abs(sign) != 1 or not np.array_equal(q, sign * np.array(laps)):
        raise ValueError("Wrong composite")
    z = {}
    for rec in panel["receipts"]:
        v = rows(tours, rec["edge"])
        if not v[8]:
            continue
        gain = prior.signed(rec["start"]) * v[rec["pilot"]]
        if gain < 0.105:
            raise ValueError("Pilot gain")
        x = prior.signed(rec["next"]) / gain
        if abs(x) > 1.1:
            raise ValueError("Pilot range")
        z[tuple(sorted(rec["edge"]))] = x * sign * v[8]
    if len(z) != 6:
        raise ValueError("Missing pilot")
    early = rbox(sum(z.values()))
    forecast = early / ct.multiple(81)
    return early, forecast, ct.multiple(-1) * t * forecast / (TWO * price)


def compare(tours, homes, old, new, panel, laps):
    assert old["home"] == new["home"] and old["bridge"] == new["bridge"]
    u = rows(tours, homes)
    first, y = old_signs(u, old["series"])
    t, r = reverse(tours, u, new)
    a, b, prices, gap = match(first, y, r, t)
    price = intersects(prices)
    assert panel["home"] == old["home"]
    early, lap, kick = delayed(tours, u, panel, laps, t, price)
    # Only now open both passive records, with independent origins.
    left = phases(old["series"], a, "clock")
    right = phases(new["series"], b, "clock")
    changed = phases(new["series"], b, "changed")
    extra = ct.difference(panel["clock"][1], panel["clock"][0])
    pairs = [x / price for x in [*left, *right, extra]]
    if not all(0.99 < x.lo <= 1 <= x.hi < 1.01 for x in pairs):
        raise ValueError("Clock mismatch")
    # The reference mixture, read separately, fixes the modular scale.
    pol = 2 * old["calibration"]["rest_mixture"] / base.cm.N - 1
    log = ct.interval([2 * atanh(pol + sgn * 2 * base.jp.EPS) for sgn in [-1, 1]])
    phase = intersects([*left, *right, extra, price])
    offsets = [
        ct.difference(new["series"][j]["clock"], old["series"][i]["clock"])
        for i, j in zip(a, b, strict=True)
    ]
    shift = intersects(offsets) / price
    _, y = old_signs(u, old["series"], True)
    _, r = reverse(tours, u, new, True)
    observed = ct.cover(y[a[-1], 8], ERR)
    reverse_observed = rbox(r[b[-1], 8])
    if (
        max(abs(y[a[:-1], 8])) > ERR
        or max(abs(r[b[:-1], 8])) > 6 * ERR
        or not overlaps(lap, observed)
        or not overlaps(kick, reverse_observed)
        or not misses(lap)
        or not misses(kick)
    ):
        raise ValueError("Delayed response")
    # Reserve tour 7 and the weak, late tour 8. Use each price only
    # from the field signs on tour 0, with no passive data.
    withheld = []
    for j, p in enumerate(prices, 1):
        h = []
        for k in (7, 8):
            loss = dy(y[a[j - 1], k] - y[a[j], k])
            prediction = TWO * p * rbox(r[b[j], k]) / t
            if not overlaps(prediction, loss):
                raise ValueError("Held tour")
            h.append(
                {
                    "predicted": prediction.report(),
                    "observed": loss.report(),
                    "residual": abs(ct.centre(prediction - loss)),
                }
            )
        withheld.append(h)
    return {
        "home": old["home"],
        "contacts": len(new["calibration"]),
        "kick": t.report(),
        "old_order": a,
        "reverse_order": b,
        "wrong_pair_margin": gap,
        "field_phase_by_interval": [x.report() for x in prices],
        "field_phase": price.report(),
        "field_modular": (price / log).report(),
        "offset_in_intervals": shift.report(),
        "renewed_phase": [x.report() for x in right],
        "original_phase": [x.report() for x in left],
        "ratio": [x.report() for x in pairs],
        "changed_ratio": [(x / price).report() for x in changed],
        "joint_modular": (phase / log).report(),
        "through_third": (
            ct.difference(old["series"][a[-1]]["clock"], old["series"][a[0]]["clock"])
            / log
        ).report(),
        "held": withheld,
        "reverse_through_third": (
            ct.difference(new["series"][b[-1]]["clock"], new["series"][b[0]]["clock"])
            / log
        ).report(),
        "pilot_phase": extra.report(),
        "pilot_signed_sum": early.report(),
        "third_lap_forecast": lap.report(),
        "third_lap": observed.report(),
        "third_kick_forecast": kick.report(),
        "third_kick": reverse_observed.report(),
    }


def make():
    old = json.loads(base.INPUT.read_bytes())
    d = json.loads(INPUT.read_bytes())
    follow = json.loads(prior.INPUT.read_bytes())
    assert follow["earlier_receipt"] == d["earlier"] and follow["trials"] == d["trials"]
    assert (
        d["earlier"] == digest(base.INPUT)
        and d["manifest_sha256"] == old["manifest_sha256"]
    )
    assert d["trials"] == old["trials"] == base.cm.N
    homes = [s["home"] for s in old["receivers"]]
    out = [
        compare(
            old["tours"],
            homes[:: (-1) ** i],
            m,
            d["receivers"][i],
            follow["panels"][i],
            follow["laps"],
        )
        for i, m in enumerate(old["receivers"])
    ]
    return {
        "sha256": digest(INPUT),
        "earlier": d["earlier"],
        "pilot": digest(prior.INPUT),
        "manifest_sha256": d["manifest_sha256"],
        "registration_sha256": d["registration_sha256"],
        "trial_failure": 2 * 20000 * exp(-2 * base.cm.N * (base.jp.EPS - 1e-12) ** 2),
        "estimates": out,
        "shared_modular": intersects(
            [ct.interval(x["joint_modular"]) for x in out]
        ).report(),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2, allow_nan=False))
