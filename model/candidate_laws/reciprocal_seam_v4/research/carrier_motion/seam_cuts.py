"""Recover two frames from local before/after decisions on scalar pulses.

Only receiver time labels and causal brackets enter the geometric inverse.
Neither the amplitudes nor a drawing of the emitting surface enter it.
"""

import json
from fractions import Fraction as Q

from . import seam_ranges as ranges
from .registration import HERE, digest

INPUT = HERE / "seam_cuts_source.json"
H = Q(1, 8)
LIMIT = 2000
HELD = {"XY": Q(105, 16), "YX": Q(53, 8), "XYflip": Q(105, 16)}


def brackets(records):
    cuts = {}
    for key, row in records.items():
        if key in HELD:
            continue
        k, (left, peak, right), steps = row
        if peak - max(left, right) <= LIMIT:
            raise ValueError("Initial bracket")
        lo, hi = (k - Q(1, 2)) * H, (k + Q(1, 2)) * H
        pending = False
        for t, x, y in steps:
            t = Q(t)
            if t != ((2 * lo + hi) / 3 if pending else (lo + hi) / 2):
                raise ValueError("Unexpected mark")
            pending = abs(x - y) <= LIMIT
            if not pending:
                if y > x:
                    lo = t
                else:
                    hi = t
        if hi - lo > Q(1, 32768) or pending:
            raise ValueError("Unresolved")
        cuts[key] = [str(lo), str(hi)]
    return cuts


def time(cuts, key):
    lo, hi = map(Q, cuts[key])
    if not 0 < lo < hi:
        raise ValueError("Invalid order")
    return ranges.Box(lo, hi)


def predict(cuts, home):
    p = ranges.fit(cuts, home, read=time)
    clocks = p["clock"]
    leads = clocks["Y"] - clocks["X"]
    if p["volume6"].lo <= 0:
        raise ValueError("A plane remains")
    # Predict which of two chain relations selects the relative side,
    # leaving both choices live until the reserved comparisons are opened.
    tests = {}
    for key, t in HELD.items():
        d = leads if key != "YX" else ranges.ZERO - leads
        near, far = [v + d for v in p["choices"]]
        margin = min(t - near.hi, far.lo - t)
        if margin <= 0:
            raise ValueError("Threshold cannot resolve the sign")
        tests[key] = {
            "receiver_mark": str(t),
            "same_side": near.export(),
            "opposite": far.export(),
            "margin": float(margin),
        }
    return {
        "clock_leads": {i: q.export() for i, q in clocks.items()},
        "before_reflection": {
            i: [v.export() for v in ps] for i, ps in p["points"].items()
        },
        "six_volume": p["volume6"].export(),
        "choices": [v.export() for v in p["choices"]],
        "reserved": tests,
    }


def open_orders(raw):
    answers = {}
    for key in HELD:
        x, y = raw[key]
        if abs(x - y) <= LIMIT:
            raise ValueError("Inconclusive")
        answers[key] = "later" if x < y else "earlier"
    if answers["XY"] != answers["YX"] or answers["XY"] == answers["XYflip"]:
        raise ValueError("Reciprocal or reflection control failed")
    return answers


def make():
    raw = json.loads(INPUT.read_bytes())
    cuts = brackets(raw)
    frames = {k: predict(cuts, k) for k in ranges.TREES}
    held = open_orders(raw)
    return {
        "domain": "Stationary calibrated response on the limiting scalar. Receiver brackets refer to effective pulse centres.",
        "input_sha256": digest(INPUT),
        "order_intervals": cuts,
        "marks_checked": sum(
            2 + len(row[2]) for k, row in raw.items() if k not in HELD
        ),
        "decided": sum(
            2 + sum(abs(x - y) > LIMIT for t, x, y in row[2])
            for k, row in raw.items()
            if k not in HELD
        ),
        "frames": frames,
        "held": held,
        "relative_side": "opposite" if held["XY"] == "later" else "same",
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
