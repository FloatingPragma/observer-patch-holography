"""Verify a proposed phase/wait calibration against complete pilot and science books."""

from fractions import Fraction as Q
from runpy import run_path
from pathlib import Path
import sys


def check(guide, row, table, gain=Q(1, 200)):
    key, sequence, pred, receivers, legs = row
    waits, phases = table
    pins = {}
    earliest = latest = Q(0)
    for j, (issue, receipt, (near, far)) in enumerate(legs):
        pins[issue] = earliest, latest
        earliest += gain * near
        latest += gain * far
        pins[receipt] = earliest, latest
        if j + 1 < len(legs):
            u, entry = receipt
            next_issue, target, _ = legs[j + 1]
            assert next_issue[0] == u and entry < next_issue[1]
            doors = guide["RELAY"]["P"]["peers"](u)
            count = sum(entry < i < next_issue[1] for i in receivers[u])
            w = waits[doors.index(issue[0]), doors.index(target[0]), count]
            assert w > 0
            earliest += w
            latest += w
    pilots = set()
    path = set(receivers)
    for u, marks in receivers.items():
        (payer,) = set(guide["RELAY"]["P"]["peers"](u)) - path
        for n, i in enumerate(marks, 1):
            e = u, i
            date = n + phases[u, payer]
            pilots.add(e)
            pins[e] = date, date

    # An additive origin applies to the science trip. Pilot dates use one
    # arbitrary epoch per preparation. Keep outer and inner bounds on that origin.
    lower = []
    upper = []
    frontier = {}
    for e in sequence:
        prior = set().union(*(frontier[p] for p in pred[e]))
        if e not in pins:
            frontier[e] = prior
            continue
        for p in prior:
            lower_gap = pins[p][0] - pins[e][1]
            upper_gap = pins[p][1] - pins[e][0]
            if p in pilots and e not in pilots:
                lower.append((lower_gap, upper_gap))
            elif p not in pilots and e in pilots:
                upper.append((-upper_gap, -lower_gap))
            else:
                if lower_gap >= 0:
                    return "excluded", (p, e)
                assert upper_gap < 0, (key, p, e, "rounding unresolved")
        frontier[e] = {e}

    if max(a for a, _ in lower) >= min(b for _, b in upper):
        return "excluded", None
    a = max(b for _, b in lower)
    b = min(a for a, _ in upper)
    assert a < b, (key, a, b, "rounding unresolved")
    origin = (a + b) / 2
    dated = {
        e: span if e in pilots else (span[0] + origin, span[1] + origin)
        for e, span in pins.items()
    }
    guide["verify_order"](sequence, pred, dated)
    return "fits", (a, b)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    forecast = run_path(str(Path(__file__).with_name("forecast.py")))
    guide = run_path(
        str(
            Path(sys.argv[1])
            if len(sys.argv) > 1
            else Path(__file__).resolve().parents[1] / "guide.py"
        )
    )
    base = Path(__file__).with_name("tables")
    rows = list(guide["archive"]())
    decisions = {"fits": [], "excluded": []}
    for row in rows:
        key = row[0]
        sense, branch, _, exit = key.split("/")
        train = forecast["table"](base / "all.json")
        assert check(guide, row, train)[0] == "fits"
        held = forecast["table"](base / f"{sense}_{branch}_{exit}.json")
        answer, _ = check(guide, row, held)
        print(key, "joint fits", "held", answer)
        decisions[answer].append(key)
    print(decisions)

    assert len(decisions["fits"]) == 4 and len(decisions["excluded"]) == 12
