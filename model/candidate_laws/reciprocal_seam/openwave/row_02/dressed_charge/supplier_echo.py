"""Exact local inputs to the delayed-return proof. No elapsed times are inferred."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import exp, sqrt
from pathlib import Path


BALANCE = Path(__file__).resolve().parent.parent / "catalogue_balance"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
SUPPLIER = "8eb608970003b10b545c3a53aa3fdf0a4059ac1a283bf253e68fb5349ff2a974"
LISTENERS = "afed3ccb4388221ee2297415a16efc51ed281226c7a4e32770984f75eb3f24eb"
DELAY = "b98fda8482f3f498b4c0bcb678c3426bea6f93a14fc947c989132052e965c75e"


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def receipt(path, digest):
    data = path.read_bytes()
    require(sha256(data).hexdigest() == digest, f"Wrong digest for {path.name}")
    return json.loads(data)


def difference(early, late):
    return tuple(F(a) - F(b) for a, b in zip(early, late, strict=True))


def local_form(previous, current):
    """Early minus late, at A toward H and B, in charge thirds."""
    return 3 * (current[1] - current[0] + previous[1] - previous[0])


def incompatible_gaps(residual, tap):
    """A trivalent corner triple has gaps x, y and either x+y or |x-y|."""
    x, y = map(abs, residual)
    return abs(tap) not in {x, y, x + y, abs(x - y)}


def visibility_bounds(q1, q2, *, kick_squared=18):
    """One-step c4 and c5 field overlap from two moments of a nonzero kick."""
    require(kick_squared > 0, "Zero field kick")
    m, s = F(q1, kick_squared), F(4*q1-q2, kick_squared)
    require(0 < m < 1 and m*m <= s < m, "Invalid spectral moments")
    a, b = (m-s)/(1-m), s/m

    def f(x):
        return sqrt(x / (1-x/4))

    low = m/b * f(b)
    high = ((1-m)*f(a) + (m-a)*f(F(1))) / (1-a)
    return exp(-high*kick_squared/216), exp(-low*kick_squared/216)


def rim_forms(chart, kicks=(3, -3)):
    """Audit the two moments using only the complete rims touched at launch."""
    links = list(zip(chart["left"], chart["right"], strict=True))
    require(links[:2] == [(0, 5), (7, 0)], "Different source orientations")
    turn = {0: 0, 5: 0, 7: 0}
    for (left, right), kick in zip(links[:2], kicks, strict=True):
        turn[left] += kick
        turn[right] -= kick
    require(all(chart["corners"][i] == 6 for i in turn), "Different face areas")
    r = [F(turn.get(j, 0) - turn.get(i, 0), 9) for i, j in links]
    q = -sum(d*v for d, v in zip(kicks, r[:2], strict=True))
    return q, 4*q - sum(x*x for x in r)


def invert(first, second):
    """Recover the H stock excess and B stock minus donor, given two exact panels.

    Each panel supplies H and B proper durations and the corrected, unwrapped
    early-minus-late action. Both panels must select the same held sign.
    """
    h, b, s = map(F, first)
    k, c, t = map(F, second)
    require(min(h, b, k, c) > 0, "A positive proper duration is required")
    det = h*c - k*b
    require(det != 0, "Proportional clock readings")
    return (s*c - t*b) / det, (h*t - k*s) / det


def check(*, single_bridge=False):
    run = receipt(BALANCE.parents[2] / "runs/level202-r7904/manifest.json", MANIFEST)
    source = receipt(BALANCE / "supplier.json", SUPPLIER)
    taps = receipt(BALANCE / "listeners.json", LISTENERS)
    for key in ("run", "release"):
        require(run[key] == source[key] == taps[key], key)
    for key in ("engine", "block", "lead"):
        require(source[key] == taps[key], key)
    require(source["index_sha256"] == taps["index"], "Archive index")
    require(source["manifest_sha256"] == taps["manifest"] == MANIFEST, "Run digest")
    require(source["lead"] == 79044661257994 and
            source["sites"] == [1553752664, 1553752688, 1553752667, 1553752665], "Lead")
    listener = taps["listeners"][0]
    require(listener["first"] == [1553752968, 0, 1] and
            listener["peer"] == [1553752644, 2, 2], "Listener")
    clocks = [(r["offset"], r["acquired"], r["exposure"]) for r in source["clocks"]]
    require(clocks == [(1553752664, True, [98, 182]), (1553752688, False, [65535]*2),
                       (1553752667, False, [65535]*2)], "Reassess clock coverage")

    readings = {}
    for case in source["cases"]:
        n, sign = case["wait"], case["atH"]
        early, late = case["early"], case["late"]
        require(case["probability"] == 0.5 and case["atA"] == 9 - sign, "Branch")
        require(early["held"] == [0, sign, 9-sign, 0] and late["held"] == [0, 0, 6, 0],
                "Stock assignment")
        kicks = difference(early["transfers"], late["transfers"])
        require(kicks == ((3, -3, 3, -3) if sign == 5 else (0,)*4), "Opening and return")
        if n == 1:
            for arm, name in [(early, "upper" if sign == 5 else "one"), (late, "one")]:
                require(arm["taps"] == taps["arms"][name]["increments"], "First update")
        readings[n, sign] = difference(early["residual"], late["residual"])
        if sign == 4:
            require(all(case["same"]) and readings[n, sign] == (0, 0), "Matched order")
        elif n == 1:
            tap = difference(early["taps"], late["taps"])[0]
            require(incompatible_gaps(readings[n, sign], tap), "No corner obstruction")
    require(set(readings) == {(0, 4), (0, 5), (1, 4), (1, 5)}, "Missing panel")
    q1 = local_form(readings[0, 5], readings[1, 5])
    require(readings[0, 5] == (0, 0) and q1 == 6, "Local form")
    directory = BALANCE.parents[1] / "row_01/single_listener"
    delayed = receipt(directory / "delay.json", DELAY)
    timed = receipt(directory / "record.json", delayed["timed_sha256"])
    require(timed["route_sha256"] == LISTENERS and timed["manifest"] == MANIFEST,
            "Different local chart")
    require(delayed["supplier_sha256"] == SUPPLIER and delayed["engine"] == source["engine"],
            "Different delayed comparison")
    lower = [o for o in delayed["orders"] if o["readings"][0]["final"] == [4, 5, 0]]
    require(sorted(o["coin"] for o in lower) == [0, 1], "Missing collar")
    for order in lower:
        for n, row in enumerate(order["readings"]):
            require(row["wait"] == n and row["weight"] == 0.25, "Delayed panel")
            r = difference(row["early"], row["late"])
            require(readings.setdefault((n, 5), r) == r, "Delayed readings disagree")
    q2 = local_form(readings[1, 5], readings[2, 5])
    require((q1, q2) == rim_forms(timed["chart"]) and q2 == F(58, 3), "Rim comparison")
    if single_bridge:
        return rim_forms(timed["chart"], (3, 0))
    return q1, q2


if __name__ == "__main__":
    q, r = check()
    lo, hi = visibility_bounds(q, r)
    print(f"Lower held at H. Q1 = {q}, Q2 = {r}. Conditional field overlap {lo:.9f} to {hi:.9f}.")
    print("The two receiving clocks have no acquired wait readings.")
