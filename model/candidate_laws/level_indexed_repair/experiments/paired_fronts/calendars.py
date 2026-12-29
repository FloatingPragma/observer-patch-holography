"""Joint clock test on the 57--34 tickets. All numerical decisions are exact."""

from collections import Counter
from fractions import Fraction
from itertools import pairwise
from math import lcm
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
TRAINS = HERE.parent / "cut_variance/nested_sources/annular_balance/shell_transits/clock_trains"
REFERENCE = runpy.run_path(str(TRAINS / "read.py"))


def clocks(stations, home, start, raw):
    """Sample each local count at the direct tickets in actual book order."""
    peer = 91-home
    visits = Counter()
    direct = start["counters"].copy()
    credit = start["credit"]
    blocks, previous = 0, False
    for byte in bytes.fromhex(raw):
        slot = byte % 8
        direct[slot] += 1
        incoming = slot >= 3
        if incoming:
            credit += 1
            blocks += not previous
            other = stations["priority"][slot-3]
            visits[other] += 1
        else:
            other = stations["near"][slot]
        previous = incoming
        if other == peer:
            ticket = (other if incoming else home, direct[slot], byte >> 3)
            off_link = max((n for v, n in visits.items() if v != peer), default=0)
            busy = max(visits.values(), default=0)
            assert busy == visits[peer]
            yield ticket, (credit, blocks, busy, off_link)


def series(sites, starts, words):
    trains = REFERENCE["direct"](sites, starts, words)
    expected = {(u, n, mask): (p, q) for u, rows in trains.items()
                for (n, mask), p, q in rows}
    answers = [[], [], [], []]
    ends = [clocks(sites[k], int(k), starts[k], words[k]) for k in ("57", "34")]
    for (ticket, a), (other, b) in zip(*ends, strict=True):
        assert ticket == other
        assert expected.pop(ticket) == (a[0], b[0])
        for rows, p, q in zip(answers, a, b, strict=True):
            rows.append((int(ticket[0] == 57), p, q))
    assert not expected
    return answers


def clip(vertices, line):
    """Intersect the current polygon with a*r + b*t + c <= 0."""
    a, b, c = line
    keep = []
    x, y = vertices[-1]
    old = a*x + b*y + c
    for r, t in vertices:
        new = a*r + b*t + c
        if old*new < 0:
            s = old/(old-new)
            keep.append((x+s*(r-x), y+s*(t-y)))
        if new <= 0:
            keep.append((r, t))
        x, y, old = r, t, new
    return keep


def at_rate(rows, rate, trip):
    """Give a violated half-plane or a feasible offset, with no phase gridding."""
    scale = lcm(rate.denominator, trip.denominator)
    r, t = int(rate*scale), int(trip*scale)

    def value(line):
        a, b, c = line
        return a*r + b*t + c*scale

    lower = upper = None
    peak_a = peak_b = None
    prev = k = 0
    for i, p, q in rows:
        k += prev*(1-i)
        prev = i
        j = k+i
        # The largest lower ends of the shifted windows encountered so far.
        if peak_a is None or peak_a[0]*scale-peak_a[1]*t < p*scale-k*t:
            peak_a = p, k
        if peak_b is None or peak_b[0]*r-peak_b[1]*t < q*r-j*t:
            peak_b = q, j
        a, x = peak_a
        b, y = peak_b
        for line in ((0, k-x, a-p-1), (b-q-1, j-y, 0)):
            if value(line) > 0:
                return line
        lo, hi = (b, k-y, -p-1), (q+1, x-j, -a)
        if lower is None or value(lo) > value(lower):
            lower = lo
        if upper is None or value(hi) < value(upper):
            upper = hi
        if value(lower) > value(upper):
            return tuple(l-h for l, h in zip(lower, upper, strict=True))
    return Fraction(value(lower)+value(upper), 2*scale)


def verify(rows, rate, trip, offset):
    """Construct both ordered calendars, independent of the clipping code."""
    assert rate > 0 and trip > 0
    last_a = last_b = None
    for i, p, q in rows:
        difference = offset+i*trip
        a = max(p, q*rate-difference)
        if last_a is not None:
            a = max(a, last_a, last_b-difference)
        b = a+difference
        assert p <= a <= p+1 and q*rate <= b <= (q+1)*rate
        if last_a is not None:
            assert last_a <= a and last_b <= b
        last_a, last_b = a, b


def solve(rows):
    """Maximise the round trip in the closed credit windows."""
    assert any(i > j for (i, _, _), (j, _, _) in pairwise(rows))
    a = Fraction(rows[-1][1]-rows[0][1]+1)
    b = Fraction(rows[-1][2]-rows[0][2]+1)
    # A same-direction pair with a difference of at least two bounds r.
    assert any(max(q for i, _, q in rows if i == d)-min(q for i, _, q in rows if i == d) >= 2
               for d in (0, 1))
    # Bound t by the full width of each book. Both kinds of switch occur.
    assert any(i < j for (i, _, _), (j, _, _) in pairwise(rows))
    zero = Fraction(0)
    poly = clip([(zero, zero), (a, zero), (a, a), (zero, a)], (-b, 1, 0))
    while poly:
        r, t = max(poly, key=lambda point: point[1])
        if t <= 0:
            break
        result = at_rate(rows, r, t)
        if isinstance(result, Fraction):
            verify(rows, r, t, result)
            return r, t, result
        poly = clip(poly, result)
    return None


def check():
    sites = REFERENCE["load"](TRAINS.parents[3] / "books-202-1500.json.gz")["sites"]
    results = {}
    for cohort in ("discovery", "held"):
        originals = REFERENCE["load"](TRAINS / f"{cohort}.json.gz")
        baseline = REFERENCE["load"](TRAINS / f"{cohort}-readings.json.gz")
        assert set(baseline) == set(originals) and len(originals) == 32
        for mode in ("burst", "metered"):
            counts = results[cohort, mode] = Counter()
            for name, run in originals.items():
                readings = series(sites, run["starts"], run["records"][mode])
                counts["tickets"] += len(readings[0])
                for kind, data in zip(("receipts", "blocks", "busy", "outside"), readings, strict=True):
                    result = solve(data)
                    counts[kind] += result is not None
                    if kind == "receipts":
                        bounds = baseline[name][mode]["bounds"]
                        assert (result is not None) == bounds["compatible"]
                        if result is not None and name == "1507/2/0":
                            verify(data, Fraction(211, 210), Fraction(17, 30), Fraction(4981, 420))
                        if bounds["lower"] == bounds["upper"]:
                            assert result is not None and result[:2] == (1, 1)
                            # At rate one each direction forces the same
                            # offset at both ends of its allowed window.
                            for direction in (0, 1):
                                skew = [q-p for i, p, q in data if i == direction]
                                assert max(skew)-1 == min(skew)+1 == result[2]+direction
                            counts["pinned"] += 1
                    if kind == "blocks" and result is not None:
                        assert (mode, name) == ("burst", "1507/7/3")
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for case, stats in check().items():
        print(case, stats)
