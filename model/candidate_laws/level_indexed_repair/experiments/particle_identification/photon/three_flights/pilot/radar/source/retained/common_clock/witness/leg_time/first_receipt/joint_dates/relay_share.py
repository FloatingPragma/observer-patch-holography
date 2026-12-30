"""Read a closed comparison of guide clocks and time left for local service."""

from bisect import bisect_left
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GUIDE = run_path(str(HERE / "guide.py"))
DATES = run_path(str(HERE / "guide_means.py"))

# Each slice includes both endpoint flights. The next segment begins on the
# same enrolled receiver/payer as the end, sometimes on a different launch.
CIRCUIT = (
    ("1/4/1/1603", 27, 30),
    ("-1/4/1/1603", 29, 33),
    ("-1/4/2/189", 36, 40),
    ("-1/2/1/1603", 35, 37),
    ("-1/4/2/189", 44, 44),
    ("-1/4/3/1603", 43, 43),
    ("1/2/3/189", 0, 6),
    ("-1/2/1/1603", 9, 9),
    ("1/2/2/189", 8, 10),
    ("-1/4/1/1603", 17, 23),
    ("-1/2/3/189", 20, 20),
)
TARGET = "1/4/2/189"


def clock(receivers, home):
    (payer,) = set(GUIDE["RELAY"]["P"]["peers"](home)) - receivers.keys()
    return home, payer


def bracket(receivers, event):
    home, i = event
    marks = receivers[home]
    n = bisect_left(marks, i)
    assert 0 < n < len(marks) and marks[n - 1] < i < marks[n]
    return n


def upper_gain(archive):
    keys, spans, length = [], [], Q(0)
    for key, first, last in CIRCUIT:
        assert key != TARGET
        _, _, _, receivers, legs = archive[key]
        segment = legs[first : last + 1]
        for (_, (v, received), _), ((u, sent), _, _) in zip(segment, segment[1:]):
            assert v == u and received < sent
        issue, receipt = segment[0][0], segment[-1][1]
        keys.append((clock(receivers, issue[0]), clock(receivers, receipt[0])))
        spans.append(1 + bracket(receivers, receipt) - bracket(receivers, issue))
        length += sum(lo for _, _, (lo, _) in segment)
    assert all(
        end == following[0] for (_, end), following in zip(keys, keys[1:] + keys[:1])
    )
    assert sum(spans) == 15 and length > Q(30928, 1000)
    return sum(spans) / length


def one_long_wait(archive):
    # Same clock pair. In one preparation the flight fits inside the two
    # marks; in the other the witnessed intake and onward issue enclose them.
    first, second = "-1/4/1/1603", "-1/4/2/189"
    a, b = 417, 160
    _, _, _, r1, l1 = archive[first]
    _, _, _, r2, l2 = archive[second]
    assert clock(r1, a) == clock(r2, a) == (417, 422)
    assert clock(r1, b) == clock(r2, b) == (160, 1601)
    i, j, (long_lo, _) = l1[23]
    incoming, (i2, j2, (_, short_hi)), outgoing = l2[22:25]
    assert i[0] == i2[0] == incoming[1][0] == a
    assert j[0] == j2[0] == outgoing[0][0] == b
    assert incoming[1][1] < i2[1] and j2[1] < outgoing[0][1]
    assert (bracket(r1, i), bracket(r1, j)) == (14, 13)
    assert (bracket(r2, incoming[1]), bracket(r2, outgoing[0])) == (12, 14)
    assert long_lo - short_hi > Q(214, 100000)
    return long_lo - short_hi


def compatible(archive, gain):
    # An explicit all-book calibration at a large common gain. Keep separate
    # issue dates and share only the enrolled clock offsets across launches.
    edges, checks = {}, []
    anchor = DATES["Anchor"]
    for key, sequence, pred, receivers, legs in archive.values():
        pins = {
            (u, i): anchor(clock(receivers, u), Q(n), Q(n))
            for u, indices in receivers.items()
            for n, i in enumerate(indices, 1)
        }
        for k, (issue, receipt, (lo, hi)) in enumerate(legs):
            assert issue not in pins and receipt not in pins
            pins[issue] = anchor((key, k), Q(0), Q(0))
            pins[receipt] = anchor((key, k), gain * lo, gain * hi)
        DATES["extend_constraints"](sequence, pred, pins, edges)
        checks.append((sequence, pred, pins))
    offsets = DATES["dates"](edges)
    for seq, pred, pins in checks:
        dates = {
            ev: (offsets[a.origin] + a.lo, offsets[a.origin] + a.hi)
            for ev, a in pins.items()
        }
        GUIDE["verify_order"](seq, pred, dates)


def main():
    archive = {row[0]: row for row in GUIDE["archive"]()}
    gain_ceiling = upper_gain(archive)
    assert gain_ceiling < Q(485, 1000)
    diff = one_long_wait(archive)
    _, _, _, receivers, legs = archive[TARGET]
    assert len(legs) == 48 and legs[0][0][0] == legs[-1][1][0] == 1950
    start, finish = bracket(receivers, legs[0][0]), bracket(receivers, legs[-1][1])
    duration_floor = finish - start - 1
    assert (start, finish, duration_floor) == (2, 26, 23)
    travel_ceiling = gain_ceiling * sum(hi for _, _, (_, hi) in legs)
    wait_floor = duration_floor - travel_ceiling
    assert wait_floor > Q(406, 100) and wait_floor / duration_floor > Q(1766, 10000)
    print(f"Transferable pilots: gain < {float(gain_ceiling):.9f}.")
    print(
        f"1950: handling > {float(wait_floor):.6f} periods, > {100 * float(wait_floor / duration_floor):.4f}% of elapsed time."
    )
    print(
        f"417 and 160: their two waits sum to > 1 + {float(diff):.8f} times the gain."
    )
    compatible(archive, Q(4848, 10000))
    assert GUIDE["compare"](Q(3, 5), Q(1), Q(1, 100), archive.values())
    print(
        "All books fit gain 0.4848 with shared offsets, or gain 0.60 and wait 0.01 with separate offsets."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
