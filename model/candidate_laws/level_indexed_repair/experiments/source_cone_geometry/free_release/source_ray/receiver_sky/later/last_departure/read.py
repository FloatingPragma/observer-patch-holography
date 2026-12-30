"""Read the two stopwatches using the emitter's actual issues and the target's acknowledgement."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "clock_read.py"))


def measure(archive, arm, radius, dose):
    panel = archive["trials"][arm]["continuation"][radius]
    e, r, relay = (panel[key] for key in ("emitter", "receiver", "relay"))
    trial = panel["cases"][f"relayed/{dose}"]
    chart = archive["roster"]
    events, pairs, order = LAB["books"](trial["prior"], trial["words"], chart)
    retired = {(p, i): (q, j) for p, q, i, j in trial["retired"]}
    assert all(pairs[p] == q for p, q in retired.items())
    assert r != relay and all(p[0] != e for p in retired)
    marks = sorted(q for p, q in retired.items() if p[0] == relay and q[0] == e)
    local = sorted(n for n in events if n[0] == e)

    starts = []
    stop = None
    for node in local:
        payload, op = divmod(events[node], 8)
        if op < 3 and payload & 8 and not payload & 16:
            starts.append(node)
        if op >= 3 and chart[str(e)]["incoming"][op - 3] == r and payload & 16:
            assert payload & 8
            stop = node
            break
    if not dose:
        assert not starts and stop is None
        return
    assert stop and starts
    science = LAB["ordinary"](e, pairs, retired)
    first_return = next(i for i, (p, q) in enumerate(science) if q == stop)
    flight = science[: first_return + 1]
    assert [p for p, q in flight if p[0] == e] == starts
    # The target's first science receipt and its immediate, separately marked issue.
    reception = flight[-2][1]
    assert all(q[0] != r for p, q in flight[:-2])
    assert reception[0] == r and flight[-1][0] == (r, reception[1] + 1)
    assert events[reception] // 8 & 24 == 8 and events[flight[-1][0]] // 8 & 24 == 24
    last = starts[-1]
    after_reset = [n for n in local if last < n < stop]
    assert all(n in marks for n in after_reset)

    def stamp(node):
        return sum(mark < node for mark in marks)

    start_marks = tuple(stamp(n) for n in starts)
    stop_mark = stamp(stop)
    assert marks[start_marks[0] - 1] < starts[0] < marks[start_marks[0]]
    assert marks[start_marks[-1] - 1] < last < marks[start_marks[-1]]
    assert marks[stop_mark - 1] < stop < marks[stop_mark]
    remaining = len(flight) - next(i for i, (p, q) in enumerate(flight) if p == last)
    formed = arm == "C3"
    assert (remaining, len(after_reset)) == ((2, 1) if formed else (6, 3))
    if formed:
        assert flight[-2][0] == last and flight[-2][1][0] == r
        assert start_marks == ((3, 7, 8) if radius == "5" else (3, 9, 14))
        assert stop_mark == (9 if radius == "5" else 15)
    else:
        assert start_marks == (3,) and stop_mark == 6
    # Reuse the complete clock-order witness, then read both exact durations from it.
    dates = LAB["compatible"](science, marks, order)
    times = tuple(dates[stop] - dates[n] for n in (starts[0], last))
    assert times == tuple(
        Fraction(n, 2) - Fraction(1, 16) for n in (len(flight), remaining)
    )
    return start_marks, stop_mark, (len(flight), remaining), times


def main():
    campaigns = LAB["M"]["load"](HERE.parent / "echo.json.gz")
    for width, archive in campaigns.items():
        for arm in LAB["ARMS"]:
            for radius in ("5", "8"):
                measure(archive, arm, radius, 0)
                result = measure(archive, arm, radius, 1)
                if width == "14":
                    starts, stop, contacts, durations = result
                    print(
                        arm,
                        radius,
                        "departure marks",
                        starts,
                        "reply mark",
                        stop,
                        "first/last contacts",
                        contacts,
                        "one compatible first/last period count",
                        *(str(v) for v in durations),
                    )
    assert campaigns["14"]["trials"] == campaigns["18"]["trials"]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
