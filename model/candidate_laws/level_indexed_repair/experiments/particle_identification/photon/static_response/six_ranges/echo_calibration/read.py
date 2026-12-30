"""Decode two local clocks and compare their echoes with separately bought work ranges."""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[1]
WORK = HERE.parent / "work"
MOUNTS = {"near": (), "one": (0,), "far": tuple(range(6))}


def archive(path):
    with gzip.open(path, "rt") as src:
        return json.load(src)


def reference(level):
    """Select the planned first return using the *unclocked* bilateral archives."""
    raw = archive(STATIC / ("small.json.gz" if level == 1 else "books.json.gz"))
    original = run_path(str(STATIC / "read.py"))
    paths, _, _ = original["read_records"](raw, MOUNTS)
    purchased = archive(WORK / "books.json.gz")[str(level)]
    meter = run_path(str(WORK / "read.py"))
    choices, squared = {}, {}
    for mount in MOUNTS:
        purchases = [
            meter["bought_issues"](purchased[f"{mount}/96/{i}"], raw) for i in range(6)
        ]
        squared[mount] = meter["squared_ranges"](purchases)
        for a, b in [(0, i) for i in (1, 2, 3)] + [(i, 0) for i in (1, 2, 3)]:
            excursions = []
            for j, path in enumerate(paths[f"{mount}/{a}"]):
                if a in path[1:]:
                    excursion = path[: path.index(a, 1) + 1]
                    if b in excursion and all(i < 6 for i in excursion):
                        excursions.append((len(excursion), j, excursion))
            _, j, excursion = min(excursions)
            following = paths[f"{mount}/{a}"][j][len(excursion)]
            choices[f"{mount}/{a}/{b}"] = j, excursion, following
    return raw, choices, squared


def clocked_books(run, ring, chart, priority):
    """Return all local entries dated by preceding *received payments* at that station."""
    clocks = [tuple(c) for c in run["clocks"]]
    rims = {receiver: rim for receiver, rim, _ in clocks}
    assert len(rims) == 2 and set(rims) <= set(ring)
    issued, credited = Counter(), Counter()
    events = {}
    for home, page in run["pages"].items():
        u = int(home)
        doors, incoming = chart[home]
        assert len(set(doors)) == len(set(incoming)) == 3
        if u in rims and priority in ("first", "last"):
            rim = rims[u]
            peers = [v for v in incoming if v != rim]
            incoming = [rim] + peers if priority == "first" else peers + [rim]
        log = []
        ticks = 0
        previous = None
        for word in bytes.fromhex(page):
            assert 0 <= word < 6
            issue = word < 3
            v = doors[word] if issue else incoming[word - 3]
            log.append((issue, v, ticks))
            if issue:
                if previous is not None:
                    assert word == (previous + 1) % 3
                previous = word
                issued[u, v] += 1
            else:
                credited[v, u] += 1
                if u in rims and v == rims[u]:
                    ticks += 1
        events[u] = log
    assert issued == credited, "Missing bilateral ticket"

    # Each funded motor pays around its three doors, and a divided
    # rim can only forward as many times as its motor has paid it.
    retire = Counter({(u, v): n for u, v, n in run["retires"]})
    assert len(retire) == len(run["retires"])
    writers = {u for _, r, m in clocks for u in (r, m)}
    keep = {(m, r) for _, r, m in clocks if m != r}
    assert retire == Counter(
        {
            edge: count
            for edge, count in issued.items()
            if edge[0] in writers and edge not in keep
        }
    )
    for receiver, rim, motor in clocks:
        paid = [v for out, v, _ in events.get(rim, []) if out]
        if paid and motor == rim:
            assert paid[0] == receiver
        if motor != rim:
            funding_to_rim = issued[motor, rim]
            assert all(
                v == motor or v in ring for out, v, _ in events.get(rim, []) if not out
            )
            assert len(paid) <= funding_to_rim
            assert issued[rim, receiver] == len(paid) // 3
    return events, issued


def science_path(events, ring, clocks, caller):
    """Follow a single science transfer at a time, consuming the local dual tickets."""
    queues = {}
    rims = {receiver: rim for receiver, rim, _ in clocks}
    for u in ring:
        # All issues by a ring observer belong to the probe, including a
        # closing issue that exits the ring. Clock receipts are never issues.
        queues[u] = [
            (out, v, date)
            for out, v, date in events.get(u, [])
            if out or v != rims.get(u)
        ]
    cursor = Counter()
    u = caller
    path = [u]
    while cursor[u] < len(queues[u]):
        out, v, _ = queues[u][cursor[u]]
        assert out
        cursor[u] += 1
        path.append(v)
        if v not in ring:
            break  # clocked_books independently matched this exterior receipt
        incoming, payer, _ = queues[v][cursor[v]]
        assert not incoming and payer == u
        cursor[v] += 1
        u = v
    assert all(cursor[u] == len(row) for u, row in queues.items())
    return tuple(path), queues


def dates_at_exposure(run, sites, chart, choice, key, a, b):
    """Audit a single exposure; reported dates come solely from the two local journals."""
    gear, priority, launch, mode = key.split("/")
    assert priority in {"first", "last", "native"} and gear in {"direct", "third"}
    ring = tuple(sites[:6])
    A, B = sites[a], sites[b]
    clocks = run["clocks"]
    assert [c[0] for c in clocks] == [A, B]
    assert [c[1] for c in clocks] == [sites[6 + a], sites[6 + b]]
    assert clocks[0][1] == clocks[0][2]
    assert (clocks[1][1] != clocks[1][2]) == (gear == "third")
    log, _ = clocked_books(run, ring, chart, priority)
    path, science = science_path(log, ring, clocks, A)
    _, excursion, following = choice
    enrolled = tuple(sites[u] for u in excursion)
    if mode == "dark":
        expected = (A,)
    elif mode == "blocked":
        expected = enrolled[: enrolled.index(B) + 1]
    else:
        expected = enrolled + (sites[following],) if run["stop"] == "ack" else enrolled
    assert path == expected, (key, path, expected)
    assert len([r for r in run["admits"] if r[0] == A]) == int(mode != "dark")
    assert len([r for r in run["admits"] if r[0] == B]) == int(mode.startswith("w"))
    admission_dates = {}
    for u, credit, debit, ta, tb in run["admits"]:
        assert u in (A, B)
        # The stamp names a concrete cut in this observer's own book.
        prefix = log[u][: credit + debit]
        assert sum(not out for out, _, _ in prefix) == credit
        assert sum(out for out, _, _ in prefix) == debit
        rim = clocks[0 if u == A else 1][1]
        t = sum(not out and v == rim for out, v, _ in prefix)
        assert t == (ta if u == A else tb)
        admission_dates[u] = t
    if mode == "dark":
        assert run["stop"] == "horizon"
        assert all(
            any(not out and v == rim for out, v, _ in log[u]) for u, rim, _ in clocks
        )
        return (None,) * 6
    assert admission_dates[A] == int(launch)
    a_dates = [date for _, _, date in science[A]]
    b_dates = [date for _, _, date in science[B]]
    if mode == "blocked":
        assert len(a_dates) == len(b_dates) == 1
        assert run["stop"] == "horizon"
        return a_dates[0], b_dates[0], None, None, None, None
    assert run["stop"] == "ack"
    assert len(b_dates) == 2 and len(a_dates) in (2, 3)
    if mode.startswith("w"):
        lag = admission_dates[B] - b_dates[0] - int(mode[1:])
        assert lag == 0 or (mode == "w0" and lag == 1)
        assert b_dates[1] >= admission_dates[B]
    # launch issue; reflector receipt, reply; caller return, close
    return (
        a_dates[0],
        b_dates[0],
        b_dates[1],
        a_dates[1],
        (a_dates[2] if len(a_dates) == 3 else None),
        admission_dates.get(B),
    )


def required_runs():
    keys = set()
    for gear in ("direct", "third"):
        for priority in ("native", "first", "last"):
            for date in ("1", "4"):
                modes = ["now", "w1", "w2", "w4"]
                if priority == "native" and date == "1":
                    modes += ["w0", "dark", "blocked"]
                keys.update(f"{gear}/{priority}/{date}/{mode}" for mode in modes)
    return keys


def inspect(level, filename):
    original, choices, purchased = reference(level)
    data = archive(HERE / filename)
    sites = data["sites"]
    assert sites == original["sites"]
    assert all(str(u) in data["chart"] for u in sites[:6])
    for u in sites:
        if str(u) in data["chart"]:
            doors, incoming = data["chart"][str(u)]
            old_doors, old_incoming = original["chart"][str(u)]
            assert [v for v in incoming if v != -1] == old_incoming
            assert all(
                new == old or (new == -1 and old not in old_incoming)
                for new, old in zip(doors, old_doors, strict=True)
            )
    assert set(data["panels"]) == set(choices)
    dates = {}
    for pair, trial in data["panels"].items():
        choice = choices[pair]
        assert (trial["shot"], tuple(trial["route"])) == choice[:2]
        enrolled = (
            required_runs()
            if not filename.startswith("phase")
            else {
                f"{g}/{p}/{t}/{k}"
                for g in ("direct", "third")
                for p in ("native", "first", "last")
                for t in (2, 3)
                for k in ("now", "w1", "w2", "w4")
            }
        )
        assert set(trial["runs"]) == enrolled
        _, a, b = pair.split("/")
        for key, run in trial["runs"].items():
            dates[pair, key] = dates_at_exposure(
                run, sites, data["chart"], choice, key, int(a), int(b)
            )
    return choices, purchased, dates


def durations(row):
    issue, receive, reply, returned, closed, _ = row
    assert closed is not None
    return reply - receive, returned - issue, closed - issue


def forecasts(pairs, dates):
    """Train on two waits only. Score both caller event conventions out of sample."""
    summary = defaultdict(Counter)
    slopes = defaultdict(set)
    example = {}
    failures = {}
    for pair in pairs:
        for gear in ("direct", "third"):
            for priority in ("native", "first", "last"):

                def panel(date, mode):
                    return durations(dates[pair, f"{gear}/{priority}/{date}/{mode}"])

                one = panel(1, "w1")
                two = panel(1, "w2")
                assert two[0] > one[0]
                for event, index in (("return", 1), ("close", 2)):
                    gain = Fraction(two[index] - one[index], two[0] - one[0])
                    slopes[gear, event].add(gain)
                    for date, mode in ((1, "w4"), (4, "w1"), (4, "w2"), (4, "w4")):
                        held = panel(date, mode)
                        target = int(mode[1:])
                        remote_prediction = one[0] + (target - 1) * (two[0] - one[0])
                        assert remote_prediction == held[0]
                        prediction = one[index] + (remote_prediction - one[0]) * gain
                        residual = held[index] - prediction
                        result = (gear, event, date, mode)
                        summary[result][residual] += 1
                        if residual:
                            failures.setdefault(
                                result, (pair, priority, prediction, held[index])
                            )
                        else:
                            example.setdefault(result, (pair, priority, one, two, held))
    return slopes, summary, failures


def ruler_comparison(costs, times):
    """Find a common positive scale for measured time and the purchased square-root range."""
    assert len(costs) == len(times) == 3 and min(costs) > 0 and min(times) >= 0
    exact = (
        min(times) > 0
        and len({Fraction(t * t, d) for t, d in zip(times, costs, strict=True)}) == 1
    )
    # If each event is assigned ANY position within its paid-count bin, the
    # elapsed interval can differ by at most one tick (two endpoint phases).
    low = max(
        Fraction(max(t - 1, 0) ** 2, d) for t, d in zip(times, costs, strict=True)
    )
    high = min(Fraction((t + 1) ** 2, d) for t, d in zip(times, costs, strict=True))
    return exact, (low, high)


def report(level, choices, purchased, dates, full=False):
    print(f"Level {level}: {len(choices)} enrolled routes and {len(dates)} exposures")
    if full:
        print(
            "mount/caller/reflector gear/priority/launch/mode",
            "caller issue, remote receipt, remote reply, caller return, caller close, remote support",
        )
        for (pair, key), row in sorted(dates.items()):
            print(pair, key, row)

    slopes, forecasts_by_case, failures = forecasts(choices, dates)
    for gear in ("direct", "third"):
        for event in ("return", "close"):
            print(gear, event, "trained slopes:", sorted(slopes[gear, event]))
            for date, mode in ((1, "w4"), (4, "w1"), (4, "w2"), (4, "w4")):
                key = gear, event, date, mode
                print(
                    "  held",
                    date,
                    mode,
                    "errors and counts:",
                    sorted(forecasts_by_case[key].items()),
                    "first miss:",
                    failures.get(key),
                )

    for gear in ("direct", "third"):
        slippage = Counter()
        priority_spans = [Counter() for _ in range(3)]
        phase_changes = Counter()
        for pair in choices:
            for mode in ("w0", "w1", "w2", "w4"):
                row = dates[pair, f"{gear}/native/1/{mode}"]
                slippage[row[5] - row[1] - int(mode[1:])] += 1
            for mode in ("now", "w1", "w2", "w4"):
                first = durations(dates[pair, f"{gear}/first/1/{mode}"])
                last = durations(dates[pair, f"{gear}/last/1/{mode}"])
                for span, a, b in zip(priority_spans, first, last, strict=True):
                    span[b - a] += 1
                early = durations(dates[pair, f"{gear}/native/1/{mode}"])
                late = durations(dates[pair, f"{gear}/native/4/{mode}"])
                change = tuple(
                    after - before for after, before in zip(late, early, strict=True)
                )
                phase_changes[change] += 1
        print(
            gear,
            "support-date excess over enrolled wait (native):",
            sorted(slippage.items()),
        )
        print(gear, "last-minus-first by turnaround, return, close:", priority_spans)
        print(
            gear, "late-minus-early durations (native):", sorted(phase_changes.items())
        )

    for mount in MOUNTS:
        for direction in ("out", "back"):
            pairs = [
                f"{mount}/0/{j}" if direction == "out" else f"{mount}/{j}/0"
                for j in (1, 2, 3)
            ]
            print(
                mount,
                direction,
                "original contact counts:",
                [len(choices[p][1]) - 1 for p in pairs],
            )
            cost = purchased[mount][0][1:4]
            for gear in ("direct", "third"):
                immediate = [durations(dates[p, f"{gear}/native/1/now"]) for p in pairs]
                for name, idx in (("return", 1), ("close", 2)):
                    ticks = [m[idx] for m in immediate]
                    equal, band = ruler_comparison(cost, ticks)
                    print(
                        gear,
                        name,
                        "caller ticks",
                        ticks,
                        "remote turnaround",
                        [m[0] for m in immediate],
                        "squared work numerators",
                        cost,
                        "common exact scale",
                        equal,
                        "overlap with ±1 tick",
                        band[0] <= band[1],
                    )


def phase_trials(choices, original, fresh):
    """Measure the two frozen phase forecasts plus a dated-reply diagnostic."""
    errors = defaultdict(Counter)
    for pair in choices:
        for gear in ("direct", "third"):
            for priority in ("native", "first", "last"):
                prefix = f"{gear}/{priority}/"
                early_one = original[pair, prefix + "1/w1"]
                one = durations(early_one)
                two = durations(original[pair, prefix + "1/w2"])
                gain = Fraction(two[1] - one[1], two[0] - one[0])
                for launch in (2, 3):
                    base = durations(fresh[pair, prefix + f"{launch}/w1"])
                    for wait in (1, 2, 4):
                        row = fresh[pair, prefix + f"{launch}/w{wait}"]
                        turn, elapsed, _ = durations(row)
                        pred = one[1] + gain * (turn - one[0])
                        errors[gear, launch, "frozen"][elapsed - pred] += 1
                        if wait != 1:
                            pred = base[1] + gain * (turn - base[0])
                            errors[gear, launch, "one calibration"][elapsed - pred] += 1
                        # Exploratory first-receipt correction. Given the held remote
                        # receipt date and requested wait, predict the absolute caller
                        # return, then subtract its measured launch issue date.
                        pred_turn = one[0] + (wait - 1) * (two[0] - one[0])
                        pred_reply = row[1] + pred_turn
                        pred_return = early_one[3] + gain * (pred_reply - early_one[2])
                        errors[gear, launch, "dated receipt"][
                            elapsed - (pred_return - row[0])
                        ] += 1
    return errors


def phase_rulers(choices, costs, dates):
    """Test all three ranges per single named caller, then intersect mountwise bands."""
    bands = defaultdict(list)
    for m in MOUNTS:
        for gear in ("direct", "third"):
            for priority in ("native", "first", "last"):
                for launch in range(1, 5):
                    key = f"{gear}/{priority}/{launch}/now"
                    panel = [durations(dates[f"{m}/0/{j}", key]) for j in (1, 2, 3)]
                    for label, i in (("return", 1), ("close", 2)):
                        values = [row[i] for row in panel]
                        _, band = ruler_comparison(costs[m][0][1:4], values)
                        assert values[1] == values[2], (
                            "Different clocked routes at 2 and 3"
                        )
                        bands[priority, label].append(band)

    def intersection(sample):
        return max(lo for lo, _ in sample), min(hi for _, hi in sample)

    return {key: intersection(points) for key, points in bands.items()}


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dates", action="store_true", help="print every local event date"
    )
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for lev in (1, 202):
        choices, costs, dates = inspect(lev, f"books{lev}.json.gz")
        report(lev, choices, costs, dates, full=args.dates)
        fresh_choices, fresh_costs, phase = inspect(lev, f"phase{lev}.json.gz")
        assert (choices, costs) == (fresh_choices, fresh_costs)
        if args.dates:
            for (pair, key), row in sorted(phase.items()):
                print(pair, key, row)
        print(f"Level {lev}: {len(phase)} intermediate-phase exposures")
        for group, errors in sorted(phase_trials(choices, dates, phase).items()):
            print(group, sorted(errors.items()))
        print(
            "Phase-by-priority squared-scale ranges under ±1 tick:",
            phase_rulers(choices, costs, dates | phase),
        )
