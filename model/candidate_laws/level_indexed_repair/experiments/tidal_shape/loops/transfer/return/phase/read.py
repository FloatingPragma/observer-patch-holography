"""Fixed forecast and independent replay of the two registrations."""

from collections import Counter
from itertools import permutations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
T, S = R["T"], R["S"]


def trials():
    data = T["read"](HERE / "phase.json.gz")
    source = T["read"](HERE.parents[2] / "source.json.gz")
    old = T["read"](HERE.parent / "returns.json.gz")[S["A"]]
    assert set(data) == {"pair", "turn", "test"}
    for category, series in data.items():
        assert set(series) == ({S["A"], S["B"]} if category == "test" else {S["A"]})
        for arm, key in zip("AB", (S["A"], S["B"])):
            if key not in series:
                continue
            row = source[key]
            tests = series[key]
            labels = {"31-50", "50-31"}
            if category == "test":
                labels = {
                    f"{label}-{u}-{v}"
                    for label in labels
                    for u, v in permutations((0, 25, 27, 29, 44, 71), 2)
                }
            assert set(tests) == labels
            for label, trial in tests.items():
                funds = {int(v): g for v, g in row["collar"]["grants"].items()}
                route = [46, 14, *map(int, label.split("-"))]
                for a, b in zip(route[::2], route[1::2], strict=True):
                    funds[a] -= 1
                    funds[b] += 1
                roster = {int(k): p for k, p in row["roster"].items()}
                start = row["start"].copy()
                for v, (a, b, x) in trial["extra"].items():
                    roster[int(v)] = [a, b]
                    start[v] = x
                if category == "turn":
                    roster[31] = [roster[31][0], roster[31][1][::-1]]
                if category != "test":
                    baseline = old["1-" + label]["words"]
                    assert trial["words"] == {**baseline, "31": trial["words"]["31"]}
                    if category == "pair":
                        assert trial["words"] == baseline
                opening = {v: start[v][2:] for v in trial["words"]}
                books = S["settle"](
                    roster, row["sink"], dict(trial, opening=opening), funds
                )
                w = {v: S["answer"](v, word, roster) for v, word in books.items()}
                f = {
                    int(v): {int(u): marks for u, marks in front.items()}
                    for v, front in trial["front"].items()
                }
                past = T["cones"](w, row, (12, 31, 46))
                for u in (12, 46):
                    for v, z in ((u, 31), (31, u)):
                        assert [max(0, x - start[str(z)][0]) for x in f[u][v]] == past[
                            v, z
                        ][1:]
                yield category, arm, label, w, start, f, funds


def log(w, start, u):
    """Local credit, signed entry and ordinal on each directed link."""
    k = start[str(u)][0]
    result = []
    counts = Counter()
    for inc, v in w[u]:
        k += inc
        counts[inc, v] += 1
        result.append((k, inc, v, counts[inc, v]))
    return result


def locate(entries, inc, v, n):
    return next(
        (i for i, (_, a, b, c) in enumerate(entries) if (a, b, c) == (inc, v, n)), None
    )


def trigger(word, credit, front):
    """Only the signed prefix at 46 and marks reaching it may enter."""
    seen = 0
    for i, (inc, v) in enumerate(word):
        if inc:
            credit += 1
        elif v == 31:
            seen += 1
            if seen == 36:
                if i and word[i - 1][0] and word[i + 1 : i + 2] == ((1, 31),):
                    lo, hi = front[credit - 87 : credit - 85]
                    if hi - lo in (1, 3):
                        return credit, lo, hi
                return None


def grade(w, start, f, forecast):
    k, lo, hi = forecast
    assert start["46"][0] == 86
    local = log(w, start, 46)
    i = locate(local, 0, 31, 37)
    shape = (
        i is not None
        and local[i][0] == k + 3
        and local[i - 1][1]
        and w[46][i + 1 : i + 2] == ((1, 31),)
    )
    marks = tuple(f[46][46][k + 3 - 87 : k + 5 - 87])
    receiver = log(w, start, 12)
    j = locate(receiver, 1, 5, 38)
    h = locate(receiver, 1, 27, 38)
    successive = (
        j is not None
        and h is not None
        and j < h
        and receiver[h][0] == receiver[j][0] + 1
    )
    carried = ()
    if successive:
        t = receiver[j][0] - start["12"][0] - 1
        carried = tuple(f[12][12][t : t + 2])
    relay = log(w, start, 31)
    r = locate(relay, 1, 46, 37)
    wait = None
    if r is not None:
        wait = next(
            (t - relay[r][0] for t, a, b, _ in relay[r + 1 :] if (a, b) == (0, 46)),
            None,
        )
    predicted = (lo + 3, hi + 3)
    place = bool(shape) and marks == predicted
    remote = bool(successive) and carried == predicted
    timing = wait == hi - lo - 1
    return (place, remote, timing), (bool(shape), marks, carried, wait)


def bracket(w, start, f, forward):
    """Use the two passive marks without a reading from the scheduler."""

    def mark(reg, v, n):
        return f[reg][v][n - start[str(v)][0] - 1]

    for reg, lo, hi in ((12, 258, 259), (46, 189, 190)):
        measured = (mark(reg, reg, lo), mark(reg, reg, hi))
        assert measured == ((203, 204) if forward else (202, 205))
        if forward:
            assert mark(reg, 31, 205) >= hi
        else:
            assert mark(reg, 31, 203) >= lo
    g = T["H"]["graph"](
        w, T["read"](HERE.parents[2] / "source.json.gz")[S["A"]]["sink"]
    )

    def chain(*path):
        events = []
        for u, n in path:
            entries = log(w, start, u)
            idx = next(i for i, (t, inc, *_) in enumerate(entries) if inc and t == n)
            events.append((u, idx))
        for a, b in zip(events, events[1:]):
            assert T["H"]["earlier"](g, a, b)

    if forward:
        chain(
            (31, 203),
            (5, 257),
            (5, 258),
            (12, 258),
            (27, 208),
            (46, 188),
            (46, 190),
            (27, 209),
            (12, 259),
            (5, 259),
            (31, 205),
        )
        chain((31, 200), (46, 186), (46, 187), (31, 202))
    else:
        chain(
            (5, 258),
            (12, 258),
            (27, 208),
            (46, 189),
            (31, 203),
            (31, 205),
            (46, 190),
            (27, 209),
            (12, 259),
            (5, 259),
        )
        chain((46, 186), (31, 200), (31, 202), (46, 187))


def check():
    counts = Counter()
    outcomes = Counter()
    examples = []
    for category, a, label, w, start, f, g in trials():
        e = trigger(w[46], start["46"][0], f[46][46])
        if category != "test":
            bracket(w, start, f, label == "31-50")
            assert e and all(grade(w, start, f, e)[0])
            examples.append(w[5])
            continue
        counts["tested"] += 1
        if not e:
            continue
        k, lo, hi = e
        assert k == 186
        hits, (shape, marks, carried, wait) = grade(w, start, f, e)
        outcomes[hi - lo, hits] += 1
        counts["eligible"] += 1
        counts["local"] += hits[0]
        counts["shape"] += shape
        counts["remote"] += hits[1]
        counts["present"] += bool(carried)
        counts["reply"] += hits[2]
        counts["joint"] += all(hits)
        entries = log(w, start, 31)
        arrived = locate(entries, 1, 46, 37) is not None
        counts["at31"] += arrived
        counts["sent"] += wait is not None
        for step in (1, 3):
            outcome, _ = grade(w, start, f, (k, lo, lo + step))
            counts["always", step] += all(outcome)
            counts["wait", step] += outcome[2]
    assert len(examples) == 4 and len(set(examples)) == 1
    assert len(examples[0]) == 223
    assert counts == {
        "tested": 120,
        "eligible": 62,
        "at31": 35,
        "reply": 24,
        "sent": 24,
        "local": 23,
        "shape": 23,
        ("wait", 3): 16,
        "present": 9,
        "remote": 6,
        "joint": 6,
        ("always", 1): 3,
        ("wait", 1): 8,
        ("always", 3): 3,
    }
    print("Scores", counts, "observations", outcomes)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
