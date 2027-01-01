"""Weigh two grants using only incoming contacts and marks at four other observers."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "read.py"))
T, S = P["T"], P["S"]
WATCH = {31: (14, 46), 50: (73, 77)}
BASE = {31: 100, 50: 67}


def cases():
    source = T["read"](HERE.parents[3] / "source.json.gz")
    data = T["read"](HERE.parent / "phase.json.gz")
    data["panel"] = T["read"](HERE / "books.json.gz")
    records = T["read"](HERE / "marks.json.gz")
    assert set(records) == {"pair", "test", "panel"}
    data["fresh"] = T["read"](HERE / "fresh.json.gz")
    records["fresh"] = {
        a: {k: t["front"] for k, t in block.items()}
        for a, block in data["fresh"].items()
    }
    for category, series in records.items():
        assert set(series) == set(data[category])
        for arm, sets in series.items():
            row = source[arm]
            assert set(sets) == set(data[category][arm])
            if category in ("panel", "fresh"):
                assert set(sets) == {
                    f"{x}-{y}" for x, y in product(range(4, 11), repeat=2)
                }
            for label, marks in sets.items():
                trial = data[category][arm][label]
                roster = {int(k): p for k, p in row["roster"].items()}
                start = row["start"].copy()
                for v, (a, b, x) in trial["extra"].items():
                    roster[int(v)] = [a, b]
                    start[v] = x
                assert start["31"] == [100, 100, 1, 0] and start["50"] == [67, 67, 1, 2]
                assert roster[31][0] == [14, 46, 50] and roster[50][0] == [31, 77, 73]
                if category in ("pair", "test"):
                    assert marks["46"] == trial["front"]["46"]["46"]
                grants = {int(v): g for v, g in row["collar"]["grants"].items()}
                if category != "fresh":
                    grants[46] -= 1
                    grants[14] += 1
                nums = tuple(map(int, label.split("-")))
                if category in ("panel", "fresh"):
                    grants[31], grants[50] = nums
                else:
                    for u, v in zip(nums[::2], nums[1::2], strict=True):
                        grants[u] -= 1
                        grants[v] += 1
                opening = {v: start[v][2:] for v in trial["words"]}
                books = S["settle"](
                    roster, row["sink"], dict(trial, opening=opening), grants
                )
                w = {v: S["answer"](v, word, roster) for v, word in books.items()}
                front = {int(v): t for v, t in marks.items()}
                past = check_marks(w, row, front)
                yield category, arm, label, w, start, front, grants, past


def check_marks(w, row, f):
    past = T["cones"](w, row, (31, 50, 14, 46, 73, 77))
    for s, readers in WATCH.items():
        for v in readers:
            if v in f:
                assert [max(0, t - BASE[s]) for t in f[v]] == past[v, s][1:]
    return past


def direct(s, v, word, marks, limit=None):
    """Measure a buyer mark only on a fresh direct delivery."""
    order = {31: {14: 1, 46: 2}, 50: {73: 1, 77: 3}}
    seen = BASE[s]
    n = j = 0
    exact = {}
    for i, (inc, peer) in enumerate(word):
        if inc:
            m = marks[n]
            n += 1
            if peer == s:
                j += 1
                if m > seen:
                    exact[3 * (j - 1) + order[s][v]] = (m - BASE[s], (v, i))
                if j == limit:
                    break
            seen = max(seen, m)
    return exact


def weigh(s, readers, limit=None):
    observed = {}
    for v, (word, marks) in readers.items():
        observed.update(direct(s, v, word, marks, limit))
    # Return every rigorous witness using the two measured donor stamps.
    out = []
    cleared = None
    for m in sorted(observed):
        value, event = observed[m]
        if (
            s == 50
            and m % 3 == 0
            and m - 2 in observed
            and observed[m - 2][0] < value
            and cleared is None
        ):
            cleared = (observed[m - 2][1], event)
        if m + 1 not in observed or observed[m + 1][0] <= value:
            continue
        if m % 3 or cleared:
            proof = {event, observed[m + 1][1]}
            if not m % 3:
                proof.update(cleared)
            out.append((m - value, m, proof))
    return out


def answer(entries, i, g):
    """At receipt i, use only credits already visible and the measured grant."""
    k = entries[i][0]
    b = k - 1
    while entries[i - (k - b)][1]:
        b -= 1
    p = b + 1 + (1 - g - (b - 100)) % 3
    return k, b, p, max(0, p - k)


def prior(events, logs, past, when):
    return all(
        logs[v][i][0] - logs[v][0][0] + logs[v][0][1] <= past[46, v][when - 86]
        for v, i in events
    )


def check():
    stats = Counter()
    ranges = Counter()
    control = Counter()
    coverage = Counter()
    total = Counter()
    earliest = Counter()
    unique = set()
    seen = Counter()
    example = {}
    for category, arm, label, w, start, front, grants, past in cases():
        unique.add((arm, tuple(sorted(grants.items()))))
        trial = "new" if category == "fresh" else "prior"
        logs = {u: P["log"](w, start, u) for u in (31, *front)}
        proof = set()
        counts = {}
        for s in (31,) if trial == "new" else (31, 50):
            readers = {v: (w[v], front[v]) for v in WATCH[s]}
            certs = weigh(s, readers)
            hits = weigh(s, readers, 35)
            coverage[category, s, bool(certs), bool(hits)] += 1
            assert all(x == grants[s] for x, _, _ in certs)
            total[category, s] += len(certs)
            if hits:
                g, m, witness = hits[0]
                earliest[category, s] = max(earliest[category, s], m)
                counts[s] = g
                proof.update(witness)
        entries = logs[31]
        # Retrospective 39-payer comparison, excluded from the prediction.
        peers = [v for _, a, v, _ in entries if a][:39]
        assert len(peers) == 39
        onset = next(
            (i + 1 for i, v in enumerate(peers) if v != (14, 46, 50)[i % 3]), None
        )
        price = {12: 4, 21: 5, 24: 6, 30: 7, 33: 8, 39: 9, None: 10}[onset]
        seen[category] += price != grants[50]
        if onset == 21 and peers[28] == 50:
            price = 6
        assert price == grants[50]
        assert 31 in counts
        g = counts[31]
        u = P["locate"](logs[46], 0, 31, 37)
        if u is None:
            stats[trial, "absent"] += 1
        for i, (k, inc, v, j) in enumerate(entries):
            if not inc or v != 46:
                continue
            idx = P["locate"](logs[46], 0, 31, j)
            assert idx is not None
            if j != 37 and not (u is None and trial == "new"):
                continue
            before = prior(proof, logs, past, logs[46][idx][0])
            if j != 37 and not before:
                continue
            if j == 37:
                stats[trial, "before", before] += 1
            _, b, p, guess = answer(entries, i, g)
            # The signed local prefix also recovers the outgoing phase.
            assert sum(1 - a for _, a, _, _ in entries[:i]) == g + b - 100
            shift = next(
                (t for t, a, peer, n in entries[i + 1 :] if not a and peer == 46), None
            )
            q = trial if j == 37 else "secondary"
            if shift is None:
                assert entries[-1][0] < p
                stats[q, "unfunded"] += 1
                continue
            assert k + guess <= shift <= p + 2
            wait = shift - k
            ranges[q, guess, wait] += 1
            stats[q, "hits"] += guess == wait
            stats[q, "sent"] += 1
            for m in range(3):
                control[q, m] += wait == m
            control[q, "seven"] += answer(entries, i, 7)[3] == wait
            control[q, "alone"] += (2 - g - (k - 100)) % 3 == wait
            funded = next(h for h, (t, a, _, _) in enumerate(entries) if a and t == p)
            while entries[funded + 1][1]:
                funded += 1
            assert entries[funded][0] == shift
            if q == "new" and arm == S["A"] and label in ("10-6", "10-7"):
                example[label] = (g, b, k, p, shift, entries[i - 2][2])
    assert len(unique) == 316
    assert sum(coverage.values()) == 538 and all(x and y for _, _, x, y in coverage)
    assert total == {
        ("test", 50): 1616,
        ("panel", 50): 1428,
        ("test", 31): 1147,
        ("panel", 31): 1040,
        ("fresh", 31): 1027,
        ("pair", 50): 31,
        ("pair", 31): 19,
    }
    assert earliest == {
        ("fresh", 31): 103,
        ("panel", 31): 100,
        ("test", 31): 97,
        ("pair", 31): 79,
        ("panel", 50): 54,
        ("test", 50): 39,
        ("pair", 50): 33,
    }
    assert seen == Counter(test=10)
    assert example == {
        "10-6": (10, 201, 202, 203, 203, 50),
        "10-7": (10, 201, 202, 203, 204, 46),
    }
    for q, n, correct, short, c in [
        ("prior", 88, 88, 39, (17, 18, 53, 20, 87)),
        ("new", 56, 55, 4, (4, 13, 39, 21, 53)),
        ("secondary", 632, 432, 22, (137, 312, 154, 299, 353)),
    ]:
        assert (stats[q, "sent"], stats[q, "hits"], stats[q, "unfunded"]) == (
            n,
            correct,
            short,
        )
        assert tuple(control[q, x] for x in (0, 1, 2, "seven", "alone")) == c
    assert (stats["prior", "absent"], stats["new", "absent"]) == (93, 38)
    assert (stats["prior", "before", True], stats["new", "before", True]) == (127, 60)
    assert ranges["new", 1, 2] == 1
    print("Measured grants", total, "waits", stats, "controls", control)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
