"""Blindly read observer 0 and exhaustively test input-journal subsets."""

from collections import Counter
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "read.py"))
OLD = PARENT["OLD"]
load = PARENT["load"]


def minimal(ring, samples):
    for k in range(1, len(ring) + 1):
        answers = set()
        for trial in combinations(ring, k):
            lookup = {}
            if all(
                lookup.setdefault(tuple(books[h] for h in trial), out) == out
                for books, out in samples
            ):
                answers.add(frozenset(trial))
        if answers:
            return answers
    raise AssertionError("No subset identifies the class")


def check_report(raw, roster, line, sentinel, books, mode):
    """The actual answer uses only 0's inbox and (in the full test) its own first entry."""
    local, _, tickets = OLD["ordered"](raw, roster)
    assert all(v == 0 for v in tickets.values())
    full = mode in ("full", "invert_one")

    def first(h):
        return books[str(h)][1]["kind"] == "debit"

    expected = None
    for i, (h, nxt) in enumerate(zip(line, line[1:])):
        issued = [e for e in local[h] if e[:2] == (h, nxt)]
        if i:
            prev = line[i - 1]
            close = next(j for j, e in enumerate(local[h]) if e[0] == h)
            n = sum(e[:2] == (prev, h) for e in local[h][:close])
            assert n == expected
        else:
            n = 3 if full and (first(1) ^ (mode == "invert_one")) else 1
        if (h == line[-2] or h == line[1 if full else 0]) and n != 3:
            flip = mode == ("invert_second" if h == line[-2] else "invert_first")
            n = 1 + int(n == 2 or (first(h) ^ flip))
        assert len(issued) == n and all(e in local[nxt] for e in issued)
        expected = n
    request = (0, sentinel, 1)
    reply = (sentinel, 0, 1)
    assert local[sentinel].index(request) < local[sentinel].index(reply)
    assert local[0].index(request) < local[0].index(reply)
    inbox = [e for e in local[0] if e[1] == 0]
    assert inbox[-1] == reply and all(e[0] == line[-2] for e in inbox[:-1])
    answer = 3 if full and first(0) else len(inbox) - 1
    return answer, len(tickets)


def main():
    data = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    samples, restricted, four_patterns = [], [], []
    summary = Counter()
    costs = {}
    ring, path, sentinel = data["ring"], data["path"], data["ack"]
    possible = {int(h) for h in data["rows"]["B3"]}
    for arm, rows in data["rows"].items():
        for h, shot in rows.items():
            origin = int(h)
            flight = old["rows"][arm]["shots"][h]["signal"]
            route = PARENT["route"](origin, flight, old["roster"])
            windows = [tuple(k for k in range(1, 21) if route[k] == j) for j in (0, 1)]
            (a, b), (c, d) = windows
            actual = 2 if a < c < d < b else 1 if c < a < b < d else 3
            if actual == 3:
                assert a < c < b < d or c < a < d < b
            books = shot["books"]
            entries = {
                station: json.dumps(books[str(station)], sort_keys=True)
                for station in ring
            }
            samples.append((entries, actual))
            sequence = tuple(
                owner for _, owner in sorted(((a, 0), (b, 0), (c, 1), (d, 1)))
            )
            four_patterns.append((entries, sequence))
            if actual != 3:
                restricted.append((entries, actual))
            assert all(
                sum(e["kind"] == "credit" for e in book) == 2 for book in books.values()
            )
            assert all(
                e.get("packetLabels", 0) == 0 for book in books.values() for e in book
            )
            for mode, raw in shot["reports"].items():
                full = mode in ("full", "invert_one")
                line = [1, *path] if full else path
                out, transfers = check_report(
                    raw, data["roster"], line, sentinel, books, mode
                )
                if mode == "full":
                    if out == 3:
                        pattern = (
                            (1, 0, 1, 0)
                            if books["0"][1]["kind"] == "debit"
                            else (0, 1, 0, 1)
                        )
                    else:
                        pattern = (1, 0, 0, 1) if out == 1 else (0, 1, 1, 0)
                    assert pattern == sequence
                if mode in ("ordinary", "full"):
                    assert out == actual
                if mode == "invert_one":
                    assert out == (1 if origin == 1 else 3)
                if mode in ("invert_first", "invert_second"):
                    member = path[0] if mode == "invert_first" else path[-2]
                    other = path[-2] if mode == "invert_first" else path[0]
                    assert out == 1 + int((origin != member) or origin == other)
                costs.setdefault(mode, []).append(transfers)
                summary[mode] += 1

    for rows in data["rows"].values():
        for h in set(ring) - possible:
            assert (
                len(
                    {
                        json.dumps(s["books"][str(h)], sort_keys=True)
                        for s in rows.values()
                    }
                )
                == 1
            )
        for h in set(ring) - (possible - {0, 1}):
            assert (
                len(
                    {
                        json.dumps(s["books"][str(h)], sort_keys=True)
                        for k, s in rows.items()
                        if int(k) not in (0, 1)
                    }
                )
                == 1
            )

    groups = [
        frozenset((path[0], path[-2])),
        frozenset(possible - {0, 1, path[0], path[-2]}),
        frozenset((0, 1)),
    ]
    assert minimal(ring, restricted) == set(groups[:2])
    assert minimal(ring, samples) == {
        groups[i] | groups[j] for i, j in combinations(range(3), 2)
    }
    assert minimal(ring, four_patterns) == {groups[i] | groups[2] for i in (0, 1)}
    print(
        "All four ordered patterns: 0/10 singletons, 0/45 pairs, 0/120 triples, "
        "2/210 quartets. Observer 0 reads the correct complete pattern on 18/18."
    )
    assert sorted(summary.values()) == [12, 12, 12, 18, 18]
    for mode, n in sorted(summary.items()):
        print(
            mode,
            n,
            "comparisons; actual transfers",
            min(costs[mode]),
            "to",
            max(costs[mode]),
        )
    print(
        "Minimum: 2 of 10 journals for the two nestings, 4 of 10 with crossing included. "
        "Two pairs and three four-station sets qualify respectively."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
