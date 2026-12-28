"""Separate the two sets of books before decoding the protected ternary reading."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
local = runpy.run_path(str(HERE.parent / "check.py"))
contacts, working = local["contacts"], local["working"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def read(own, other, books, incoming, costs, *, after):
    """For B count only post-issue receipts. For A count all receipts."""
    assert set(books) == own
    total = 0
    witnessed = {}
    for u, words in books.items():
        doors = [k for k in words if k < 3]
        assert len(doors) in ((1,) if after else (1, 2))
        total += costs[u][doors[-1]]
        suffix = words[words.index(doors[0]) + 1:] if after else words
        for k in suffix:
            if k >= 3:
                v = incoming[u][k - 3]
                assert v in other and v not in witnessed
                witnessed[v] = u
    for v in other:
        if v in witnessed:
            h = contacts(v).index(witnessed[v])
        else:
            (h,) = [i for i, t in enumerate(contacts(v)) if t not in own]
        total += costs[v][h]
    return total % 3


def matches(words, incoming, last):
    sent, taken = Counter(), Counter()
    for u, events in words.items():
        for k in events:
            assert 0 <= k < 6
            if k < 3:
                assert k == last.get(u, k)
                last[u] = (k + 1) % 3
                v = contacts(u)[k]
                if working(v):
                    sent[u, v] += 1
            else:
                taken[incoming[u][k - 3], u] += 1
    assert sent == taken
    return sent


def decode(block):
    return {int(u): bytes.fromhex(raw) for u, raw in block.items()}


def check(data):
    reference = load(HERE.parents[1] / "books.json.gz")
    q, costs = local["calibrate"](reference)
    a, b = set(q), set(costs) - set(q)
    assert all(
        len(set(contacts(u)) - other) <= 1
        for own, other in [(a, b), (b, a)] for u in own
    )
    assert len(data["rosters"]) == 2
    corners = {u for u in a if any(not working(v) for v in contacts(u))}
    assert corners == {32676932, 33358340, 33360932}
    menus = dict(blank=[], left=[local["L"]], right=[local["R"]])
    zero, plus, minus = [path[0] for path in reference["paths"]]
    menus.update(plus=[plus], minus=[minus], neutral=[zero], opposite=[plus, minus],
                 triple=[plus] * 3, mixed=[plus, minus, zero, minus])
    controls = {(str(u), mode, late): [u] * int(mode == "fill")
                for u in corners for mode in ("empty", "fill") for late in (0, 1)}
    plan = {(s, mode, 0): grants for s in ["guide", *map(str, range(6))]
            for mode, grants in menus.items()} | controls
    assert set(data["cases"]) == {f"{r}/{s}/{m}/{t}" for s, m, t in plan for r in range(2)}
    answers, panel_b, counts = {}, {}, Counter()
    for r, roster in enumerate(data["rosters"]):
        incoming = {}
        for site, (doors, payers) in roster.items():
            u = int(site)
            assert working(u) and list(contacts(u)) == doors
            assert sorted((v for v in doors if working(v)), reverse=bool(r)) == payers
            incoming[u] = payers
        for (s, mode, late), grants in plan.items():
            case = data["cases"][f"{r}/{s}/{mode}/{late}"]
            prep = case["prep"]
            assert grants == prep["grants"]
            words = decode(case["words"])
            first = {u: words[u] for u in a}
            second = {u: words[u] for u in b}
            key = (r, s, mode, late)
            ans = read(a, b, first, {u: incoming[u] for u in a}, costs, after=False)
            answers[key] = ans
            panel_b[key] = second
            if not late:
                assert ans == read(b, a, second, {u: incoming[u] for u in b}, costs, after=True)
                counts[ans] += 1
            last = {}
            payments = matches(decode(prep["books"]), incoming, last)
            mounted = matches(words, incoming, last)
            assert all(u in a | b for u, _ in mounted)
            assert case["tail"]
            matches(decode(case["tail"]), incoming, last)
            if s == "guide" and mode in ("plus", "minus", "neutral"):
                assert payments.total() == 13 and payments[local["L"], local["R"]] == 1
                path, = [p for p in reference["paths"] if p[0] == grants[0]]
                assert payments == Counter(zip(path, path[1:]))
    assert counts == {0: 44, 1: 52, 2: 42}
    assert answers[0, "guide", "blank", 0] == 1
    for (r, s, m, t), ans in answers.items():
        assert ans == answers[1-r, s, m, t]
        baseline = answers[r, s, "empty" if (s, m, t) in controls else "blank", 0]
        assert ans == (baseline + sum(q.get(u, 0) for u in plan[s, m, t])) % 3
    for u in sorted(corners):
        h = next(i for i, v in enumerate(contacts(u)) if not working(v))
        v = contacts(u)[h - 1]
        for r in range(2):
            def comparison(late):
                return [panel_b[r, str(u), m, late] for m in ("empty", "fill")]
            vacant, full = comparison(0)
            assert {j for j in b if vacant[j] != full[j]} == {v}
            assert len(full[v]) == 2 and vacant[v] == full[v][::-1]
            assert full[v][0] >= 3 > full[v][1]
            x, y = comparison(1)
            assert x == y and x[v] == full[v]
            assert answers[r, str(u), "empty", 1] != answers[r, str(u), "fill", 1]
        print("Timing control", u, v, "credits 0 and 1, tied with late permission")
    print("Guide", {m: answers[0, "guide", m, 0] for m in menus})
    print("Separate readings", dict(sorted(counts.items())))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(load(HERE / "books.json.gz"))
