"""Compare standard free histories with the archived fixed and full bounded meters."""

from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
PROFILE = run_path(str(HERE.parent / "profile.py"))
PI = HERE.parents[3]
UN = PI / "propagation/ordinary_front/single_issue/unprepared"


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


@cache
def peers(u):
    return tuple(PROFILE["LEVELS"]["door"](202, u, k)[0] for k in range(3))


def shortest(path, start):
    seen = {path[start]}
    layer = seen.copy()
    n = 0
    for v in path[start + 1 :]:
        layer = {w for src in layer for w in peers(src)} - seen
        if v not in layer:
            break
        seen.update(layer)
        n += 1
    return n


def main():
    names, rows, q, forms = PROFILE["study"]()
    by_home = {v: u for u, v in enumerate(names)}
    seeds = load(UN / "seeds202.json.gz")
    seeds["1477"] = load(PI / "joint/pair_line/return_scan/natural/books.json.gz")[
        "202"
    ]
    counts = Counter()
    best = {v: (0, 0, 0) for v in (-1, 0, 1)}
    starts = []
    shadow = []
    whole = []
    data = load(HERE / "books.json.gz")
    assay = run_path(str(HERE / "assay.py"))["check"]
    ids = {
        str(2 * h + lane): 2 * j + lane for j, h in enumerate(names) for lane in (0, 1)
    }
    assert set(map(int, seeds)) == set(range(1477, 1493))
    assert set(data) == {"1480", "1481", "1486", "1487", "1490"}
    for seed, entry in sorted(seeds.items()):
        steps = entry["lastWalk"]
        physical = [int(t[0]) for t in steps]
        route = [2 * by_home[u // 2] + u % 2 for u in physical]
        receipt = {}
        debit = {}
        for j, (uf, vf, op, rec, issue, got) in enumerate(steps):
            u = route[j]
            if u in debit:
                assert issue == debit[u] + 1
            debit[u] = issue
            if vf is None:
                assert j == len(steps) - 1 and rows[u][op & 7] == 6452
                continue
            v = route[j + 1]
            assert (
                int(vf) == physical[j + 1]
                and rows[u][op & 7] == v
                and peers(physical[j])[op & 7] == int(vf)
            )
            assert (
                3 <= rec & 7 < 6
                and op >> 3 == rec >> 3
                and (rec & 7) - 3 == sorted(rows[v]).index(u)
            )
            if v in receipt:
                assert got == receipt[v] + 1
            receipt[v] = got
        lengths = [shortest(physical, j) for j in range(len(steps))]
        peak = max(lengths)
        counts["working"] += len(route) - 1
        first = q[route[0]]
        starts.append(first)
        ledger = {route[0]: first} if first else {}
        previous = False
        for j, n in enumerate(lengths):
            u = route[j]
            if j:
                for t, amt in ((route[j - 1], -q[u]), (u, q[u])):
                    ledger[t] = (ledger.get(t, 0) + amt + 1) % 3 - 1
                    if not ledger[t]:
                        del ledger[t]
            assert (sum(ledger.values()) - first) % 3 == 0
            complete = bool(first and ledger == {u: first})
            counts["first-reference signed"] += int(complete and previous)
            previous = complete
            if seed in data and j == data[seed]["start"]:
                shadow.append((seed, len(ledger), ledger.get(u, 0)))
            if q[u]:
                k = 0
                while j + k + 1 < len(route) and q[route[j + k + 1]] == q[u]:
                    k += 1
                best[q[u]] = max(best[q[u]], (k, int(seed), j))
                counts["signed shortest", q[u]] = max(
                    counts["signed shortest", q[u]], min(k, n)
                )
                assert not (k >= n == peak)
            for k in range(n, -1, -1):
                if not any(forms[v] for v in route[j : j + k + 1]):
                    best[0] = max(best[0], (k, int(seed), j))
                    break
            if n >= 12:
                window = route[j : j + 13]
                counts["fast"] += 1
                counts["fast all"] += all(not forms[v] for v in window)
                counts["fast fixed"] += all(not q[v] for v in window)
                if all(not q[v] for v in window):
                    assert (seed, j, sum(bool(forms[v]) for v in window)) == (
                        "1488",
                        742,
                        6,
                    )
            ring = route[j : j + 6]
            if j + 6 < len(route) and route[j + 6] == u and len(set(ring)) == 6:
                turns = {
                    (rows[v].index(ring[(i + 1) % 6]) - rows[v].index(ring[i - 1])) % 3
                    for i, v in enumerate(ring)
                }
                assert turns in ({1}, {2})
                counts["faces"] += 1
                counts["face all"] += all(not forms[v] for v in ring)
                counts["face fixed"] += all(not q[v] for v in ring)
                assert not q[u] or any(q[v] != q[u] for v in ring)
        if not any(forms[v] for v in route):
            whole.append((int(seed), len(route) - 1, max(lengths)))
        if seed in data:
            counts["prices"] += assay(data[seed], route, steps, ids, rows, q, forms)
    assert (
        counts["working"],
        counts["fast"],
        counts["fast fixed"],
        counts["fast all"],
    ) == (10390, 23, 1, 0)
    assert (counts["faces"], counts["face fixed"], counts["face all"]) == (553, 166, 15)
    assert best == {1: (8, 1490, 1241), -1: (6, 1481, 511), 0: (10, 1486, 548)}
    assert counts["signed shortest", 1] == counts["signed shortest", -1] == 3
    assert whole == [(1487, 9, 3)]
    assert (
        starts.count(1) == 4
        and starts.count(-1) == counts["first-reference signed"] == 0
    )
    assert shadow == [
        ("1480", 67, 0),
        ("1481", 52, 0),
        ("1486", 68, 0),
        ("1487", 0, 0),
        ("1490", 122, 0),
    ]
    print(
        "10,390 unforced working transfers. Longest fixed signed runs +8 and −6 contacts."
    )
    print(
        "All-meter dark: a 10-contact geodesic, 0/23 fastest twelve-contact windows, 15/553 faces; one whole 9-contact tail."
    )
    print(
        counts["prices"],
        "next-door paid challenges checked across five ordinary tracks and their quiet standards.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
