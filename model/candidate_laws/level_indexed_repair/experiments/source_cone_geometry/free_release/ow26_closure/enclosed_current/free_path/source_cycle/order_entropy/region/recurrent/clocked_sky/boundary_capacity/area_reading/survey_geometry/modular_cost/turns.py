"""Reference price of a passive path and its oriented three-issue response."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "passive.py"))
B = P["B"]
ORDER = (33, 7, 65)


def sense(path):
    a, c = path[0][0], path[-1][0]
    assert len(path) == 3 and a != c
    return 1 if (ORDER.index(c) - ORDER.index(a)) % 3 == 1 else -1


def multiplicity(path):
    w = len(path)
    a, c = path[0][0], path[-1][0]
    if w == 1:
        first = 1 if c == 65 else 0
        return 12 if path[-1][1] == first else 21
    if w == 2:
        return 6
    if w == 3:
        if a == c:
            return 6
        return 3 if sense(path) == 1 else 2
    if w == 4:
        return 2
    if w == 5 and a == c:
        return 2
    return 1


def measure(panel, bank):
    # The six known warm-up paths include no open three-issue journey.
    paths = P["read_paths"](panel, bank["books"])
    warm = {
        (7, 1): ((7, 0),),
        (7, 2): ((7, 1),),
        (33, 1): ((33, 0),),
        (33, 2): ((33, 1),),
        (65, 2): ((65, 0), (0, 0), (33, 2), (0, 1), (7, 2), (0, 2), (65, 1)),
        (65, 3): ((65, 2),),
    }
    for k, v in warm.items():
        assert paths.pop(k) == v
    return Counter(paths.values())


def main():
    panel, moves, routes, states, last = B["Q"]["census"]()
    assert tuple(panel["doors"]["0"]) == ORDER
    r = Counter(routes[s, i][0] for s in states for i in panel["sites"])
    assert len(r) == 51 and sum(r.values()) == 216
    assert all(multiplicity(path) == n for path, n in r.items())
    labels = {path[-1] for path in r}
    assert len(labels) == 6 and all(
        sum(n for p, n in r.items() if p[-1] == e) == 36 for e in labels
    )
    work = B["W"]
    old = work["AREA"]["load"](work["REC"] / "work_area/books.json.gz")["2026/1"]
    assert len(states) == 54
    for state in states:
        bids = old["".join(map(str, state))]["18"]
        ruler = work["ruler"](panel, state, bids, 18)
        assert tuple(54 * ruler[pair] for pair in work["PAIRS"]) == (
            30,
            30,
            30,
            36,
            36,
            36,
        )
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "7cad6c35e6701863d2789c5a3495e2022a57662849a6bc8e21a2ad14ea93ef71"
    )
    banks = json.loads(raw)
    for arm in ("balanced", "transfer"):
        original = measure(panel, banks[arm + "/original"]["ordinary"])
        exchanged = measure(panel, banks[arm + "/exchanged"]["ordinary"])
        ratio = {i: F(1) for i in panel["sites"]}
        if arm == "transfer":
            ratio.update({7: F(3, 2), 65: F(1, 2)})
        expected = Counter({p: 4 * multiplicity(p) * ratio[p[0][0]] for p in r})
        assert original == expected == exchanged
        for name, data in (("original", original), ("exchanged", exchanged)):
            assert data.total() == 864 and set(data) <= set(r)
            for e in labels:
                rows = Counter()
                for path, n in data.items():
                    if path[-1] == e and len(path) == 3 and path[0][0] != e[0]:
                        rows[sense(path)] += n
                assert (rows[1], rows[-1]) == (
                    (12, 8)
                    if arm == "balanced"
                    else {7: (12, 4), 33: (6, 12), 65: (18, 8)}[e[0]]
                )
        print(
            arm,
            "all 51 origin-weighted predictions and all six three-issue comparisons on both orders.",
        )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No options.")
    main()
