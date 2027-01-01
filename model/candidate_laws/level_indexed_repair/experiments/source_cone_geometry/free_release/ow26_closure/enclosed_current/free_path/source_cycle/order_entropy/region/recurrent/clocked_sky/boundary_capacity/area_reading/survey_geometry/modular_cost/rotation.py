"""Sum the three contact slopes when one earlier inward payment is present."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
INS = run_path(str(HERE / "inside.py"))
B = INS["B"]
F = B["F"]
DOC = HERE / "rotation.json.gz"
BEFORE, AFTER = INS["settings"](("2111", "1012"))
START = (1, 2, 2, 0)


def plans():
    panel, move, routes, states, last = B["Q"]["census"]()
    prefix = []
    at = B["U"]
    used = Counter()
    stops = []
    for order in ([0, 33, 65], [65, 33, 0]):
        path = F["prefix_to"](at, move, START)
        stops.append(len(prefix) + len(path))
        for u in path + order:
            prefix.append(u)
            used[at, u] += 1
            at = move[at][u]
    k = max(used.values()) + 1
    base = F["cycle"](move, states, prefix, [k] * 4)
    visited, _, _ = F["analyze"](base, move, routes, last)
    assert len(visited) == 216 and set(visited.values()) == {k}
    programs = [base]
    for pos in stops:
        alt = base.copy()
        alt[pos : pos + 3] = reversed(alt[pos : pos + 3])
        programs.append(alt)
    return programs, stops


def acquire():
    bank = run_path(str(HERE / "acquire.py"))["BANK"]
    data = [bank["acquire"]([*bank["F"]["WARM"], *p]) for p in plans()[0]]
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


def tags(panel, s):
    v = INS["flags"](panel, s)
    return tuple(
        int(v[0] == j) - int(v[k] == 0) for k, j in enumerate(panel["sites"]) if k
    )


def check():
    raw = gzip.decompress(DOC.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "6cda7d1a62e875a1f81bda49cb6481aa1fe3aaefaf94361eb008e371b667a8ed"
    )
    if sys.argv[1:]:
        assert acquire() == raw
    panel = B["Q"]["census"]()[0]
    assert panel["sites"] == [0, 7, 33, 65]
    arms, stops = plans()
    assert stops == [4, 10]
    records = [
        INS["read"](panel, book, arm)
        for book, arm in zip(json.loads(raw), arms, strict=True)
    ]
    base, ends, cost, doors = records[0]
    assert len(base) == 144 and len(arms[0]) == 432
    for pos, (marks, other, paid, settings), x, y in zip(
        stops, records[1:], (BEFORE, AFTER), (AFTER, BEFORE), strict=True
    ):
        assert paid == cost
        assert settings[pos - 1] == doors[pos - 1] == "1220"
        assert settings[pos + 2 :] == doors[pos + 2 :]
        assert other[:pos] == ends[:pos] and other[pos + 3 :] == ends[pos + 3 :]
        assert other[pos : pos + 3] == ends[pos : pos + 3][::-1]
        k = pos + 1
        assert ends[k] == (33, 0) and base[k] == (True, x)
        assert marks == {**base, k: (True, y)}
    assert BEFORE[1] == BEFORE[2] and AFTER[1] != AFTER[2]
    assert tags(panel, BEFORE) == (1, 0, -1)
    assert tags(panel, AFTER) == (-1, 1, 0)
    for s in (BEFORE, AFTER):
        assert 0 in INS["flags"](panel, s)[1:]
    for j in range(3):
        counts = Counter()
        for p, (own, s) in base.items():
            if ends[p] == (33, 0):
                c = int(own and 0 not in INS["flags"](panel, s)[1:])
                counts[c, tags(panel, s)[j]] += 1
        assert [counts[1, t] for t in (1, -1, 0)] == [8, 0, 16]
        assert [counts[0, t] for t in (1, -1, 0)] == (
            [40, 0, 8] if j == 1 else [4, 24, 20]
        )
    books = gzip.decompress((HERE / "budgets.json.gz").read_bytes())
    assert sha256(books).hexdigest() == B["DIGEST"]
    ranges = B["surveys"](panel, json.loads(books)[1])
    for n in range(1, 19):
        assert INS["M"]["rotate"](ranges[BEFORE, n]) == ranges[AFTER, n]
    print(
        "At (33,0) all three cuts rotate. Sum of slopes -2 log(5)/72, reversed in the control."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire to repeat the three arms.")
    check()
