"""Can one bit time two sequences of closes on the three menus?"""

from collections import Counter
import gzip
import json
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "increments.py"))
R, W, Z = T["R"], T["W"], T["R"]["Z"]

FOUR = ((59, 62, 4), (62, 84, 26), (73, 75, 4), (82, 84, 2))
LIMIT = {69: 85, 96: 79}


def dial(word, n):
    """Give dates relative to the first close, reading signs alone."""
    date = -2
    used = False
    issues = receipts = 0
    for i, (inc, _) in enumerate(word):
        if not inc:
            issues += 1
            continue
        n += 1
        receipts += 1
        if i + 1 < len(word) and word[i + 1][0]:
            continue
        add = not used and issues == 3 and receipts == 2
        date += 2 + 2 * int(add)
        yield n, date, add
        used = used or add
        issues = receipts = 0


def test(table, u, basis, intervals):
    first, middle, _ = R["STOPS"][u]
    if any(a not in table or b not in table for a, b, _ in intervals):
        return "open"
    unit = W["equation"]((u, first), (u, middle))
    for a, b, size in intervals:
        x = W["equation"]((u, a), (u, b))
        if W["reduce"](W["plus"](x, unit, -F(size, 4)), basis):
            return "free"
    return (
        "match"
        if all(
            4 * (table[b] - table[a]) == size * (table[middle] - table[first])
            for a, b, size in intervals
        )
        else "miss"
    )


def extra():
    source = R["R"]["N"]["R"]["LOOPS"] / "source.json.gz"
    # R["read"] checks the same opening archive before this replay.
    old = json.loads(gzip.decompress(source.read_bytes()))
    archive = R["R"]["T"]["F"]["archive"](
        HERE,
        "seventeen",
        "0d9b397058ea09bb593f4235c504e658f8f63b9f2b172bcc9741b245d738d226",
    )
    assert set(archive) == set(run_path(str(HERE / "seventeen.py"))["NAMES"])
    for k, (entry, marks) in archive.items():
        _, r = R["R"]["T"]["F"]["disclosed"]("plain/A/" + k, dict(entry, words={}), old)
        ports = {int(u): v for u, v in r["roster"].items()}
        w = {
            int(u): R["R"]["N"]["S"]["answer"](int(u), bytes.fromhex(b), ports)
            for u, b in entry["words"].items()
        }
        yield k, w, r, marks


def report(word, series, mark):
    """Read at 69, before and after the next intake. Check all steps through 85."""
    assert series[15][0] == 73 and series[16][0] in (75, 76)
    a = series[15][0]
    b = series[16][0]
    assert (mark[a - 46], mark[b - 46]) == (67, 71)
    assert mark[73 - 46 : 76 - 46] == [67, 67, 71]
    start = 0
    prev = 46
    for number, (n, d, used) in enumerate(series, 1):
        if n > 85:
            break
        j = next(
            i + 1
            for i in range(start, len(word))
            if word[i][0] and (i + 1 == len(word) or not word[i + 1][0])
        )
        assert sum(x for x, v in word[:j]) + 45 == n
        if number == 16:
            assert word[j][0] == 0
            prefix = word[: j + 1], mark[: n - 45]
        gain = mark[n - 46] - mark[prev - 46]
        assert (
            sum(1 for x, v in word[start:j] if not x) >= 2
            and n - prev >= 2
            and gain == 4
        ) == (number == 17)
        if number == 18:
            assert gain in (0, 2)
        start = j
        prev = n
    return prefix, b


def proof(name, observations, cache):
    counts = Counter()
    scores = Counter()
    varying = Counter()
    data = {}
    skipped = set()
    for k, w, r, regs in observations:
        if Z["stops"](w, r) != "111" or None in R["forward"](w, r):
            skipped.add(k)
            continue
        edges = R["include"](w, r)
        if edges is None:
            skipped.add(k)
            continue
        days = Z["existence"](w, r, [edge[:2] for edge in edges], "168", R["AREA"])
        key = tuple(sorted(edges))
        if key not in cache:
            cache[key] = W["build"](edges)
        basis = cache[key]
        counts["eligible"] += 1
        for u, end in LIMIT.items():
            assert r["start"][str(u)][0] == {69: 45, 96: 41}[u]
            series = list(dial(w[u], r["start"][str(u)][0]))
            if u == 69 and name in ("F", "P"):
                data[k] = report(w[u], series, regs["96-69"]["69"])
            origin = days[u, series[0][0]]
            table = {n: t for n, t, extra in series}
            actual = {n: days[u, n] - origin for n in table}
            proposal = (
                {n: 2 * (j + (j >= 16)) for j, n in enumerate(table)}
                if u == 69
                else table
            )
            assert all(t == actual[n] for n, t in proposal.items() if n <= end)
            if name == "F" and k == "base":
                assert (
                    next(n for n, t in proposal.items() if t != actual[n])
                    == {69: 94, 96: 83}[u]
                )
            if any(table[n] != actual[n] for n in table if n <= end):
                counts["bit miss", u] += 1
            if u == 69:
                counts["extra", series[16][0]] += 1
            spans = tuple(
                (a, b, (4 if (u, a) == (96, 64) else 2)) for a, b, _ in T["TARGETS"][u]
            )
            for tag, chosen in [(u, spans)] + ([("four", FOUR)] if u == 69 else []):
                result = test(table, u, basis, chosen)
                scores[tag, result] += 1
                if result == "miss":
                    assert tag == "four" and k in ("164", "209")
                assert test(proposal, u, basis, chosen) != "miss"
            # Ask separately whether the elapsed durations of all adjacent
            # intervals are forced. One free difference is enough to refute it.
            first, middle, last = R["STOPS"][u]
            ref = W["equation"]((u, first), (u, middle))
            anchor = series[0][0]
            if any(
                W["reduce"](
                    W["plus"](W["equation"]((u, anchor), (u, n)), ref, -F(t, 4)), basis
                )
                for n, t in proposal.items()
                if anchor < n <= end
            ):
                varying[u] += 1
    print(name, counts, scores, varying, flush=True)
    if name == "P":
        assert skipped == {"40", "63", "73", "102", "211"}
        assert len(data) == 10 and all(b == 75 for _, b in data.values())
        assert varying == {69: 10, 96: 2}
        return
    if name == "F":
        assert {k for k, (_, b) in data.items() if b == 76} == {"40", "63", "211"}
        assert data["40"][0] == data["123"][0]
        assert data["40"][1] == 76 and data["123"][1] == 75
    n = {"F": 126, "S": 128, "D": 126}[name]
    assert counts == {
        "eligible": n,
        ("bit miss", 69): 14,
        ("extra", 75): n - 3,
        ("extra", 76): 3,
    }
    assert varying == {69: n - 2, 96: n - {"F": 8, "S": 5, "D": 7}[name]}
    missing = {"F": 11, "S": 11, "D": 10}[name]
    free = {"F": 14, "S": 15, "D": 14}[name]
    free96 = 0 if name == "S" else 2
    assert scores == Counter(
        {
            ("four", "match"): n - 3 - free,
            ("four", "miss"): 2,
            ("four", "free"): free - 2,
            ("four", "open"): 3,
            (69, "match"): n - 3 - free,
            (69, "free"): free,
            (69, "open"): 3,
            (96, "match"): n - missing - free96,
            (96, "free"): free96,
            (96, "open"): missing,
        }
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cache = {}
    proof("F", R["read"](), cache)
    proof("P", extra(), cache)
    proof("S", R["R"]["books"](False), cache)
    proof("D", R["R"]["books"](True), cache)
