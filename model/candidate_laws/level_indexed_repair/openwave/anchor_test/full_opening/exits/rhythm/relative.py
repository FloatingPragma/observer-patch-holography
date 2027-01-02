"""Compare two pairs of receipts without a launch index or second clock."""

from collections import Counter
from gzip import decompress
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "cycles.py"))
R = C["R"]
X = R["X"]
MIRROR = str.maketrans("ab", "ba")
TEMPLATES = ("D--a-b-a-b-", "D--D--a-b-", "D--a-b-b-a-")


def words(q, priority):
    base = TEMPLATES[q].replace("D", priority)
    assert len(base) == 12 and base.count("a") == base.count("b") == 3
    return {base[i:] + base[:i] for i in range(12)}


def signs(w):
    return "".join("-" if x == "-" else "+" for x in w)


def dictionary():
    # The same reader will be used in both priorities and with names interchanged.
    bank = [
        {
            w[:11]
            for p in ("ab", "ba")
            for part in words(q, p)
            for w in (part, part.translate(MIRROR))
        }
        for q in range(3)
    ]
    assert all(a.isdisjoint(b) for a, b in combinations(bank, 2))
    assert all("-ab--a-b-a" in {w[:10] for w in words(q, "ab")} for q in (0, 1))
    assert {signs(w) for w in words(0, "ab")} == {signs(w) for w in words(2, "ab")}
    return {w: q for q, group in enumerate(bank) for w in group}


def compare(word):
    # Begin at a double credit and keep just the isolated payers before the next one.
    i = next(j for j in range(12) if word[j] != "-" and word[j + 1] != "-")
    gap = next(j for j in range(2, 13) if word[i + j] != "-" and word[i + j + 1] != "-")
    if gap != 12:
        assert gap in (4, 8)
        return 1
    left = word[i + 4 : i + 8 : 2]
    right = word[i + 8 : i + 12 : 2]
    assert sorted(left) == sorted(right) == ["a", "b"]
    return 0 if left == right else 2


def cycles():
    _, _, cold, _ = R["archive"]()[0]
    slots, h, _ = X["initial"](1744, False, cold)
    prices = R["prices"](h, slots)
    graph = C["census"](h, slots)
    assert len(graph) == 4363
    # A state is on one of the proved fourteen-visit cycles iff it returns at fourteen.
    seen = Counter()
    for key in graph:
        path = []
        state = key
        for _ in range(14):
            path.append(state)
            state = graph[state][0]
        if state != key:
            continue
        label = key[-2]
        for priority in ("ab", "ba"):
            word = ""
            for st in path:
                # 21 and 25 are the only working doors into 32.
                senders = ""
                if st[0] == 1:
                    for u, name in zip((21, 25), "ab"):
                        for i in range(min(3, st[2][u])):
                            if C["D"][u][(st[1][u] + i) % 3] == 32:
                                senders += name
                paid = graph[st][1][0]
                assert paid.count("+") == len(senders)
                word += (
                    paid
                    if not senders
                    else (priority if len(senders) == 2 else senders)
                )
            assert word in words(prices[label], priority)
            assert compare(word * 3) == prices[label]
            seen[label] += 1
    assert sum(seen.values()) == 196
    return seen


def samples():
    for seed, flip, cold, runs in R["archive"]():
        slots, h, _ = X["initial"](seed, flip, cold)
        for (n, k, p, (x, y)), (_, _, pages, _) in runs:
            label = p + ("A" if x else "") + ("B" if y else "")
            yield seed, slots, h, k, label, pages, 12 * (n - 8)
    raw = decompress((HERE / "arrivals.json.gz").read_bytes())
    for flip, cold, runs in json.loads(raw):
        slots, h, _ = X["initial"](1744, flip, cold)
        for (_, k, p, (x, y)), (_, _, pages, _) in runs:
            label = p + ("A" if x else "") + ("B" if y else "")
            yield 1744, slots, h, k, label, pages, 240


def check():
    lookup = dictionary()
    assert sorted(u for u, row in enumerate(C["D"]) if 32 in row) == [21, 25]
    census = cycles()
    summary = Counter()
    ctrl = Counter()
    for seed, s, h, k, label, pages, i in samples():
        letters = {251 + s[32].index(v): a for v, a in zip((21, 25), "ab")}
        w = "".join(
            letters[j] if j >= 251 else "-"
            for j in bytes.fromhex(pages["32"])[i : i + 48]
        )
        assert len(w) == 48
        answers = [lookup.get(w[j : j + 11]) for j in range(38)]
        if seed == 519:
            if k == 2:
                ctrl["519", label, tuple(dict.fromkeys(answers))] += 1
            continue
        q = R["prices"](h, s)[label]
        if k != 2:
            ctrl["other", k, all(a == q for a in answers)] += 1
            continue
        assert answers == [q] * 38
        assert all(compare(w[j:]) == q for j in range(12))
        summary[q] += 1
    print(
        "Cycle phases and priorities",
        dict(census),
        "Records",
        dict(summary),
        "Controls",
        dict(ctrl),
    )
    assert summary == {0: 8, 1: 88, 2: 54}
    assert ctrl["other", 1, True] == 18 and ctrl["other", 1, False] == 24
    assert ctrl["other", 3, True] == 24 and ctrl["other", 3, False] == 18
    assert all(
        ctrl["519", z, (None,) if z in ("", "A") else (0,)] == 2 for z in R["SETS"]
    )
    return summary


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
