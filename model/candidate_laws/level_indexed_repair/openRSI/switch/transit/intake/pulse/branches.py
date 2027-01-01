"""Count matched payments and actual relay receipts in fourteen q97 books."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "compare.py"))
R, S = C["R"], C["S"]
INTERVALS = (15, 18, 21, 30)


def extra(reference):
    """Include every surplus purchase, even if 110's later entries differ."""
    raw = decompress((HERE.parent / "all.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "d84328c36a58afff915c638785afb59e3a35c1809920f049f27cb71aa34cc4e4"
    )
    cases = json.loads(raw)
    assert set(map(int, cases)) == set(C["BUYERS"])
    _, row = reference
    for buyer in C["BUYERS"]:
        record = cases[str(buyer)]
        roster = {int(k): v for k, v in row["roster"].items()}
        start = row["start"].copy()
        for x, (doors, inputs, opening) in record["extra"].items():
            assert x not in start
            start[x] = opening
            roster[int(x)] = [doors, inputs]
        grants = dict.fromkeys(C["BUYERS"], 7)
        grants[46] -= 1
        grants[14] += 1
        grants[buyer] += 1
        trial = dict(record, opening={v: start[v][2:] for v in record["words"]})
        tape = S["settle"](roster, row["sink"], trial, grants)
        assert len(tape) == 242 and trial["loss"] == 5
        words = {v: S["answer"](v, t, roster) for v, t in tape.items()}
        yield str(buyer), (words, row | {"start": start})


def panels():
    for name, digest in (
        ("source", "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"),
        (
            "listener",
            "bc07894a9859948aa952ee97e005210f9cc8ecfc1738e63f0a5214dfaa78dd9c",
        ),
    ):
        assert (
            sha256((R["LOOPS"] / (name + ".json.gz")).read_bytes()).hexdigest()
            == digest
        )
    purchases = list(R["H"]["panels"]())
    a, b = purchases[2:4]
    return {"A": a, "B": b, **dict(extra(a))}


def ordinal_edges(words, rc, pre):
    """Map each pair of closes to the matching directed ordinal after the cut."""
    paid = {}
    got = {}
    labels = {e: k for k, e in rc.items()}
    for v, word in words.items():
        count = Counter()
        close = None
        for i, (inc, u) in enumerate(word):
            count[inc, u] += 1
            j = count[inc, u]
            if inc:
                close = i
                end = i
                while end + 1 < len(word) and word[end + 1][0]:
                    end += 1
                if (v, end) in labels:
                    got[u, v, j] = labels[v, end], (v, i)
            elif close is not None and i <= close + 3 and (v, close) in labels:
                paid[v, u, j] = labels[v, close], (v, i)
    links = {}
    for u, v, j in paid.keys() & got.keys():
        a, x = paid[u, v, j]
        b, y = got[u, v, j]
        assert x in pre[y] and (a, b) not in links
        links[a, b] = j
    return links


def routes(links, a, b):
    """All forward payments from a close through first services to another close."""
    following = defaultdict(list)
    back = defaultdict(list)
    for u, v in links:
        following[u].append(v)
        back[v].append(u)
    needed = R["reached"](back, b)
    todo = [(a,)]
    found = []
    while todo:
        p = todo.pop()
        if p[-1] == b:
            found.append(p)
            continue
        for t in following[p[-1]]:
            if t not in needed:
                continue
            assert t not in p
            todo.append((*p, t))
    return sorted(found)


def inside(pre, succ, start, end):
    interval = R["reached"](pre, end) & R["reached"](succ, start)
    counts = Counter(
        (u, v)
        for u, i in interval
        for v, j in succ[u, i]
        if u != v and (v, j) in interval
    )
    return sum(min(n, counts[v, u]) for (u, v), n in counts.items() if u < v)


def relay(words, pre, succ, start, end):
    """Receive from 110, count inclusively through the next payment back."""
    assert words[110][start[1] + 1] == (0, 79)
    ((_, first),) = [e for e in succ[110, start[1] + 1] if e[0] == 79]
    ((_, last),) = [e for e in pre[end] if e[0] == 79]
    part = words[79][first : last + 1]
    assert part[0] == (1, 110) and part[-1] == (0, 110) and (0, 110) not in part[:-1]
    return sum(inc for inc, _ in part)


def register(label, panel):
    words, row = panel
    pre, succ, rc, edges = C["register"](panel)
    links = ordinal_edges(words, rc, pre)
    assert set(edges) == {(rc[a], rc[b]) for a, b in links}
    unusual = label == "29"
    observed = []
    for n in INTERVALS:
        a, b = (110, n), (110, n + 1)
        paths = routes(links, a, b)
        sizes = {len(p) - 1 for p in paths}
        assert len(sizes) == 1
        observed.append(
            (
                relay(words, pre, succ, rc[a], rc[b]),
                inside(pre, succ, rc[a], rc[b]),
                sizes.pop(),
                len(paths),
            )
        )
        if n == 18 and unusual:
            left = ((110, 18), (79, 30), (52, 51), (33, 74), (54, 57))
            right = ((108, 26), (79, 32), (110, 19))
            assert paths == [
                left + ((33, 76), (52, 52), (79, 31)) + right,
                left + ((75, 66), (54, 58), (81, 35)) + right,
            ]
            assert [[links[x, y] for x, y in pairwise(p)] for p in paths] == [
                [3, 4, 5, 8, 7, 8, 6, 4, 4, 5],
                [3, 4, 5, 8, 7, 9, 7, 5, 4, 5],
            ]
            # Delete only the observed link from 81. The other path survives.
            minus = links.copy()
            del minus[(81, 35), (108, 26)]
            assert routes(minus, a, b) == paths[:1]
        if n == 21 and unusual:
            assert paths == [((110, 21), (79, 34), (108, 28), (79, 36), (110, 22))]
            assert [links[x, y] for x, y in pairwise(paths[0])] == [4, 5, 5, 6]
            assert words[79][28:33] == ((1, 110), (0, 108), (1, 52), (1, 108), (0, 110))
        if n == 21 and not unusual:
            assert paths == [((110, 21), (79, 35), (110, 22))]
    assert observed == [
        (3, 3, 6, 1),
        (3, 6, 10, 2) if unusual else (3, 4, 8, 1),
        (3, 2, 4, 1) if unusual else (1, 1, 2, 1),
        (2, 2, 4, 1),
    ]
    # Same relay record for Y. The additional arrival at 108 precedes its reply.
    assert words[79][20:26] == (
        (1, 110),
        (0, 52),
        (1, 52),
        (0, 108),
        (1, 108),
        (0, 110),
    )
    assert words[108][19] == ((1, 81) if unusual else (0, 79))
    assert (108, 19) in R["reached"](pre, rc[110, 19])
    # Count earlier receipts that can reach 110 by the start of X.
    past = R["reached"](pre, rc[110, 15])
    assert [
        row["start"][str(u)][0] + sum(words[v][j][0] for v, j in past if v == u)
        for u in (75, 108)
    ] == ([48, 17] if unusual else [45, 16])


def main():
    all_cases = panels()
    assert len(all_cases) == 14
    for label, panel in all_cases.items():
        assert panel[0][110][:22] == all_cases["A"][0][110][:22]
        register(label, panel)
    print(
        "14 purchases. Every relay count, contact pair, signed route and earlier mark checked."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
