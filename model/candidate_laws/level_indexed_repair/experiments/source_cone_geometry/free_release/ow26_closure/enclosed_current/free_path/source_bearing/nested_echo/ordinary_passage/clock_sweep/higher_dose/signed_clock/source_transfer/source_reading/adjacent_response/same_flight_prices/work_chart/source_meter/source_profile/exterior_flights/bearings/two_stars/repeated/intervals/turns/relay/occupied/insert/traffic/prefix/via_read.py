"""Which passive receipt reports can distinguish the matched forks at 16?"""
from collections import defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
SAMPLES = {75: ("via75", "99d912bcf54d7fb7b81567defdc7c01bf381d9c033c026c0924e40746467bbf8"),
           79: ("via", "4763e3383ecd18ec259ea1b12df39cbddcf742fe4b2d62372248eb4c474b9dad")}


def past(row, roster):
    # Per receiver, keep the latest post-cut credit of every possible
    # reporter and the set of opening records that could carry older marks.
    sends = defaultdict(list)
    for s, word in row["words"].items():
        for i, op in enumerate(bytes.fromhex(word), 1):
            if op < 3:
                sends[int(s), roster[s][0][op]].append(i)
    words = {int(s): bytes.fromhex(w) for s, w in row["words"].items()}
    end = row["after"]["16"]
    assert words[16][end-3:end+2] == bytes([3, 4, 5, 1, 2])
    results = []
    for target in (end-2, end-1, end):
        reached = {}
        todo = [(16, target)]
        while todo:
            u, n = todo.pop()
            if reached.get(u, 0) >= n:
                continue
            reached[u] = n
            for slot, v in enumerate(roster[str(u)][1], 3):
                k = words[u][:n].count(slot)
                if k:
                    todo.append((v, sends[v, u][k-1]))
        results.append({u: sum(c >= 3 for c in words[u][:n]) for u, n in reached.items()})
    return results


def check():
    old = R["load"](HERE.parent / "books.json.gz", R["T"]["DIGEST"])
    data = R["load"](HERE / "replies.json.gz", R["DIGEST"])
    samples = {u: R["load"](HERE / (s+".json.gz"), digest)
               for u, (s, digest) in SAMPLES.items()}
    a, b = data.values()
    assert a == b
    p, q = old.values()
    assert set(data) == set(old) and all(set(v) == set(old) for v in samples.values())
    assert p["roster"] == q["roster"]
    differences = {8: {54: (13, 15), 52: (25, 23), 75: (10, 11)},
                   14: {54: (26, 27), 52: (40, 38)},
                   60: {54: (124, 125), 52: (160, 158)}}
    checked = 0
    for e, j in product((0, 1), (8, 14, 60)):
        keys = (f"{e}/{j}/1/0", f"{e}/{j}/0/{1+int(j == 60)}")
        rows = [a["arms"][k] for k in keys]
        left, right = [past(row, p["roster"]) for row in rows]
        stop = rows[0]["after"]["16"] + 2
        assert rows[0]["words"]["16"][:2*stop] == rows[1]["words"]["16"][:2*stop]
        for i, (r, s) in enumerate(zip(left, right, strict=True)):
            assert r.keys() == s.keys()
            diff = {u: (r[u], s[u]) for u in r if r[u] != s[u]}
            assert diff == (differences[j] if i == 2 else {})
        for name in old:
            for u, sample in samples.items():
                for k, counts in zip(keys, (left, right), strict=True):
                    event = sample[name][k]
                    assert event["clock"]["credit"] == 85+3*(j+1)+e
                    assert event["latestForeignCredit"] == old[name]["opening"][str(u)][2]+counts[-1][u]
                    checked += 1
    assert checked == 48
    return checked


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
