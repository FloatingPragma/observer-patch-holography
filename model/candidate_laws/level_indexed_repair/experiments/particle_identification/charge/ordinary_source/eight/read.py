"""Pair the working words, including the exact ready doors and original local credits."""

from collections import Counter, deque
from functools import cache
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
GRID = run_path(str(HERE.parents[2] / "levels.py"))
TRIPLE = {5: (4544, 4385, 8384, 4390), 202: (33358363, 33358366, 33358361, 33358365)}


@cache
def contacts(level, u):
    return [GRID["door"](level, u, i)[0] for i in range(3)]


def opening(level):
    a, u, b, ground = TRIPLE[level]
    others = [v for v in contacts(level, a) if v != u]
    starts = [v for w in others for v in contacts(level, w) if v != a]
    used = {a, u, b, *others, *starts}
    prescribed = {
        a: (contacts(level, a).index(u) + 1) % 3,
        u: contacts(level, u).index(ground),
    }
    for w in others:
        prescribed[w] = (contacts(level, w).index(a) + 1) % 3
    order = {
        202: (33358359, 33358351, 33358451, 33358437),
        5: (8224, 4166, 4546, 4548),
    }[level]
    assert set(starts) == set(order)
    for start in order:
        previous = {start: None}
        queue = deque([start])
        while queue:
            v = queue.popleft()
            if GRID["drains"](level, v):
                break
            for w in contacts(level, v):
                if w not in used and w not in previous:
                    previous[w] = v
                    queue.append(w)
        else:
            raise AssertionError("Missing physical collector")
        used.add(v)
        while previous[v] is not None:
            w = previous[v]
            assert w not in prescribed
            prescribed[w] = contacts(level, w).index(v)
            used.add(w)
            v = w
    return prescribed


def finite():
    # With other arrivals removed, a working neighbour still returns at
    # least floor(n/3) out of any n inputs to an initially resident pocket.
    # Enumerate the only A issue counts possible if u never pays B.
    for initial in range(3):
        for issued in range(6, 9):
            ap = [0, 0, 0]
            for i in range(issued):
                ap[(initial + i) % 3] += 1
            for index in range(3):
                if ap[index] <= 2:
                    assert ap[index] == 2
                    other = [ap[i] for i in range(3) if i != index]
                    returns = 1 + sum(s // 3 for s in other)
                    assert 6 + returns > issued


def read(level, row, initial, sharp):
    a, u, b, ground = TRIPLE[level]
    assert contacts(level, u) == [a, ground, b]
    assert all(not GRID["drains"](level, v) for v in (*contacts(level, a), a, u, b))
    assert GRID["drains"](level, ground)
    assert all(a in contacts(level, v) for v in contacts(level, a))
    last = {}
    matches = []
    triples = []
    for shot, entries in enumerate(row["shots"], 1):
        words = {int(v): bytes.fromhex(s[3]) for v, s in entries.items()}
        base = {int(v): (d, c) for v, (h, d, c, w) in entries.items()}
        hands = {int(v): s[0] for v, s in entries.items()}
        for v, h in hands.items():
            if v in last:
                assert (h, *base[v]) == last[v]
            elif initial is not None:
                assert (h, *base[v]) == (initial.get(v, 0), 0, 0)
        used, debits, credits = Counter(), Counter(), Counter()
        path = [a]
        u_to_b = None
        while not GRID["drains"](level, path[-1]):
            p = path[-1]
            op = words[p][used[p]]
            k = op % 8
            assert k == (hands[p] + debits[p]) % 3
            v = contacts(level, p)[k]
            used[p] += 1
            debits[p] += 1
            if not GRID["drains"](level, v):
                ink = words[v][used[v]]
                active = sorted(
                    (w for w in contacts(level, v) if not GRID["drains"](level, w)),
                    reverse=(level == 202),
                )
                assert ink == op - k + 3 + active.index(p)
                used[v] += 1
                credits[v] += 1
                if (p, v) == (u, b) and u_to_b is None:
                    u_to_b = (
                        len(path),
                        base[u][0] + debits[u],
                        base[b][1] + credits[b],
                    )
            path.append(v)
        assert set(words) == set(used) and all(len(words[v]) == used[v] for v in used)
        assert all(debits[v] - credits[v] == int(v == a) for v in words)
        for p in words:
            last[p] = (
                (hands[p] + debits[p]) % 3,
                base[p][0] + debits[p],
                base[p][1] + credits[p],
            )
        if u_to_b:
            matches.append((shot, *u_to_b))
        if {a, u, b}.issubset(path):
            triples.append(shot)
        if sharp and shot <= 5:
            assert not {a, u, b}.issubset(path)
        if sharp and shot == 6:
            assert path[:3] == [a, u, b]
    assert len(row["shots"]) == 8 and min(x[0] for x in matches) <= 6
    if sharp:
        assert triples[0] == matches[0][0] == 6
    print(
        level,
        "first u→B witnesses (grant, contact, payer issue, recipient credit):",
        matches,
    )
    return matches


def main():
    records = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(records) == {"5/ordinary", "5/sixth", "202/zero", "202/sixth"}
    calibration = run_path(str(HERE.parent / "read.py"))
    q = calibration["METER"]["weights"]()
    assert [calibration["vector"](q, v) for v in TRIPLE[5][:3]] == [
        (2, 0),
        (0, 1),
        (1, 0),
    ]
    prior = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    finite()
    for name, row in records.items():
        level, kind = name.split("/")
        level = int(level)
        assert row["opening_issues"] == (
            prior["opening_issues"] if kind == "ordinary" else 0
        )
        initial = (
            None if kind == "ordinary" else opening(level) if kind == "sixth" else {}
        )
        print(name)
        read(level, row, initial, kind == "sixth")


if __name__ == "__main__":
    assert __debug__
    main()
