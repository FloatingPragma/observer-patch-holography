"""Follow the unprobed current, timing the far reader without the forward circuit."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parent.parent
M = run_path(str(BASE / "read.py"))
T = run_path(str(BASE.parents[1] / "tempo/read.py"))
Q, A = M["Q"], M["A"]


def timing(model, ring, pairs, groups):
    start, passage, same, _ = model
    forward = set(zip(ring, ring[1:] + ring[:1]))
    witness, graph, bursts = (defaultdict(list) for _ in range(3))
    for (x, y, _), (i, j) in pairs.items():
        a, b = (x, i), (y, j)
        witness[a].append((b, 0, 1, 1))
        witness[b].append((a, 0, 1, -1))
        if (x, y) in forward or x == ring[4]:
            continue
        bursts[a].append(b)
        if passage(x, groups[a], y):
            graph[a].append((b, 1))
            graph[b].append((a, -1))
    for (x, _), receipts in bursts.items():
        for a, b in combinations(receipts, 2):
            if same(x, a[0], b[0]):
                graph[a].append((b, 0))
                graph[b].append((a, 0))
    # A feasible all-positive assignment even on the omitted transfers.
    assert T["Q"]["ordered"](({0: 0, 1: 1}, {}, witness, []), {}) == []
    return T["walk"](graph, start)


def follow(links, ring, i):
    path = [i]
    for x, y in zip(ring, ring[1:] + ring[:1]):
        # The issue burst immediately following the matched intake.
        i = links.get((x, i, y))
        if i is None:
            break
        path.append(i)
    return path


def test(chart, pages, reader, ring, model, m, count):
    u, c, _, h, t, y, _, _ = ring
    _, _, p, s = reader
    (clock,) = set(chart[t][1]) - set(ring)
    sent, got, groups, _ = T["A"]["ledger"](chart, pages, set(chart), 16)
    early = T["A"]["matched"](sent, got, initial=True)
    pairs = {k: v for k, v in early.items() if v[0]}
    links = {(v, i, w): j for (v, w, _), (i, j) in early.items()}
    assert len(links) == len(early)
    seed = [int(c in groups[u, i]) for i in (1, 2)]
    a, b = seed
    phase = [a, b, 1 - a, 1 - b] if a == b else seed

    dates = timing(model, ring, pairs, groups)
    assert [dates[u, i] for i in range(1, 2 * m + 3)] == list(range(0, 4 * m + 4, 2))
    marks = [i for i in range(1, 17) if clock in groups[t, i]][:m]
    assert [dates[t, i] for i in marks] == list(range(2, 4 * m, 4))
    assert all(y in groups[t, i] for i in marks)
    reverse = ring[:1] + ring[:0:-1]
    for i in range(2 * m - 1):
        # Index 0 is the initial issue before U's first intake.
        expected = phase[(i - 1) % len(phase)]
        k = i // 2
        slots = range(marks[k] + 1, marks[k + 1]) if i % 2 else [marks[k]]
        arrived = [j for j in slots if h in groups[t, j]]
        assert len(arrived) == expected
        path = follow(links, ring, i)
        if i:
            assert (p if i % 2 else s) in groups[u, i]
            assert int(c in groups[u, i]) == expected
            count["slots"] += 1
        else:
            count["initial"] += expected
        if expected:
            assert len(path) == 9 and path[4] == arrived[0] and path[8] == i + 4
            rev = follow(links, reverse, i)
            assert len(rev) - 1 in (1, 3)
            if i:
                count["forward"] += 1
                count["reverse stops after", len(rev) - 1] += 1
        else:
            assert len(path) == 1
    # Before H can distinguish paired launches at the first external mark,
    # T has the same local history, including all earlier post-release issues.
    pos = next(i for i, v in enumerate(pages[t]) if v % 8 == 3 + chart[t][1].index(clock))
    while pos and pages[t][pos - 1] % 8 >= 3:
        pos -= 1
    return pages[t][:pos], h in groups[t, marks[0]]


def check():
    raw = Q["load"]()
    archive = M["load"]("FILE", M["FIRST"])
    assert A["FOUR"][0] == (0, 0)
    sums, controls = defaultdict(Counter), defaultdict(dict)

    @cache
    def setup(n):
        _, readers, rings, chart, _ = Q["LAB"]["layout"](n)
        blank, _ = Q["validate_release"](chart, rings, "---", raw[f"{n}/0"]["---"])
        return readers, rings, chart, T["calibrate"](chart, readers, blank)

    for n, scan, key, state, marks in A["A"]["openings"]():
        readers, rings, chart, model = setup(n)
        row = raw[f"{n}/{scan}"][key]
        pages, _ = Q["validate_release"](chart, rings, key, row)
        m = len(marks)
        assert m == (6 if n == 202 else 4)
        mixer = set(key[::2]) <= set("fo")
        if mixer:
            for k, (lengths, _) in enumerate(marks, 1):
                cut = M["R"]["T"]["CHECK"](chart, pages, lengths, readers[1], k)
                saved = next(archive)
                assert saved[:4] == [n, scan, key, k]
                M["verify_frames"](saved[4][0], chart, cut, pages, True)
        count = sums["mixer" if mixer else "other", n]
        count["releases"] += 1
        prefix, answer = test(chart, pages, readers[1], rings[1], model, m, count)
        t = rings[1][4]
        launch = [x for x in row[0] if t in x[:2]]
        controls[n, scan, key[::2]][key[1]] = (
            launch, state[sorted(chart).index(t)], prefix, answer
        )
    assert next(archive, None) is None
    assert len(controls) == 64
    for cases in controls.values():
        for x, y in (("-", "f"), ("o", "b")):
            assert cases[x][:-1] == cases[y][:-1]
            assert not cases[x][-1] and cases[y][-1]
    for k, count in sorted(sums.items()):
        print(k, dict(count))
    print("Identical T prefixes, different first H coincidence:", 2 * len(controls))


if __name__ == "__main__":
    check()
