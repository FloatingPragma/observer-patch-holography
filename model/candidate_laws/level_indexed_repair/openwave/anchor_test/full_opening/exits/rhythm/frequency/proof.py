"""Check all admission times under full payouts and the two detector calibrations."""

from collections import defaultdict, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "cycles.py"))
X, R, D = C["X"], C["R"], C["D"]
step, grant = C["step"], C["grant"]
_, _, cold, _ = R["archive"]()[0]
s, h0, _ = X["initial"](1744, False, cold)


def transit(st):
    lane, h, c, i, j, label, count = st
    after, _, d = step(st)
    report = False
    e = 0
    if lane == 1:
        w = "".join(str((h[11] + a) % 3) for a in range(min(3, c[11])))
        report = "1" in w
    else:
        w = "+" * d[11]
        e = min(3, c[18])
    return after, w, e, report


def extended():
    first = deque()
    for word in R["SETS"]:
        h, _, _ = X["RUN"](D, s, h0, [34 if a == "A" else 37 for a in word])
        for lane in range(2):
            first.append(
                (
                    (lane, tuple(h), (0,) * 38, 0, 0, "".join(sorted(word)), 0),
                    0,
                    0,
                    0,
                    0,
                )
            )
    offsets = {}
    while first:
        key = first.popleft()
        if key in offsets:
            continue
        st, a, b, c, d = key
        nxt, w, e, m = transit(st)
        adv = (
            nxt,
            (a + len(w)) % 30,
            (b + e) % 12,
            (c + w.count("+")) % 15,
            (d + int(m)) % 5,
        )
        offsets[key] = (adv, w, e, m)
        first.append(adv)
        if len(st[-2]) < 2:
            first.extend(
                (grant(st, u, f), a, b, c, d) for u, f in ((34, "A"), (37, "B"))
            )
    return offsets


def cycles(g):
    visited = set()
    for key in g:
        path = []
        pos = {}
        while key not in visited and key not in pos:
            pos[key] = len(path)
            path.append(key)
            key = g[key][0]
        visited.update(path)
        if key in pos:
            yield path[pos[key] :]


def read_cycle(g, path):
    assert len(path) == 14
    key = path[0]
    name = key[0][-2]
    # Reconstruct both local instruments on five copies. Use the centre
    # cycle only, leaving enough history for both decision rules.
    post, spent, mark, ordinal = key[1:]
    word = ""
    reports = []
    for state in path * 5:
        _, z, e, m = g[state]
        assert (post % 30, spent % 12, mark % 15, ordinal % 5) == state[1:]
        if m:
            assert z.count("1") == 1
            ordinal += 1
            reports.append((post + 1 + z.index("1"), spent, mark, ordinal))
        post += len(z)
        spent += e
        mark += z.count("+")
        word += z
    a, b, c, d = key[1:]
    assert (post - a, spent - b, mark - c, ordinal - d) == (150, 60, 75, 25)
    sent = []
    for i in range(60, 90):
        if word[i - 6 : i + 1] in ("++12+++", "+20+++1"):
            issued, at, _, num = next(x for x in reports if x[0] >= a + i + 1)
            sent.append(((a + i + 1) % 30, num % 5))
    got = []
    for i in range(10, 15):
        _, t, x, num = reports[i]
        y = reports[i - 1][2]
        if x - y == 5 or (y - reports[i - 2][2], x - y) == (4, 3):
            got.append((t % 12, num % 5))
    assert sorted(k for _, k in sent) == sorted(k for _, k in got)
    assert len(sent) == len(got) == R["prices"](h0, s)[name]
    start = (-a) % 30
    phase = word[start : start + 30]
    records = sorted(((n - 1) % 5, t % 12, x % 15) for _, t, x, n in reports[10:15])
    amounts = []
    for _, _, x in records:
        if amounts and x < amounts[-1]:
            x += 15
        amounts.append(x)
    assert all(
        0 < x - y < 15 for x, y in zip(amounts, [amounts[-1] - 15] + amounts[:-1])
    )
    return (
        name,
        phase,
        tuple(t for _, t, _ in records),
        tuple(amounts),
        tuple(sorted(sent)),
        tuple(sorted(got)),
    )


def windows(w, m):
    return [(w + w)[i : i + m] for i in range(len(w))]


def solutions(table, m):
    # A choice is a set of m-letter endings. Ignore words not seen during
    # calibration. Each selected ending must fire at most once on each
    # training book. Exact cover then enforces one alert on each.
    blocked = set(windows(table[""], m))
    training = [windows(table[name], m) for name in ("A", "B", "AA", "BB")]
    index = defaultdict(list)
    for w in set().union(*training) - blocked:
        use = tuple(book.count(w) for book in training)
        if max(use) == 1:
            index[use.index(1)].append((w, use))

    def extend(free, chosen):
        if not free:
            yield tuple(sorted(chosen))
            return
        for w, use in index[min(free)]:
            support = {i for i, x in enumerate(use) if x}
            if support <= free:
                yield from extend(free - support, chosen + [w])

    yield from extend(set(range(4)), [])


def fires(line, m, choice):
    return sorted(
        (i + m - 1) % len(line) + 1
        for i, x in enumerate(windows(line, m))
        if x in choice
    )


def fit11(lines):
    stats = []
    for m in range(1, 11):

        def contexts(line):
            v = windows(line, m)
            return v[1 - m :] + v[: 1 - m] if m > 1 else v

        blank, a, b, ab = map(contexts, [lines[z] for z in ("", "A", "B", "AB")])
        bad = [
            i for i in range(30) if sorted((a[i], b[i])) != sorted((blank[i], ab[i]))
        ]
        assert bool(bad) == (m == 10)
        if m > 9:
            break
        pool = list(solutions(lines, m))
        opposite = []
        for config in pool:

            def positions(name):
                return fires(lines[name], m, config)

            one, two = positions("A"), positions("B")
            assert len(one) == len(two) == 1
            assert positions("AB") == sorted(one + two)
            if abs(one[0] - two[0]) == 15:
                opposite.append(config)
        stats.append((len(pool), len(opposite)))
        if m == 7:
            assert [x for x in opposite if len(x) <= 2] == [("++12+++", "+20+++1")]
    assert stats == [(0, 0)] * 4 + [(19, 0), (100, 0), (321, 7), (808, 18), (1735, 34)]
    return stats


def fit18(records, issues):
    # Match receipts in direct payment order, using only the first
    # five in a repeating block. All offsets are in observer units.
    base = records[""]
    assert base == (4, 6, 10, 12, 15)
    landing = issues[""]
    for name in ("A", "B", "AB"):
        assert issues[name] == landing == (1, 2, 5, 7, 10)
        assert records[name] == tuple(
            x + int((i == 0 and "B" in name) or (i == 3 and "A" in name))
            for i, x in enumerate(base)
        )

    def gaps(row):
        return "".join(
            str(x - (row[i - 1] if i else row[-1] - 15)) for i, x in enumerate(row)
        )

    lines = {k: gaps(v) for k, v in records.items()}
    assert not list(solutions(lines, 1))
    pool = list(solutions(lines, 2))
    immediate = []
    for choice in pool:
        # At the FIRST shifted direct report for each of three starts.
        if all(
            fires(lines[z], 2, choice) == [j]
            for z, j in (("A", 4), ("B", 1), ("AA", 1))
        ):
            immediate.append(choice)
    assert immediate == [("25", "35", "43")]
    assert fires(lines["AB"], 2, immediate[0]) == [1, 4]
    assert landing[3] - landing[0] == 6
    return len(pool), immediate


def verify():
    assert D[11] == [14, 18, 0]
    assert [v for v in range(38) if D[v][h0[v]] == 38] == [34, 37]
    for site in (0, 1):
        assert X["RUN"](D, s, h0, [site] * 162)[0] == h0
    g = extended()
    rows = sorted(read_cycle(g, p) for p in cycles(g))
    assert len(g) == 4363 and len(rows) == 7
    lines, issues, records = {}, {}, {}
    for name, w, a, b, x, y in rows:
        if name == "BB" and 24 not in [i for i, _ in x]:
            key = "lateBB"
        else:
            key = name
        assert key not in lines
        lines[key] = w
        issues[key] = a
        records[key] = b
        print(key or "blank", w, a, b, x, y)
    assert {
        z: tuple(t for t, _ in u)
        for z in ("", "A", "B", "AA", "AB")
        for n, w, a, b, u, v in rows
        if n == z
    } == {"": (), "A": (23,), "B": (8,), "AA": (8,), "AB": (8, 23)}
    print("Calibrations at 11", fit11(lines))
    print("Calibrations at 18", fit18(records, issues))
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
