"""Check the route and timing forecasts when another unit goes to 54."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
V = run_path(str(HERE / "withheld.py"))
L = run_path(str(HERE / "paid.py"))
R = V["R"]
Z = V["Z"]
B = V["B"]
W = V["W"]
P = Z["P"]
AREA = V["AREA"]
STOPS = V["STOPS"]
DIGEST = "9b7017a63574444d4ab90335e85211d15277fc893004cde1c4142e3374bcc1d9"


def read():
    raw = (R["N"]["R"]["LOOPS"] / "source.json.gz").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"
    )
    source = json.loads(decompress(raw))
    rows = R["T"]["F"]["archive"](HERE, "addition", DIGEST)
    assert rows["base"][0] == R["read"]("extra")["54"][0]
    assert rows["33"][0] == R["read"]("double")["54"][0]
    for k, (entry, regs) in rows.items():
        _, r = R["T"]["F"]["disclosed"]("plain/A/" + k, dict(entry, words={}), source)
        if k == "base":
            assert (
                rows.keys()
                == run_path(str(HERE / "extra.py"))["orders"](r["start"]).keys()
            )
        ports = {int(u): v for u, v in r["roster"].items()}
        w = {
            int(u): R["N"]["S"]["answer"](int(u), bytes.fromhex(b), ports)
            for u, b in entry["words"].items()
        }
        yield k, w, r, regs


def forward(w, r):
    a, b = zip(*P["read"](w, r))
    es = W["arrows"](w, r, {96, 131})
    out = {x[1]: y[1] for x, y, i, t in es if (x[0], y[0], i, t) == (131, 96, 1, ())}
    return tuple(out.get(s) for s in b)


def judge(w, r, regs):
    inc = P["marked"](w, r, 170, 135)
    dates = [inc[i - 1][1] for i in (2, 3, 8)]
    sends = [j for j, e in enumerate(w[170]) if e == (0, 131)]
    pay = [sends[i - 1] for i in (1, 2, 6)]
    ret = [w[170].index((1, 131), s + 1) + 1 for s in pay]
    local = L["local"](w, r)[1][1]
    assert local == L["dates"](w, r, 170, ret)[1]
    stops = B["entries"](w, r, 131, tuple(y for x, y in P["read"](w, r)))
    assert L["echoes"](w, r, 170, stops)[1][1] == local
    assert [regs["170-131"]["131"][y - 24] for x, y in P["read"](w, r)] == [
        x for x, y in P["read"](w, r)
    ]
    return L["ratio"](local), forward(w, r), tuple(b - a for a, b in zip(dates, pay))


def include(w, r):
    es = W["arrows"](w, r, AREA)
    if any(
        not any(x == (u, a) and y == (v, b) for x, y, i, p in es)
        for u, v in V["OMIT"]
        for a, b in zip(STOPS[u], STOPS[v])
    ):
        return
    for u, v in V["OMIT"]:
        actual = [
            (x, y, i, p)
            for x, y, i, p in es
            if (x[0], y[0]) == (u, v) and (x[1], y[1]) in set(zip(STOPS[u], STOPS[v]))
        ]
        pattern = [(1, (98,)), (3, ()), (3, ())] if v == 69 else [(1, ())] * 3
        assert [(i, p) for x, y, i, p in actual] == pattern
    return [e for e in es if len(e[-1]) <= 1 and (e[0][0], e[1][0]) not in V["OMIT"]]


def labels(r, regs):
    for key, u, v in (("170-131", 170, 131), ("96-131", 131, 96), ("96-69", 96, 69)):
        mark = regs[key][str(v)]
        assert tuple(mark[j - r["start"][str(v)][0] - 1] for j in STOPS[v]) == STOPS[u]


def gap(i, j):
    return W["equation"]((69, i), (69, j))


def ratio(a, b):
    return W["plus"](W["plus"]({}, a, -13), b, 2)


def timing(edges):
    basis = W["build"](edges)
    a, b = V["gaps"](96)
    c, d = V["gaps"](69)
    delta = W["reduce"](W["plus"](a, c, -1), basis)
    assert delta == W["reduce"](W["plus"](d, b, -1), basis)
    flags = (
        not W["reduce"](ratio(a, b), basis),
        not W["reduce"](ratio(c, d), basis),
        not delta,
    )
    rank = V["rank"]([a, b, c, d], basis)
    assert (
        rank
        == {
            (True, True, True): 1,
            (False, False, True): 2,
            (True, False, False): 2,
            (False, True, False): 2,
            (False, False, False): 3,
        }[flags]
    )
    regular = W["reduce"](W["plus"](gap(62, 64), gap(70, 73), -1), basis)
    return flags, basis, delta, regular


def projected(edges, basis):
    # Any close absent from all retained equations has a free local date.
    times = {n for e in edges for u, n in e[:2] if u == 69}
    points = {n: W["reduce"]({(69, n): 1}, basis) for n in times}
    goals = V["remaining"](V["gaps"](69) + V["gaps"](96), basis)
    return points, goals


def minimum(samples):
    """Five fixed readings cannot give four gaps by one linear rule."""

    def direct(rows):
        return {(j, key): a for j, row in enumerate(rows) for key, a in row.items()}

    available = set.intersection(*(set(t) for t, _ in samples))
    assert len(available) == 46 and set(STOPS[69]) <= available
    columns = {i: direct(t[i] for t, _ in samples) for i in available}
    targets = {}
    for j in range(4):
        W["pivot"](direct(g[j] for _, g in samples), targets)
    assert len(targets) == 3
    points = {i: W["reduce"](v, targets) for i, v in columns.items()}
    # In the quotient by the targets every possible set of five must
    # project to at most an affine line. Check all such lines exactly.
    for i, p in points.items():
        same = set()
        slopes = defaultdict(set)
        for j, q in points.items():
            d = W["plus"](q, p, -1)
            if d:
                label = tuple(sorted((k, F(a, d[max(d)])) for k, a in d.items()))
                slopes[label].add(j)
            else:
                same.add(j)
        assert len(same) <= 3
        for group in slopes.values():
            ix = same | group
            if len(ix) >= 5:
                span = [W["plus"](columns[j], columns[i], -1) for j in ix]
                assert V["rank"](span, {}) < 4


def local_readings(k, w, r, regs, early, flags):
    """Two ways to decide what the retained equations force, on this menu."""
    a, b, c, d = [w[69][i - 1][0] for i in (30, 40, 50, 64)]
    late = w[96][145][0]
    mark = early["69"][54 - r["start"]["69"][0] - 1]
    assert mark == 70 + (k == "73")
    assert B["entries"](w, r, 69, (54, 84))[0] < 64 < B["entries"](w, r, 69, (84,))[0]
    for e in (late, mark == 71):
        assert flags == (not b and max(a, e) <= d, not b and a <= c, a <= c and e <= d)
    return (flags, (w[69], w[96], regs["96-69"]["69"], regs["96-69"]["96"]))


def minimum_samples(records):
    """Disjoint sets of coordinates are needed to distinguish five pairs."""

    def diff(i, j):
        f, x = records[str(i)]
        g, y = records[str(j)]
        assert f != g
        return {
            (t, p)
            for t, (a, b) in enumerate(zip(x, y, strict=True))
            for p, (u, v) in enumerate(zip(a, b, strict=True), 1)
            if u != v
        }

    seen = set()
    for i, j in ((178, 73), (205, 63), (160, 203), (104, 137), (164, 38)):
        trial = diff(i, j)
        assert trial and not trial.intersection(seen)
        seen.update(trial)
    assert diff(48, 73) == {(1, p) for p in (146, 147, 152, 153)}


def same_word(w, r, regs, early, basis):
    """An arbitrary duration function of a local word and mark gains fails."""
    for u, stops, leader, signs, gains, lengths in [
        (69, (73, 75, 82, 84), early, (-98, -96, -44, 44, 96), (3, 0), (4, 2)),
        (96, (69, 71, 81, 83), regs["96-69"], (-131, -71, 71, 131), (0, 0), (2, 4)),
        (
            96,
            (58, 60, 79, 81),
            regs["96-131"],
            (-131, -71, -69, 69, 71),
            (0, 0),
            (4, 2),
        ),
    ]:
        mark = leader[str(u)]
        start = r["start"][str(u)][0] + 1
        unit = V["gaps"](u)[0]
        for (i, j), length in zip((stops[:2], stops[2:]), lengths, strict=True):
            a, b = B["entries"](w, r, u, (i, j))
            assert not w[u][a][0] and not w[u][b][0]
            assert tuple(v if inc else -v for inc, v in w[u][a:b]) == signs
            assert (
                tuple(mark[h + 1 - start] - mark[h - start] for h in range(i, j))
                == gains
            )
            interval = W["equation"]((u, i), (u, j))
            assert not W["reduce"](W["plus"](interval, unit, -F(length, 4)), basis)


def main():
    early = R["T"]["F"]["archive"](
        HERE,
        "early",
        "3907b097f7302b32a67486af5037ab8415bd0382cdffa5003f30305f19b9afe8",
    )
    records = {}
    masks = Counter()
    cases = Counter()
    skipped = set()
    results = defaultdict(set)
    clocks = Counter()
    cache = {}
    exceptions = []
    no_close = set()
    for k, w, r, regs in read():
        mask = Z["stops"](w, r)
        masks[mask] += 1
        if mask != "111":
            continue
        q, c, h = judge(w, r, regs)
        assert h == (1, 1, 1)
        assert (q == F(13, 2)) == (None not in c)
        cases[q] += 1
        if None in c:
            continue
        edges = include(w, r)
        if edges is None:
            skipped.add(k)
            continue
        labels(r, regs)
        days = Z["existence"](w, r, [e[:2] for e in edges], "168", AREA)
        for u, (first, middle, last) in STOPS.items():
            assert days[u, middle] - days[u, first] == 4
            assert days[u, last] - days[u, middle] == 26
        key = tuple(sorted(edges))
        if key not in cache:
            cache[key] = timing(edges)
        flags, basis, delta, correction = cache[key]
        records[k] = local_readings(k, w, r, regs, early[k], flags)
        if k == "base":
            same_word(w, r, regs, early[k], basis)
        results[flags].add(k)
        if not all(flags):
            exceptions.append(projected(edges, basis))
        a, b, c, e, f, g = B["entries"](w, r, 69, (59, 62, 64, 70, 73, 84))
        closed = not w[69][e][0]
        assert all(not w[69][j][0] for j in (a, b, c, f, g))
        if closed:
            assert delta == correction
        else:
            no_close.add(k)
            assert w[69][e] == (1, 98)
            assert not delta and all(flags)
        u, v, z = B["entries"](w, r, 96, STOPS[96])
        clocks[
            closed, b - a, g - a, c - b - (f - e) if closed else 0, v - u, z - u
        ] += 1
    print(masks, cases, clocks, flush=True)
    assert sum(masks.values()) == 161 and masks["111"] == 148
    assert cases == {F(13, 2): 138, F(11, 2): 5, 4: 2, F(11, 4): 2, 7: 1}
    assert skipped == set("127 129 139 166 172 42 44 50 65 67 92 94".split())
    assert len(results[True, True, True]) == 112
    assert results[True, False, False] == set("123 160 205 217 23 38 61 88 90".split())
    assert results[False, True, False] == {"73"}
    assert results[False, False, True] == {"102", "137"}
    assert results[False, False, False] == {"40", "63"}
    assert clocks == {
        (True, 7, 51, 0, 9, 51): 112,
        (True, 8, 51, -1, 9, 51): 11,
        (False, 8, 51, 0, 9, 51): 2,
        (False, 7, 51, 0, 9, 51): 1,
    }
    assert no_close == {"164", "209", "211"}
    assert len(exceptions) == 14
    assert len(records) == 126 and "base" in records
    minimum_samples(records)
    minimum(exceptions)
    print("Six readings at 69 suffice. Five fixed readings fail.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
