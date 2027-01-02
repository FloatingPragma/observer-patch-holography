"""Read the third release of 2018 on Level 5. --rerun needs the native engine."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "timing.py"))
A, R, Q = (T[name] for name in ("A", "R", "Q"))
PLAN = "632bb36d792c4c6018bc1acb20e707aee35a0a54b853b2c22abd1e3118490780"
FILE = HERE / "third.json.gz"
DIGEST = "1d9f288872f99fc75f834bea0d230341b5e723ff0c01fb0a9bdd69442edb7642"
FORECAST = "06aa6d01b82cb58aabc3d2d8d0ac2a741de443b7e3be6d6b4592aa66a9d82d6d"
MORE = HERE / "detour.json.gz"
FUNDING = (0, 1)


def acquire(rows, chart, readers, rings, sites):
    src = run_path(str(A["A"]["LAB"]["LAB"] / "acquire.py"))
    kernel = src["PRICE"]["K"]
    roles = A["roles"](readers, rings, chart)
    result = []
    extra = []
    u, _, p, _ = readers[1]
    slot = 3 + chart[u][1].index(p)
    for n, scan, key, state, stops in rows:
        b, nodes, _ = src["prepare"](
            n, bool(scan), chart, sites, rings, key, src["SP"]["RIG"]["TABLE"]
        )
        assert state == [
            [int(b.stock[nodes[x]]), int(b.hand[nodes[x]])] for x in sorted(chart)
        ]
        start = b.credit + b.debit

        def page(x):
            return b.words(nodes[x])[start[nodes[x]] :].tobytes()

        while page(u).count(slot) < 3:
            assert not b.settled
            b.advance(limit=1, reverse=bool(scan))
        assert [len(page(x)) for x in sorted(chart)] == stops[2][0]
        branch = A["branch"](kernel, b, nodes, scan, roles, FUNDING, single_steps=40)
        extra.append(branch[0][32:])
        del branch[0][32:]
        result.append([scan, key, [page(x).hex() for x in sorted(chart)], branch])
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    assert raw == decompress(FILE.read_bytes())
    raw = json.dumps(extra, sort_keys=True, separators=(",", ":")).encode()
    assert raw == decompress(MORE.read_bytes())


def main():
    assert sha256((HERE / "DATE_PLAN.md").read_bytes()).hexdigest() == PLAN
    assert sha256((HERE / "RETURN_PLAN.md").read_bytes()).hexdigest() == FORECAST
    rows = [r for r in A["openings"]() if r[0] == 5]
    assert len(rows) == 128
    _, readers, rings, chart, sites = Q["LAB"]["layout"](5)
    if sys.argv[1:]:
        acquire(rows, chart, readers, rings, sites)
    raw = decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    extra = decompress(MORE.read_bytes())
    assert sha256(extra).hexdigest() == (
        "14933a0d56244354ee0afb29f9869c20be9ba7a130d884345bef09e508226f13"
    )
    check(rows, json.loads(raw), readers, rings, chart, json.loads(extra))


def check(rows, data, readers, rings, chart, extra):
    free = Q["load"]()
    blank, _ = Q["validate_release"](chart, rings, "---", free["5/0"]["---"])
    roles = A["roles"](readers, rings, chart)
    model = T["T"]["calibrate"](chart, readers, blank)
    layout = readers, rings, chart, roles, model
    u, c, p, s = readers[2]
    assert (u, c, p, s) == (2018, 2041, 1973, 2023)
    assert roles[1] == (2046, u, 2020)
    clients = [v for _, a, b in roles for v in (a, b)]
    counts = Counter()
    stats = Counter()
    for row, (scan, key, words, (steps, purchase)), tail in zip(
        rows, data, extra, strict=True
    ):
        n, rev, launch, initial, stops = row
        assert (n, rev, launch) == (5, scan, key) and len(steps) == 32
        control, _ = Q["validate_release"](chart, rings, key, free[f"5/{scan}"][key])
        pages = dict(zip(sorted(chart), map(bytes.fromhex, words), strict=True))
        assert R["T"]["CHECK"](chart, control, stops[2][0], readers[1], 3) == pages
        start = dict(zip(sorted(chart), initial, strict=True))
        opening = {w: R["at_cut"](pages[w], start[w]) for w in clients}
        i = len(T["journal"](pages[u])[1])
        assert i == 5
        frames = [R["frame"](chart, step) for step in steps]
        bills, _ = R["pay"](chart, clients, opening, frames[:4], purchase)
        assert bills[2020] == 1
        for frame in frames:
            for x, word in frame.items():
                pages[x] += word
        assert len(T["journal"](pages[u])[1]) == i + 15 and len(tail) == 8
        for step in tail:
            for x, word in R["frame"](chart, step).items():
                pages[x] += word
        dates, strict, upper, r = T["clocks"](layout, pages, control, FUNDING, i)
        # A return through S or P uses only histories at the issuing
        # endpoints and the matched payer at U. The companion's arrival at
        # the destination is held out of the sum.
        groups = T["journal"](pages[u])[1]
        assert len(groups) == i + 17
        for n in range(15):
            w = (s, p)[n % 2]
            a = r[u, i + n, w]
            assert r[w, a, u] == i + n + 1

        def arrivals(x, index):
            return {chart[x][1][k] for k in T["journal"](pages[x])[1][index - 1]}

        assert arrivals(p, 19) == {u, 1974}
        assert arrivals(p, 21) == {u}
        assert (p, 21, u) not in r
        assert arrivals(p, 22) == {1974, 1978}

        def path(*points):
            for (x, j), (y, k) in zip(points, points[1:]):
                assert x not in {2046, c} and r[x, j, y] == k
                assert dates[y, k] - dates[x, j] == 1
            return len(points) - 1

        direct = path((u, 20), (p, 21), (1978, 21), (p, 22), (u, 21))
        short = path((p, 22), (u, 21))
        long = path((p, 22), (1974, 21), (1969, 21), (1974, 22), (p, 24), (u, 22))
        expected = [*range(2, 31, 2), 30 + direct, 30 + direct + long - short]
        assert expected[-2:] == [34, 38]
        assert [dates[u, a] - dates[u, i] for a in range(6, 23)] == expected
        observed = [arrivals(u, x) for x in range(6, 23)]
        assert observed[:15] == [{c, s}, {p}] * 7 + [{c, s}]
        assert observed[15:] == [{p, c, s}] * 2
        for j, (q, payers) in enumerate(zip(expected, observed, strict=True), 1):
            assert q % 2 == 0
            phase = q // 2 % 2
            seen = c in payers
            counts["dated hits"] += phase == seen
            counts["ordinal hits"] += j % 2 == seen
            if j <= 15:
                # The original schedule forecast two doubled gaps, not
                # the actual direct returns at both intakes.
                initial_date = 2 * j + 2 * max(j - 13, 0)
                counts["initial dates"] += initial_date == q
                counts["initial hits"] += initial_date // 2 % 2 == seen
            else:
                counts["new hits"] += phase == seen
                counts["new ordinal hits"] += j % 2 == seen

        # If waits can change with sender history, even the graph
        # granting every unchanged time and every same-burst tie
        # disconnects these dates. Require the result in each trial.
        for graph in (strict, upper):
            origin, before, first, second = (
                graph.root((u, t)) for t in (i, 20, 21, 22)
            )
            assert first != second
            assert {first, second}.isdisjoint({origin, before})
            stats[graph is strict] += origin == before
    assert stats == {True: 16, False: 16}
    assert counts == {
        "dated hits": 2176,
        "ordinal hits": 2048,
        "initial dates": 1664,
        "initial hits": 1792,
        "new hits": 256,
        "new ordinal hits": 128,
    }
    print("Third release, including repeated scan", dict(counts))
    print("Last normal intake tied to start under unchanged histories", stats[True])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--rerun"]):
        raise SystemExit("Enable assertions. --rerun uses the native engine.")
    main()
