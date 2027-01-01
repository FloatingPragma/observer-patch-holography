"""Compare the clock answers with separately replayed settlements and marks."""

from collections import Counter
from itertools import combinations, groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DIST = HERE.parents[1] / "disturbed"
O = run_path(str(DIST / "offset/test_offset.py"))
T = run_path(str(HERE.parent / "read.py"))
CLOCK = run_path(str(HERE / "clock.py"))
SAMPLE = CLOCK["sample"]
DIGEST = "428723689db50541db10499926730af2d36f8551bc02041a9897c0fb9575a327"


def contacts(sites, chart, words, count):
    """Match P to H and F by original transfers. Keep ordinal gaps private."""
    p, h, d, s, x, f, y = sites

    def groups(u):
        w = bytes.fromhex(words[str(u)])
        return [tuple(g) for _, g in groupby(w, key=lambda j: j >= 3)]

    def incoming(u, v):
        return 3 + chart[u][1].index(v)

    pg = groups(p)
    pay = pg[: 2 * count : 2]
    intake = pg[1 : 2 * count : 2]
    assert len(intake) == len(pay) == count
    assert all(g.count(incoming(p, h)) == 1 for g in intake)
    stamps, receipts = {}, {}
    for u in (h, f):
        direct = chart[p][0].index(u)
        held = groups(u)[: 2 * count : 2]
        receipts[u] = held
        q = 0
        tags = []
        for sent, got in zip(pay, held, strict=True):
            assert sent.count(direct) == got.count(incoming(u, p)) >= 1
            q += got.count(incoming(u, p))
            tags.append(q)
        stamps[u] = tags
    fast = tuple(incoming(f, y) in g for g in receipts[f])
    return tuple(map(len, intake)), stamps[h], fast


def marks(run, chart, p, h, start, end):
    """Read the actual X numbers at H. Check each echoed H stamp separately."""
    dated = O["F"]["learned"](run, p, h, chart, start, end)
    w = bytes.fromhex(run["words"][str(h)])
    code = 3 + chart[h][1].index(p)
    q = last = 0
    found = []
    for op, m in zip((k for k in w if k >= 3), run["marks"][1], strict=True):
        q += op == code
        if m > last and start <= q <= end:
            assert op == code
            found.append((q, m))
        last = m
    assert tuple(q for q, m in found) == dated
    return found


def short(reader, lab, chart, key, kind, stats):
    sites = lab["sites"]
    p, h, d, s, x, f, y = sites
    run = lab["runs"][key]
    totals, dates, fast = contacts(sites, chart, run["words"], 104)
    i, j = (dates.index(q) for q in (41, 65))
    first, last = totals[i : i + 7], totals[j : j + 7]
    gap = dates[j] - dates[i]
    asked = []

    def answer(k):
        asked.append((k, fast[i + k]))
        return fast[i + k]

    args = SAMPLE(first), SAMPLE(last), gap
    row = reader.infer(*args, answer)
    n, nf, nh, ns = row
    assert len(asked) <= 1
    stats["asked"] += len(asked)
    price = nf + nh + ns
    shift = nh - ns
    # The first X mark at H enters only the additional forecast of mark and date.
    ((q0, m0),) = marks(run, chart, p, h, 41, 48)
    forecast = [
        (q0 + 8 * k + shift, m0 + 3 * k)
        for k in range(4, 8)
        if 81 <= q0 + 8 * k + shift <= 96
    ]

    # Unseal the command, P's elapsed count, the later marks and the purchase.
    size = 0 if kind == "control" else int(key[-1])
    doors = chart[p][0][:size]
    assert row == (j - i, *(int(u in doors) for u in (f, h, s)))
    assert price == size and n == gap - int(h in doors)
    assert len(forecast) == 2 and forecast == marks(run, chart, p, h, 81, 96)
    if size:
        before, after = [
            run["bills"][side]["requests"][0].count("1") for side in ("before", "after")
        ]
        assert after - before == price
        stats["prices"] += 1
        stats[kind] += O["V"]["replay"](lab, chart, key, second_y=kind == "added")
    else:
        stats[kind] += O["S"]["V"]["replay"](lab, chart, key)
    stats["spans"] += 1
    stats["reports"] += len(forecast)
    # Retrospective translation across other endpoints and H gaps.
    for a in range(38, 43):
        for b in range(62, 99):
            record = SAMPLE(totals[a - 1 :]), SAMPLE(totals[b - 1 :])
            other = dates[b - 1] - dates[a - 1]
            prediction = reader.infer(*record, other, lambda k: fast[a - 1 + k])
            assert prediction == (b - a, nf, nh, ns)
            stats["translated"] += 1
    return first, last, gap, asked, row, forecast


def tie(reader, p, one, three):
    """The bit exchanges the two exact answers on a real tied record."""
    assert one[:3] == three[:3] and one[5] == three[5]
    a, b, gap, asked, row, forecast = one
    expected = {
        662994: ("1232222", "2222321", 1, True),
        1728332: ("3123222", "3222232", 0, False),
    }
    c, e, k, bit = expected[p]
    assert (a, b, gap) == (tuple(map(int, c)), tuple(map(int, e)), 24)
    assert asked == [(k, bit)] and three[3] == [(k, not bit)]
    assert row == (24, 1, 0, 0) and three[4] == (23, 1, 1, 1)
    for old, other in ((one, three), (three, one)):
        assert (
            reader.infer(SAMPLE(a), SAMPLE(b), gap, lambda _: not old[3][0][1])
            == other[4]
        )
    print(p, c, e, asked, three[3], forecast)


def turns(reader, lab, chart, stats):
    """Read each stable window independently. No schedule enters phase()."""
    for key, run in lab["runs"].items():
        totals, dates, fast = contacts(lab["sites"], chart, run["record"]["words"], 128)
        windows = {}
        for t in range(24, 121, 12):
            for i in (t, t + 1):
                windows[i] = reader.phase(SAMPLE(totals[i:]), lambda k: fast[i + k])
        for i, j in combinations(windows, 2):
            n, paid = CLOCK["triples"](windows[i], windows[j])
            assert n == (j - i) % 8
            assert paid == (dates[j] - dates[i] - (j - i)) % 8
            stats["pairs"] += 1

        def delta(i):
            return tuple(
                (b - a) % 8 for a, b in zip(windows[24], windows[i], strict=True)
            )

        assert delta(25) == (1, 2)
        if key.endswith("1"):
            assert delta(36) == (5, 1)
            assert (delta(36)[0] * 2) % 8 != delta(36)[1]
            assert windows[24] == windows[120]
            stats["active"] += 1
        else:
            assert delta(36) == (4, 0)
            series = [totals[24 + i : 88 : 4] for i in range(4)]
            assert all(v == v[:2] * 8 for v in series)
            assert sum(abs(v[1] - v[0]) == 1 for v in series) == 3
            stats["passive"] += 1
        stats["turn payments"] += T["R"]["replay"](lab, chart, key)[0]


def audit():
    stats = Counter()
    data = (
        O["archive"](DIST / "single.json.gz", O["S"]["DIGEST"]),
        O["archive"](DIST / "offset/books.json.gz", O["DIGEST"]),
        O["archive"](HERE / "books.json.gz", DIGEST),
        O["archive"](HERE.parent / "books.json.gz", T["DIGEST"]),
    )
    for control, offset, added, paid in zip(*data, strict=True):
        sites = added["sites"]
        chart = {int(k): v for k, v in added["chart"].items()}
        reader = CLOCK["Reader"](sites, chart)
        reader.certify()
        seen = {}
        for lab, kind in ((control, "control"), (offset, "offset"), (added, "added")):
            assert sites == lab["sites"]
            local = {int(k): v for k, v in lab["chart"].items()}
            assert all(local[u] == chart[u] for u in sites)
            for key in lab["runs"]:
                if key[:3] in ("E30", "G43", "J33"):
                    seen[kind, key] = short(reader, lab, local, key, kind, stats)
        tie(reader, sites[0], seen["added", "E301"], seen["offset", "E303"])
        local = {int(k): v for k, v in paid["chart"].items()}
        assert sites == paid["sites"] and all(local[u] == chart[u] for u in sites)
        turns(reader, paid, local, stats)
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(audit())
