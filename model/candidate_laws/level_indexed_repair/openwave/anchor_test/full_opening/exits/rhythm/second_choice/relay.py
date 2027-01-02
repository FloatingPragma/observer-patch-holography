"""A local reading before the next receipt at 4300. See RELAY.md."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "three_clocks.py"))
A, B, C, M = 5170, 4720, 4300, 4511

# A positive sum of off-panel cycles bounded by 199711860 (2T - 9U)
# for the short end of the high-ratio group, release 4093.
HIGH = (
    (697838048, 148, ((588, 592), (544, 548))),
    (2050572780, 4095, ((45, 49), (59, 63))),
    (123507532, 4095, ((145, 149), (59, 63))),
    (199798425, 5166, ((8, 14), (34, 40))),
    (20239116, 5166, ((244, 252), (84, 90), (134, 140))),
    (23692872, 5166, ((244, 252), (98, 124), (34, 40))),
    (40390788, 5393, ((27, 33), (187, 195))),
    (166566264, 5632, ((180, 188), (188, 194), (136, 142))),
)


def prediction(paths):
    sequence = (B, B, A, A, A, B)
    tally = Counter()
    log = {}
    for h, p in paths.items():
        hits = [i for i, v in enumerate(p) if i and v == C]
        if not hits or p[hits[0] - 1] != 4095:
            continue
        assert h not in (C, M)
        first = hits[0] + 1
        assert p[first] == M
        # The first payment C -> M has just been made. Read only M's own credit.
        mark = 316 + p[1 : first + 1].count(M)
        assert mark in (317, 319)
        forecast = sequence if mark == 317 else ()
        assert len(hits) >= 3 and first < hits[1]
        assert tuple(v for v in p[first + 1 : hits[2]] if v in (A, B)) == forecast
        # The return to C is at the same relay credit in both cases.
        assert p[hits[1] - 1] == M and p[1 : hits[1]].count(M) == 3
        if len(hits) >= 4:
            later = p[hits[2] + 1 : hits[3]]
            assert [later.count(u) for u in (A, B)] == (
                [0, 0] if mark == 317 else [3, 3]
            )
        tally[mark, len(hits)] += 1
        log[h] = mark
    assert tally == {(317, 3): 296, (317, 5): 6, (319, 3): 149, (319, 5): 16}
    # Remove the condition on C's first payer. The relay at 317 can then
    # have no third receipt at C to compare.
    missing = [h for h, p in paths.items() if p[1:].count(C) == 2]
    assert len(missing) == 17
    for h in missing:
        p = paths[h]
        i = p.index(C, 1)
        assert p[i - 1] == 4097 and p[i + 1] == M and M not in p[1 : i + 1]
    return log


def packets(paths, log):
    read = T["READ"]
    archive = read["data"]("relay_pair.json.gz", read["W"]["R"]["DIGEST"])
    panels = []
    for trials in archive:
        data = {h: {u: (s, x) for u, s, x in words} for h, words in trials}
        assert len(data) == 43
        group = {h for h, row in data.items() if row[C][1][0] == data[3892][C][1][0]}
        assert group == {h for h, row in data.items() if row[C] == data[3892][C]}
        assert Counter(log[h] for h in group) == {317: 5, 319: 16}
        assert log[3892] == 319 and log[3894] == 317 and 3894 in group
        assert data[3892][B] == data[3894][B]
        for h in group:
            p = paths[h]
            for u in (C, M):
                word, packets = data[h][u]
                assert [v[0] for v in packets] == [
                    p[i - 1] for i in range(1, len(p)) if p[i] == u
                ]
                assert len(bytes.fromhex(word)) == 2 * len(packets)
            assert [v[0] for v in data[h][M][1]].index(C) + 317 == log[h]
            assert data[h][C][1][1][0] == M
        panels.append(group)
    assert len(panels) == 2 and panels[0] == panels[1]
    return panels[0]


def bounds(books, group, log):
    def intervals(h):
        x, y, z, w, *_ = books[h][2].values()
        return [c - a for a, c in zip(x, z)], [d - c for c, d in zip(z, w)]

    # All target coefficients are at C. Check each station separately.
    u0, t0 = intervals(4093)
    sums = [[0] * 101 for _ in range(3)]
    cs = T["cycles"](books, False)
    for weight, h, arcs in HIGH:
        assert h not in group and weight > 0
        for total, row in zip(sums, cs[h, arcs]):
            for i, x in enumerate(row):
                total[i] += weight * x
    assert max(sums[0] + sums[1]) <= 0
    assert all(
        s <= 199711860 * (2 * t - 9 * u)
        for s, t, u in zip(sums[2], t0, u0, strict=True)
    )
    for h in group:
        us, ts = intervals(h)
        if log[h] == 319:
            assert us == u0 and all(t >= b for t, b in zip(ts, t0, strict=True))
        else:
            assert all(25 * t <= 66 * u for t, u in zip(ts, us, strict=True))
    cut = Fraction(17, 22)
    assert min(cut - Fraction(66, 91), Fraction(9, 11) - cut) == Fraction(1, 22)
    assert Fraction(66, 25) * 112 / 88 < Fraction(17, 5) < Fraction(9, 2) * 88 / 112


def purchase(log):
    first = run_path(str(T["SHELLS"] / "first_response.py"))
    sink, links, hand, book, paths, panel = first["inputs"]()
    seen = first["all_launches"](sink, links, hand, book, paths)
    assert set(log) == {h for h in seen if paths[h][paths[h].index(C) - 1] == 4095}
    assert set(panel) <= set(log)
    records = first["load"]("first_response.json.gz", first["DIGEST"])
    assert [rev for rev, _, _ in records] == [False, True]
    for rev, trials, _ in records:
        entries = dict(trials)
        slots = sorted(T["READ"]["links"][C], reverse=rev)
        for h, mark in log.items():
            a, b, c = bytes.fromhex(entries[h])
            assert 251 <= a <= 253 and slots[a - 251] == 4095 and b == 249
            assert c == 250 if mark == 317 else c == 251 + slots.index(M)


def directed(paths, books, group, log):
    # Within a comparison both releases must use the same positive prices.
    def steps(h):
        p = paths[h]
        a, _, b, c, *_ = books[h][2]
        return tuple(
            Counter(zip(p[i:j], p[i + 1 : j + 1], strict=True))
            for i, j in [(a, b), (b, c)]
        )

    def ratio(counts, expensive):
        u, t = [
            sum(n * (10000 if edge in expensive else 1) for edge, n in s.items())
            for s in counts
        ]
        return Fraction(t, u)

    low = [steps(h) for h in group if log[h] == 317]
    high = [steps(h) for h in group if log[h] == 319]
    forced = 0
    for small in low:
        for big in high:
            assert small[0] > big[0] and ratio(small, ()) < ratio(big, ())
            if small[1] <= big[1]:
                forced += 1
            else:
                edge = next(iter(small[1] - big[1]))
                costs = {(C, M), edge}
                assert ratio(small, costs) > ratio(big, costs)
    assert forced == 12 and len(low) * len(high) == 80
    print("Fixed positive prices per directed contact", forced, "forced, 68 reversible")


def check():
    books = T["source"]()  # Rebuild and check the archive before using the paths.
    raw = decompress((T["SHELLS"] / "common_rates.json.gz").read_bytes())
    paths = {row[0]: row for row in json.loads(raw)}
    assert paths.keys() == books.keys()
    book = T["READ"]["book"]
    assert [sum(book[u][3:]) for u in (C, M)] == [370, 316]
    log = prediction(paths)
    group = packets(paths, log)
    bounds(books, group, log)
    purchase(log)
    directed(paths, books, group, log)
    print("4511 forecasts the exact order at 5170 and 4720", Counter(log.values()))
    print("4300 equal inputs", Counter(log[h] for h in group), "ratio threshold 17/5")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
