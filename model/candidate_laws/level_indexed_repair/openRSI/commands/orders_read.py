"""Independent ticket and forecast checks, standard library only."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
DIGEST = "fd62d7562e2d6a97627b335ea4e4a82bc95c1e05ab743de39044dd63156e86df"
OPENING = {1: (1, 1), 3: (0, 1), 14: (1, 0), 54: (0, 0)}
PROGRAMS = {
    "RR",
    "F",
    "FF",
    "T",
    "L",
    "J",
    "TL",
    "LT",
    "JJ",
    "TJ",
    "JT",
    "TJLJ",
    "TTTT",
    "K",
}
SITES = (2034, 2039, 2036, 1995, 1998, 1993, 2032)


def analyze(book, priority, c, p, s, ordinal):
    """Read two marks on U alone. No lab cuts, other books or gates."""
    groups = [
        (incoming, tuple(run)) for incoming, run in groupby(book, lambda q: q >= 3)
    ]
    result = []
    for source in (p, s):
        mark = priority.index(source) + 3
        hits = [j for j, (incoming, w) in enumerate(groups) if incoming and mark in w]
        if len(hits) < ordinal:
            assert source == s and ordinal == 6
            continue
        i = hits[ordinal - 1]
        assert 0 < i < len(groups) - 1 and not groups[i - 1][0] and not groups[i + 1][0]
        w = groups[i][1]
        assert w.count(mark) == 1
        result.append(int(priority.index(c) + 3 in w))
    return tuple(result)


def forecast(x, y, command):
    return {
        "R": (1 - y, 1 - x),
        "F": (1 - y, 1 - x),
        "T": (1 - y, x),
        "L": (y, 1 - x),
        "J": (y, x),
        "K": (0, 1),
    }[command]


def read(lab, chart, at, row, plan, bodies, opening, xy, passive, stats):
    cuts, hexbooks, bids = row
    assert len(cuts) == 23 + len(plan) and len(hexbooks) == len(bodies) == 14
    books = {u: bytes.fromhex(w) for u, w in zip(bodies, hexbooks, strict=True)}
    assert all(set(w) <= set(range(6)) for w in books.values())
    sites = bodies[:7]
    u, c, b, h, v, d, w = sites
    p, s = at[2045], at[1941]
    assert tuple(sites) == tuple(at[q] for q in SITES)
    assert set(bodies) == set(sites) | {z for q in sites for z in chart[q][0]}
    for q in bodies:
        if q not in sites or plan == "RR":
            assert passive[q].startswith(books[q])
    start, _ = opening[:2]
    n = {q: (0 if i % 2 else start[i // 2]) for i, q in enumerate(sites)}
    # First actual issue identifies the door, checked against the prior archive.
    hand = {q: next(i for i in passive[q] if i < 3) for q in sites}
    anchor = {
        q: next(chart[q][0].index(z) for z in sites if z in chart[q][0]) for q in sites
    }
    prev = dict.fromkeys(bodies, 0)
    snapshots = iter(cuts)

    def block():
        end = dict(zip(bodies, next(snapshots), strict=True))
        assert all(prev[q] <= end[q] <= len(books[q]) for q in bodies)
        ans = {q: books[q][prev[q] : end[q]] for q in bodies}
        prev.update(end)
        return ans

    def ticket(q, z):
        assert n[q] > 0 and chart[q][0][hand[q]] == z
        hand[q] = (hand[q] + 1) % 3
        n[q] -= 1
        stats["main debits"] += 1

    def report(x, y, *, measured=True):
        assert tuple(n[q] for q in sites) == (1 + x, 0, y, 0, 3 - y, 0, 2 - x)
        assert tuple((hand[q] - anchor[q]) % 3 for q in sites) == (
            2,
            x,
            2 * y,
            2 * y,
            0,
            1,
            x,
        )
        if measured:
            stats["complete reports"] += 1

    count = 0
    x, y = xy
    for t in range(23):
        m = t // 4 - 1
        active = 0 <= m < len(plan)
        command = plan[m] if active else "-"
        part = block()
        sent, got = Counter(), Counter()
        for q, segment in part.items():
            if q % 2 == t % 2:
                assert all(i < 3 for i in segment)
                if q in sites:
                    cap = 3
                    if t % 4 == 2:
                        if q == b and command in "TJK":
                            cap = 2
                        if q == w and command in "LJK":
                            cap = 1
                    assert len(segment) == min(n[q], cap)
                for i in segment:
                    z = chart[q][0][i]
                    if q in sites:
                        assert i == hand[q]
                        ticket(q, z)
                        count += active
                    if q in sites or z in sites:
                        sent[q, z] += 1
            else:
                assert list(segment) == sorted(set(segment))
                for i in segment:
                    assert i >= 3
                    payer = chart[q][1][i - 3]
                    if q in sites or payer in sites:
                        got[payer, q] += 1
        assert sent == got
        for (payer, z), jobs in got.items():
            if z in sites:
                n[z] += jobs
        if t < 22 and t % 2:
            assert got[p if t % 4 == 1 else s, u] == 1
        if t == 3:
            report(x, y)
        if active and t % 4 == 3:
            # Reconstruct every authorization from delivered words,
            # including the two withheld-arm negative controls.
            pulses = []
            if command in "TJ" and got[c, b]:
                pulses.extend(((b, h), (h, v)))
            if command in "LJ" and got[d, w]:
                pulses.extend(((w, c), (c, u)))
            assert got[c, b] == 1 - x and got[d, w] == y
            if command in "JK":
                report(0, 1, measured=False)
                assert len(part[b]) == 1 - x and len(part[w]) == 1 + y
                stats["before replies"] += 1
            arrived = block()
            projection = {q: bytearray() for q in bodies}
            for payer, z in pulses:
                projection[payer].append(hand[payer])
                ticket(payer, z)
                projection[z].append(3 + chart[z][1].index(payer))
                n[z] += 1
                count += 1
                stats["immediate payments"] += 1
            assert projection == arrived
            x, y = forecast(x, y, command)
            report(x, y)
            if m == len(plan) - 1:
                for q, offer in zip(sites, bids, strict=True):
                    assert 12 - lab["BILL"](q, chart, offer) == n[q]
                    assert bytes.fromhex(offer[1][str(q)])[0] == hand[q]
                    stats["bids"] += 1
    assert all(prev[q] == len(books[q]) for q in books)
    assert count == 21 * len(plan) + 2 * (x - xy[0] - y + xy[1])
    answer = analyze(books[u], chart[u][1], c, p, s, len(plan) + 2)
    assert len(answer) == (1 if len(plan) == 4 else 2)
    assert answer == (1 - x, 1 - y)[: len(answer)]
    stats["main arms"] += 1
    stats["answers"] += len(answer)
    return (x, y), answer, count


def check(
    where=HERE.parents[1]
    / "experiments/collective_current/phase_transport/half_rate/independent_time",
):
    passive = run_path(str(where / "passive.py"))
    lab = passive["LAB"]
    openings = lab["load"]("aliases")
    base = passive["load"]()
    raw = decompress((HERE / "orders.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    panels = json.loads(raw)
    assert set(panels) == set(base) and len(panels) == 6
    totals, results = Counter(), {}
    for key, (labels, cases) in panels.items():
        prefix = {}
        quotes = []
        level, _, flip = map(int, key.split("/"))
        chart, at = passive["layout"](level, flip)
        old = list(passive["trials"](base[key]))
        assert set(map(int, cases)) == set(OPENING)
        for name, (digest, rows) in cases.items():
            assert len(bytes.fromhex(digest)) == 32
            idx = int(name)
            ordinary = {q: z.translate(passive["STRIP"]) for q, z in old[idx].items()}
            assert set(rows) == PROGRAMS
            assert rows["RR"] == rows["FF"]
            if idx == 3:

                def second(word):
                    return analyze(
                        bytes.fromhex(rows[word][1][0]),
                        chart[labels[0]][1],
                        labels[1],
                        at[2045],
                        at[1941],
                        2,
                    )

                assert second("RR") == (1, 0) and second("J") == (1, 1)

            # J and K share all 14 words up to the second S intake.
            def before(word):
                cuts, books, _ = rows[word]
                part = [
                    bytes.fromhex(z)[:n] for z, n in zip(books, cuts[7], strict=True)
                ]
                return cuts[:8], part

            assert before("J") == before("K")
            prefix[idx] = before("J")[1]
            quotes.append(rows["K"][2])
            assert all(r[1][7:] == rows["RR"][1][7:] for r in rows.values())
            values = {
                word: read(
                    lab,
                    chart,
                    at,
                    r,
                    word,
                    labels,
                    openings[idx],
                    OPENING[idx],
                    ordinary,
                    totals,
                )
                for word, r in rows.items()
            }
            assert all(
                values[w][0] == OPENING[idx]
                for w in ("RR", "FF", "TL", "LT", "JJ", "TTTT")
            )
            assert values["K"][0] == (0, 1)
            assert all(a != b for a, b in zip(values["TJ"][1], values["JT"][1]))
            assert values == results.setdefault(idx, values)
        assert all(q == quotes[0] for q in quotes)
        assert all(z[7:] == prefix[3][7:] for z in prefix.values())
        assert len({z[0] for z in prefix.values()}) == 3
        assert prefix[14][0] == prefix[1][0]
        assert results[14]["J"][1] == (1, 0) and results[1]["J"][1] == (0, 0)
        for idx, (x, y) in OPENING.items():
            rank_p = chart[labels[0]][1].index(at[2045]) + 3
            rank_c = chart[labels[0]][1].index(labels[1]) + 3
            intakes = [
                set(batch)
                for incoming, batch in groupby(prefix[idx][0], key=lambda q: q >= 3)
                if incoming
            ]
            assert (rank_c in [a for a in intakes if rank_p in a][1]) == (1 - x)
    assert results[3]["TJ"][1:] == ((1, 1), 44)
    assert results[3]["JT"][1:] == ((0, 0), 44)
    assert results[14]["TJ"][1:] == ((0, 0), 40)
    assert results[14]["JT"][1:] == ((1, 1), 40)
    assert totals == {
        "main debits": 40608,
        "bids": 2352,
        "complete reports": 984,
        "immediate payments": 672,
        "answers": 624,
        "main arms": 336,
        "before replies": 192,
    }
    return totals, {k: (v["TJ"][1:], v["JT"][1:]) for k, v in results.items()}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
