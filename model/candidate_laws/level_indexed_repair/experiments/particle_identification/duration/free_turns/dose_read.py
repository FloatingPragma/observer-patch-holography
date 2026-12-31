"""Decode two independent prices, then check the routes and the local clocks."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
V = run_path(str(HERE / "vacancy_read.py"))


def first_group(t, two, ten, east):
    """Report S, L, E in that bit order, using only the first three intakes."""
    return (int(25 not in dict(two)) + 2*(15 not in dict(ten))
            + 4*(t+19 not in dict(east)))


def second_group(t, zero, marks, side, east):
    """No access to a source, selector, other detector or comparison copy."""
    gap = V["zero"](zero, marks)
    reflected = V["missing"](side, 30)
    direct = V["missing"](east, t+28)
    long = V["missing"](east, t+6)
    assert gap in (0, 2, 3, 4, 5) and reflected in (0, 4, 5, 6)
    assert direct in (0, 2) and long in (0, 4) and not (direct and long)
    s = gap == 2
    e = bool(direct or long)
    l = bool(reflected) or (gap == 4 and not e)
    return int(s) + 2*l + 4*e


def forecast(pattern, detour):
    dates = [d for k, d in enumerate((2, 4, 3+2*detour)) if pattern & (1 << k)]
    return min(dates, default=0)


def omissions(t, pattern, detour, chart):
    """Reverse missing-door order, independent of signed tape decoding.

    Each inner station except 12 starts by omitting the designated contact
    when a loss first gets through. 4 can absorb one and 29 can absorb three.
    No unprepared outlet can be needed to compute the first 14 layers.
    """
    sides = {u: contacts[0] for u, contacts in chart.items()}
    target = {25: 2, 15: 10, 10: 27, 27: 30, 30: 25, 2: 7, 7: 4, t+19: t+28,
              t+28: t+31 if detour else t+5, t+31: t+24, t+24: t+3,
              t+3: t+6, t+6: t+5, t+5: 2}
    head = {u: sides[u].index(v) for u, v in target.items()}
    active = {(12, v) for i, v in enumerate((25, 15, t+19)) if pattern & (1 << i)}
    # The next omission at 12 is the last paid side, or side 2 for an idle source.
    paid = [v for v in sides[12] if (12, v) not in active]
    head[12] = next((i for i, v in enumerate(sides[12])
                     if v in paid and sides[12][(i+1) % 3] not in paid), 2)
    reserve = Counter({4: 1, 29: 3})
    steps = [active]
    for _ in range(13):
        following = set()
        for v, count in Counter(v for u, v in steps[-1]).items():
            parked = min(count, reserve[v])
            reserve[v] -= parked
            for _ in range(count-parked):
                w = sides[v][head[v]]
                following.add((v, w))
                head[v] = (head[v]-1) % 3
        steps.append(following)
    return steps


def check_run(t, chart, row, detour, expected):
    words = row["words"]
    # The empty source can start with no event at all. It is not a detector.
    books = {h: V["read"](chart, h, words[str(h)]) for h in chart if h != 12}
    early = first_group(t, *(books[h][1][0] for h in (2, 10, t+28)))
    late = second_group(t, books[0][1], row["peer"], books[29][1], books[t+5][1])
    assert early == late == expected
    when = forecast(early, detour)
    assert V["zero"](books[0][1], row["peer"]) == when
    assert V["missing"](books[7][1], 2) == when
    assert V["missing"](books[4][1], 7) == when
    assert V["missing"](books[29][1], 30) == (
        4 if early in (3, 7) else 5+detour if early == 6 else 0)
    if early == 7:
        payers = [list(dict(group)) for group in books[25][1]]
        assert (payers[2], payers[4]) == (([2, 12], [12, 30]) if detour
                                          else ([12], [2, 12, 30]))

    steps = omissions(t, early, detour, chart)
    for h, (sent, received) in books.items():
        doors, priority = chart[h]
        for i in range(6):
            assert [v for v, _ in received[i]] == [
                v for v in priority if (v, h) not in steps[2*i+1-h % 2]]
            assert sorted(v for v, _ in sent[i]) == sorted(
                v for v in doors if (h, v) not in steps[2*i+h % 2])
            for v, bits in sent[i]:
                if v in books:
                    assert dict(books[v][1][i])[h] == bits
    V["brackets"](books)
    assert V["compare"](t, chart, words) == (t != 32)
    return when


def common_prefix(streams):
    return next((i for i, items in enumerate(zip(*streams)) if len(set(items)) > 1),
                min(map(len, streams)))


def late(level, rows):
    """Retrospective check. The complete contact books separate even the tied jobs."""
    for u in ("0", "7", "4"):
        tapes = [r["ends"][u]["tape"] for r in rows.values()]
        assert len(set(tapes)) == 16
        for row in rows.values():
            assert row["ends"][u]["tape"].startswith(row["words"][u])
    if level == "4":
        for detour, limits in enumerate(((4395, 4247, 4311, 2124), (4401, 4301, 4323, 2151))):
            readings = [rows[f"{detour}/{n}"]["ends"] for n in (1, 3, 7)]
            for u, length in zip(("0", "7", "4"), limits[:3], strict=True):
                assert common_prefix([bytes.fromhex(r[u]["tape"]) for r in readings]) == length
            assert common_prefix([r["0"]["peer"] for r in readings]) == limits[3]


def load():
    raw = (HERE / "dose.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == "2726b99d117f217cf38e39eacc00683c4432630b60974ec901a8f2d68b6096fb"
    return json.loads(gzip.decompress(raw))


def main():
    data = load()
    assert set(data) == {"2", "3", "4"}
    scores = Counter()
    for level, dataset in data.items():
        t = 2 * 4**int(level)
        chart = {int(k): v for k, v in dataset["chart"].items()}
        rows = dataset["rows"]
        assert len(rows) == 16
        for detour, expected in product(range(2), range(8)):
            row = rows[f"{detour}/{expected}"]
            when = check_run(t, chart, row, detour, expected)
            scores[expected.bit_count(), bool(when)] += 1
        late(level, rows)
    assert scores == {(0, False): 6, (1, True): 18, (2, True): 18, (3, True): 6}
    print(scores)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
