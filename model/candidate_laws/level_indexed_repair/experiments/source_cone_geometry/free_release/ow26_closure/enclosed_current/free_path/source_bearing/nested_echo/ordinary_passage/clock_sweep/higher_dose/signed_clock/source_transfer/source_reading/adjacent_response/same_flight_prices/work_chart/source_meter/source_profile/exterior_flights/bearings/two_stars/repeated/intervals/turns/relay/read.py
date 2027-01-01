"""Replay three preparations and test the enclosing intervals in the short-return arms."""
from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parents[1] / "read.py"))
BASE = SOURCE["BASE"]
DIGEST = "cc8db82ccba8f849a8b80e21cf5f95196f7580109f7036d20ce792d405b4a940"
N = 64
GRIDS = [(17, (0, 1, 3, 12, 13, 15)), (19, (0, 1, 3, 13, 14, 16))]


def replay(panel, arm, amount=1):
    """Independently clear each prefix from the recorded stock, hands and local cuts."""
    row = panel[arm]
    roster = {int(k): v for k, v in panel["roster"].items()}
    stock = {int(k): value for k, (value, _) in panel["opening"].items()}
    hands = {int(k): index for k, (_, index) in panel["opening"].items()}
    sink = panel["sink"]
    words = {u: bytearray() for u in stock}
    loss = 0
    lane = 1

    def grant(amounts):
        for u, n in amounts.items():
            stock[u] += n

    def advance():
        nonlocal loss, lane
        incoming = {}
        paid = False
        for u in stock:
            if u % 2 != lane:
                continue
            for _ in range(min(3, stock[u]-1)):
                paid = True
                k = hands[u]
                words[u].append(k)
                hands[u] = (k+1) % 3
                stock[u] -= 1
                v = roster[u][0][k]
                if v == sink:
                    loss += 1
                else:
                    assert v % 2 != lane
                    incoming.setdefault(v, []).append(roster[v][1].index(u))
        for v, slots in incoming.items():
            assert len(slots) == len(set(slots))
            stock[v] += len(slots)
            words[v].extend(3+i for i in sorted(slots))
        lane = 1-lane
        return paid

    if arm != "free":
        grant(dict.fromkeys((9, 35, 18), 7))
        while not words[7]:
            assert advance()
        assert list(words[7]) == [5] and not words[16]
    if arm != "control":
        grant({7: amount})
    assert advance() and list(words[16]) == [3]
    assert advance() and len(words[16]) == 2
    if arm != "free":
        assert words[7].count(5) == 2 and words[7][-1] == 5
        after = dict.fromkeys((0, 7, 9, 16, 18, 29, 33, 35), 48)
        assert row["later"] == {str(u): len(words[u]) for u in after}
        grant(after)
    idle = 0
    while idle < 2:
        idle = 0 if advance() else idle+1
    assert max(stock.values()) == 1 and loss == row["loss"]
    books = {u: w for u, w in words.items() if w}
    assert {str(u): w.hex() for u, w in books.items()} == row["words"]
    chart = {u: [[-1 if v == sink else v for v in line] for line in both]
             for u, both in roster.items()}
    return books, BASE["match"](chart, books)[0]


def local(panel, short):
    start = panel["at_cut"]
    assert start["stock"] == 1 and start["hand"] == (2 if short else 0)
    assert start["credit"] == start["debit"] == (81 if short else 82)
    for key in ("receipt", "reply", "marks_from_7"):
        assert panel["pilot"][key] == panel["control"][key] == panel["free"][key]
    a, b = (panel["free"][name] for name in ("receipt", "reply"))
    assert a["word"] == start["word"]+"03" and b["word"] == a["word"]+("02" if short else "00")
    assert a["stock"] == 2 and b["stock"] == 1
    assert a["credit"] == b["credit"] == start["credit"]+1
    assert a["debit"] == start["debit"] == b["debit"]-1
    assert a["known"] == b["known"] == panel["free"]["marks_from_7"]
    assert b["sent"][start["hand"]] == start["sent"][start["hand"]]+1


def bounds(T, phases, n):
    """Strict outer bounds on the travel fraction at 7. No constant-delay premise."""
    _, a, v, r, s, t = map(lambda x: F(x, T), phases)
    gamma, nu, rho = s-a, 1-r+v, 1-r+a
    assert gamma == t-v and 0 < nu < gamma < 1 and 0 < rho < 1
    # Every active inner span is inside the corresponding span at 7.
    lower16 = (n-gamma)/(n-nu)
    upper16 = (n+gamma)/(n+nu)
    upper18 = (n+gamma)/(n+rho)
    # The first bracket cannot contain one extra period at 7.
    assert (2-rho)*upper18 < 3-gamma
    # Now 7's send-to-receipt gap is shorter than a single period at 16.
    assert gamma < lower16
    return gamma-nu*upper16, gamma-nu*lower16


def compatible(books, sent):
    """Extend each grid to all orders in the pilot. Then allow a skipped reference turn."""
    _, incoming, todo = BASE["project"](books, sent, (7, 16, 18))
    for T, phases in GRIDS:
        for skip in (0, 1):
            dates = {}
            # 7 starts on receipt 5, 16 on receipt 3, 18 on receipt 4.
            for u, start, last, split in [(7, 5, 11+6*N, 4), (16, 3, 8+6*N, 2),
                                         (18, 4, 16+6*N, 9)]:
                turns = -int(u == 18)
                previous = -1
                for j, x in enumerate(books[u][:last], 1):
                    code = (x-2) % 3 if u == 18 and x < 3 else x
                    if j == 1:
                        assert code == start
                    if code <= previous:
                        turns += 1
                    previous = code
                    dates[u, j] = 2*((turns+skip*int(j >= split))*T+phases[code])+int(u != 7)*T
            BASE["extend"](todo, dates, sent, incoming, 0, True)
            assert dates[16, 2]-dates[16, 1] == 2*((1+skip)*T+phases[2]-phases[3])
            legs = dates[7, 4]-dates[7, 2] - (dates[16, 2]-dates[16, 1])
            assert legs == 8
            assert all(dates[b] > dates[a] for a, b in sent.items() if a in dates and b in dates)


def long_gap_rival(books, sent):
    """A very uneven grid admits a hidden turn only at the isolated response."""
    _, incoming, todo = BASE["project"](books, sent, (7, 16, 18))
    phase = (0, 1, 3, 9994, 9995, 9997)
    dates = {}
    unit = 10000
    for u, last, period, offset in [(7, 11+6*N, 10000, 0), (16, 8+6*N, 9980, 28),
                                    (18, 16+6*N, 10000, 5000)]:
        turns = -int(u == 18)
        previous = -1
        for j, x in enumerate(books[u][:last], 1):
            c = (x-2) % 3 if u == 18 and x < 3 else x
            turns += int(c <= previous)
            skipped = int(u == 16 and j >= 2)
            dates[u, j] = unit*offset + (unit*(turns+skipped)+phase[c])*period
            previous = c
    BASE["extend"](todo, dates, sent, incoming, 0, True)
    assert F(dates[16, 2]-dates[16, 1], 9980*unit) == F(10009, 10000)


def bracket(books, sent):
    assert list(books[7][:5]) == [5, 1, 2, 4, 5]
    assert list(books[16][:2]) == [3, 2]
    assert list(books[18][:2]) == [4, 5]
    for u, i, word, count in ((7, 5, [0,1,2,3,4,5], 75), (16, 2, [3,4,5,0,1,2], 86),
                              (18, 2, [2,0,1,3,4,5], 68)):
        assert list(books[u][i:i+6*count]) == word*count
    assert sent[18, 4] == (7, 1) and sent[7, 2] == (16, 1)
    assert sent[16, 2] == (7, 4) and sent[7, 8] == (18, 12)
    for j in range(N+1):
        k = 6*j
        assert sent[7, 7+k] == (16, 3+k) and sent[16, 8+k] == (7, 10+k)
        assert sent[7, 8+k] == (18, 12+k) and sent[18, 16+k] == (7, 11+k)
    compatible(books, sent)
    long_gap_rival(books, sent)


def test_marks(panel, variants):
    """A code-only comparison accepts both variants. The delivered marks reject both."""
    original = panel["free"]
    assert set(variants) == {"0", "3"}
    for row in variants.values():
        assert {k for k, x in original["reply"].items() if row["reply"][k] != x} == {"known"}
        assert row["signal"]["7"] == "03"+original["words"]["7"]
        for u in ("16", "18"):
            assert row["signal"][u] == original["words"][u]
        assert row["reference"]["18"] == "0400" and row["credit18"] == 58
    assert variants["0"]["reply"]["known"] != variants["3"]["reply"]["known"]


def check():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    marks = decompress((HERE / "marks.json.gz").read_bytes())
    assert sha256(marks).hexdigest() == "27db6257cc57b29539c25fdf43f5e2654b9ed5f741235389d9d239771c3cce72"
    controls = json.loads(marks)
    assert set(data) == set(controls) == {"3,3,0,0,0", "4,1,1,0,0", "4,0,1,0,1"}
    totals = Counter()
    for label, panel in data.items():
        short = label != "4,1,1,0,0"
        local(panel, short)
        test_marks(panel, controls[label])
        for arm in ("free", "pilot", "control"):
            books, sent = replay(panel, arm)
            totals[arm] += len(sent)
            assert list(books[16][:2]) == [3, 2 if short else 0]
            if arm == "control":
                assert list(books[18][5:7]) == [4, 5]
            if arm == "pilot" and short:
                bracket(books, sent)
            if arm == "pilot" and not short:
                assert list(books[7][:4]) == [5, 1, 2, 5]
    intervals = [bounds(t, p, N) for t, p in GRIDS]
    assert intervals[1][1] < intervals[0][0]
    return dict(totals), intervals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
