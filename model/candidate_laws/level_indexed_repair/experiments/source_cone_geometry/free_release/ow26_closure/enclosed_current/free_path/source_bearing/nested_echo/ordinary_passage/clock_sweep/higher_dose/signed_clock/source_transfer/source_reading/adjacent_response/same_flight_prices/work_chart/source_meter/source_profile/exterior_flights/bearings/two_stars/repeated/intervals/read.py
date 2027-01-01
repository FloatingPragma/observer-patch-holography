"""Check the interval comparison on diagnostic copies after the first sighting."""
from collections import defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXPERIMENTS = next(p for p in HERE.parents if p.name == "experiments")
TIMING = EXPERIMENTS / "collective_current/phase_transport/paired_clock/period_bounds/dispatch/rate_error"
MODEL = run_path(str(TIMING / "equal_flights.py"))
BASE = MODEL["BASE"]
DIGEST = "0c3cae80bc4cf13665b21b3ab75436588bd0d60e45905753875fd49e023cf632"


def replay(roster, sink, row, control):
    grants = {int(k): v for k, v in row["grants"].items()}
    assert grants == {0: 5+control, 14: 3, 16: 3-control, 18: 5, 48: 3, 52: 3, 54: 3}
    assert row["opening"]["7"] == row["opening"]["16"] == [1, 0]
    return settle(roster, sink, row, grants)


def settle(roster, sink, row, grants):
    stock = {int(k): a for k, (a, _) in row["opening"].items()}
    index = {int(k): b for k, (_, b) in row["opening"].items()}
    assert all(roster[u][0][index[u]] >= 0 for u in stock)
    for u, n in grants.items():
        stock[u] += n
    loss = 0
    words = defaultdict(bytearray)
    lane = idle = 0
    while idle < 2:
        incoming = defaultdict(list)
        idle += 1
        for u in stock:
            if u % 2 != lane:
                continue
            for _ in range(min(3, stock[u]-1)):
                idle = 0
                c = index[u]
                words[u].append(c)
                index[u] = (c+1) % 3
                stock[u] -= 1
                v = roster[u][0][c]
                if v == sink:
                    loss += 1
                else:
                    assert v % 2 != lane
                    incoming[v].append(roster[v][1].index(u))
        for v, slots in incoming.items():
            assert len(slots) == len(set(slots))
            stock[v] += len(slots)
            words[v].extend(3+k for k in sorted(slots))
        lane = 1-lane
    assert set(stock.values()) == {1} and loss == row["loss"]
    assert {str(u): w.hex() for u, w in words.items()} == row["words"]
    return words


def wider_clock(books, chart, period, phase, shift, flight, strict=True):
    sent, _ = BASE["match"](chart, books)
    assert sent[16, 3] == (7, 2) and sent[7, 5] == (16, 4) and sent[16, 9] == (7, 8)
    _, incoming, todo = BASE["project"](books, sent, (16, 7))
    dates = {}
    for u, origin, start in ((16, 0, 0), (7, shift, 3)):
        for i in range(9):
            turns, c = divmod(i+start, 6)
            assert books[u][i] == c
            dates[u, i+1] = origin + turns*period + phase[c]
    assert all(dates[sent[k]]-dates[k] == flight for k in ((16, 3), (7, 5), (16, 9)))
    BASE["extend"](todo, dates, sent, incoming, 0, strict)
    return len(sent)


def check(period=28, phase=(0, 2, 6, 18, 20, 24), shift=-13, flight=1):
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    roster = {int(k): v for k, v in data["roster"].items()}
    chart = {u: [[-1 if v == data["sink"] else v for v in side] for side in both]
             for u, both in roster.items()}
    assert roster[16] == [[29, 33, 7], [7, 29, 33]]
    assert roster[7] == [[0, 16, 18], [0, 16, 18]]
    counts = {}
    for key, panel in data["panels"].items():
        books = replay(roster, data["sink"], panel["trial"], False)
        counts[key] = wider_clock(books, chart, period, phase, shift, flight)
        # One flight per grant on P's books. Only the phase proportions transfer.
        wider_clock(books, chart, 122, (0, 4, 30, 90, 92, 118), -49, 13)
        wider_clock(books, chart, 102, (0, 2, 5, 57, 58, 61), -50, 3)
        wider_clock(books, chart, 102, (0, 2, 5, 51, 64, 67), -56, 3)
        wider_clock(books, chart, 102, (0, 2, 5, 57, 64, 67), -53, 6)
        wider_clock(books, chart, 2, (0, 0, 0, 1, 1, 1), -1, 0, strict=False)
        wider_clock(books, chart, 2, (0, 0, 0, 2, 2, 2), -1, 1, strict=False)
        blank = replay(roster, data["sink"], panel["control"], True)
        assert list(blank[16][:3]) == [0, 1, 3] and list(blank[7][:2]) == [3, 5]
    assert data["panels"]["3,3,0,0,0"] == data["panels"]["4,0,1,0,1"]
    for a, b, c, k, f in [(1, 1, 2, 1, 2), (1, 1, 3, 1, 2),
                         (2, 1, 2, 1, 2), (1, 2, 2, 1, 2)]:
        assert c+(b+c+k) <= a+2*b+c+k+f
    return counts


def original(period=28, phase=(0, 2, 6, 18, 20, 24), flight=5):
    """The same fractions also have a witness on the original two-frequency records."""
    src = decompress((BASE["LAB"] / "books.json.gz").read_bytes())
    assert sha256(src).hexdigest() == BASE["SOURCE"]["DIGEST"]
    n = 0
    for lab in json.loads(src):
        for tag in ("free", "F", "Y"):
            assign, _, sent, _, _, marks = MODEL["trial"](lab, tag)
            assert len(marks) == 24 and assign(period, phase, flight)
            n += len(sent)
    return n


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check(), original())
