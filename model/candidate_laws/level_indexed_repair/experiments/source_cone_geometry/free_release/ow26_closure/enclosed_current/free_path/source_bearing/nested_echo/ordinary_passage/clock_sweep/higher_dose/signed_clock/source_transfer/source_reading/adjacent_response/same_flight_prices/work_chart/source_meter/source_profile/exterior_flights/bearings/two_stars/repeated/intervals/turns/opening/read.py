"""Test clock transfer on the opening and price precise predictions at P."""
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TURNS = run_path(str(HERE.parent / "read.py"))
SOURCE = TURNS["SOURCE"]
BASE = SOURCE["BASE"]
DIGEST = "6bdab258b5b02d83a0c88311ae1cb3c1beb91971214c90b346dfa582065d010d"
# Period, phase positions, earlier equal flight and later 7/16 flight, in half slots.
GRIDS = (
    (30, (0, 2, 6, 20, 22, 26), 6, 2),
    (34, (0, 2, 6, 24, 26, 30), 8, 4),
    (38, (0, 2, 6, 26, 28, 32), 8, 4),
    (38, (0, 2, 6, 24, 28, 32), 8, 3),
)


# Weak endpoints in six units. Allow coincident marks only at the limits.
LIMITS = (
    ((0, 1, 2, 5, 5, 6), 3, 1),
    ((0, 0, 0, 6, 6, 6), 6, 6),
    ((0, 0, 0, 3, 3, 3), 0, 0),
)


def limits():
    raw = decompress((BASE["LAB"] / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == BASE["SOURCE"]["DIGEST"]
    for lab in json.loads(raw):
        for arm in ("free", "F", "Y"):
            assign = SOURCE["MODEL"]["trial"](lab, arm)[0]
            for phase, round_trip, delta in LIMITS:
                # The original reader permits ties at T = 2. Multiply back by 3.
                assert assign(2, tuple(Fraction(q, 3) for q in phase), Fraction(round_trip, 6))
                assert round_trip == 2*phase[4]-phase[1]-6
                assert delta == phase[3]-phase[2]+phase[4]-phase[1]-6
                assert phase[3]-phase[2] >= 3
    raw = decompress((HERE.parents[1] / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SOURCE["DIGEST"]
    data = json.loads(raw)
    roster = {int(k): v for k, v in data["roster"].items()}
    chart = {u: [[-1 if v == data["sink"] else v for v in side] for side in both]
             for u, both in roster.items()}
    for panel in data["panels"].values():
        books = SOURCE["replay"](roster, data["sink"], panel["trial"], False)
        sent, _ = BASE["match"](chart, books)
        _, incoming, todo = BASE["project"](books, sent, (7, 16))
        for phase, _, _ in LIMITS:
            dates = {}
            for u, start in ((16, 0), (7, 3)):
                for j in range(9):
                    n, c = divmod(j+start, 6)
                    dates[u, j+1] = n*6+phase[c]-start
            BASE["extend"](todo, dates, sent, incoming, 0, False)


def opening(grids=GRIDS):
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    chart = {int(k): row for k, row in data["roster"].items()}
    assert chart[1][0] == [2, 4, 6] and chart[2][0] == [9, 11, 1]
    assert chart[1][1][0] == 2 and chart[2][1][0] == 1
    counts = []
    for arm, group in (("trial", [1, 2, 4, 6, 9, 11]), ("control", [1, 2])):
        row = data[arm]
        assert row["payers"] == group
        assert row["opening"]["1"] == [1, 1] and row["opening"]["2"] == [1, 0]
        w = SOURCE["settle"](chart, data["sink"], row, dict.fromkeys(group, 7))
        sent, _ = BASE["match"](chart, w)
        counts.append(len(sent))
        complete = [list(w[2][:12]) == [0, 1, 2, 3, 4, 5]*2,
                    list(w[1][:12]) == [3, 4, 5, 1, 2, 0]*2]
        assert complete == [arm == "trial"]*2
        if arm == "control":
            assert [sent[e] for e in ((2, 3), (1, 4), (2, 8))] == [(1, 1), (2, 4), (1, 5)]
            continue
        assert [sent[e] for e in ((2, 3), (1, 6), (2, 9), (1, 12))] == [
            (1, 1), (2, 4), (1, 7), (2, 10)]
        _, incoming, todo = BASE["project"](w, sent, (1, 2))
        for T, phase, strict in ([(6, p, False) for p, _, _ in LIMITS]
                                 + [(t, p, True) for t, p, _, _ in grids]):
            if strict and 2*(phase[3]-phase[2]) <= T:
                continue
            times = {}
            for u, start in ((2, 0), (1, 3)):
                for j in range(12):
                    n, c = divmod(j+start, 6)
                    times[u, j+1] = n*T+phase[c]-(T//2 if u == 1 else 0)
            BASE["extend"](todo, times, sent, incoming, 0, strict)
    return tuple(counts)


def price(T, phase):
    """Use only actual code pairs, then include questions about missed receipts."""
    raw = decompress((BASE["LAB"] / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == BASE["SOURCE"]["DIGEST"]
    n = T//2
    assert T == 2*n and all(x % 2 == 0 for x in phase)
    for lab in json.loads(raw):
        for arm in ("free", "F", "Y"):
            p = str(lab["sites"][0])
            w = bytes.fromhex(lab["runs"][arm]["words"][p])
            groups = w.split(bytes(range(3)))[1:89]
            assert len(groups) == 88 and all(set(g) <= {3, 4, 5} for g in groups)
            marks = {(j*n+x//2): c for j, g in enumerate(groups)
                     for c, x in enumerate(phase) if c < 3 or c in g}
            assert {b-a for a in marks for b in marks
                    if 0 < b-a < n and marks[b] != marks[a]} == set(range(1, n))
            window = groups[24:88]
            assert window == window[:8]*8
            queries = {j*n+x//2: (c if c < 3 or c in g else 6)
                       for j, g in enumerate(window) for c, x in enumerate(phase)}
            assert {b-a for a in queries for b in queries
                    if 0 < b-a < 8*n and queries[b] != queries[a]} == set(range(1, 8*n))
    return Fraction(n-1, 2), Fraction(8*n-1, 16)


def check():
    assert opening() == (620, 162)
    limits()
    results = []
    for T, phase, d, direct in GRIDS:
        assert 2*d == 2*phase[4]-phase[1]-T
        assert 2*direct == phase[3]-phase[2]+phase[4]-phase[1]-T
        old = TURNS["check"](T, phase, d, direct)
        assert sum(item[2] for item in old.values()) == 1030
        margin = 2*(phase[3]-phase[2])-T
        results.append((margin, *price(T, phase)))
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
