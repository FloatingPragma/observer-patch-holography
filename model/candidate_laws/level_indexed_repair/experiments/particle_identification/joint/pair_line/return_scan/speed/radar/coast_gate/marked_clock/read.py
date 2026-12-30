"""Reconcile signed, source-labelled payments, then date V's launch on W's S clock."""

from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
W, V, K, B, J = OLD["W"], OLD["V"], OLD["K"], OLD["B"], OLD["J"]
S, H, X = OLD["S"], OLD["H"], 32676889
SCIENCE = OLD["SCIENCE"]
PRE = SCIENCE[-3]


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def signed(row):
    paid, collected = Counter(), Counter()
    books = {}
    for name, raw in row["pages"].items():
        home = int(name)
        out, inc = row["charts"][name]
        events = []
        for byte in bytes.fromhex(raw):
            tag, code = divmod(byte, 8)
            assert tag <= 3 and code < 6
            if code < 3:
                edge = (home, out[code], tag)
                paid[edge] += 1
            else:
                edge = (inc[code - 3], home, tag)
                collected[edge] += 1
            assert None not in edge
            events.append(edge)
        books[home] = events
    assert paid == collected
    return books


def coast_ledger(books):
    raw = {}
    for home, events in books.items():
        kept = []
        launches = 0
        for p, q, _ in events:
            if p in (H, S) or (p, q) in ((W, H), (W, S), (V, W)):
                continue
            if (p, q) == (W, V):
                launches += 1
                if launches == 2:
                    continue
            kept.append((p, q))
        if kept:
            raw[home] = kept
    return raw


def one(row, original, source, mode):
    assert row["charts"][str(W)][1] == [V, H, S]
    book = signed(row)
    measured = coast_ledger(book)
    expected = {
        k: [ab for ab in pairs if ab != (S, W)] for k, pairs in original.items()
    }
    if mode == "forced":
        for ab in zip(
            SCIENCE[SCIENCE.index(V) : -2], SCIENCE[SCIENCE.index(V) + 1 : -1]
        ):
            for endpoint in ab:
                expected.setdefault(endpoint, []).append(ab)
    lookup = {k: v for k, v in expected.items() if v}
    if mode == "withheld":
        for k, vs in measured.items():
            assert vs == lookup[k][: len(vs)]
    else:
        assert measured == lookup
    pulses = defaultdict(list)
    st = ht = 0
    for p, q, tag in book[W]:
        if (p, q) == (S, W):
            st += 1
        if (p, q) == (H, W):
            ht += 1
        pulses[p, q].append((st, ht, tag))
    assert ht == 17 and all(not tag for _, _, tag in pulses[H, W])
    genuine = source != "miss" and mode != "withheld"
    funded = genuine or mode == "forced"
    mark = 3 if source == "mirror" or mode == "both-J" else 1
    if not genuine:
        mark = 0
    command = 9 if mode == "late" else 8
    clocked = mode != "unpowered"
    releases = pulses[W, V]
    assert len(releases) == 1 + int(funded)
    if funded:
        assert releases[-1] == (command if clocked else 0, command, 0)
        assert [e for e in book[V] if e[:2] == (V, SCIENCE[4])] == [
            (V, SCIENCE[4], mark)
        ]
        assert [e for e in book[S] if e[:2] == (PRE, S)] == [(PRE, S, mark)]
    if genuine:
        assert pulses[V, W] == [(command if clocked else 0, command, mark)]
        terminal = [e[:2] for e in book[V]]
        release = max(i for i, pair in enumerate(terminal) if pair == (W, V))
        assert terminal[release + 1 : release + 3] == [(V, SCIENCE[4]), (V, W)]
    else:
        assert not pulses[V, W]
    if source == "mirror":
        assert [t for p, q, t in book[J] if (p, q) == (J, X)] == [1]
        assert [t for p, q, t in book[J] if (p, q) == (X, J)] == [3]
    if source in ("direct", "side"):
        assert not [e for e in book[J] if e[:2] == (X, J)]
    n = 15 if clocked else 0
    outgoing = [(q, t) for p, q, t in book[S] if p == S]
    assert len(outgoing) == 3 * n + funded
    if clocked:
        assert outgoing[0][0] == W
        cycle = [q for q, _ in outgoing[:3]]
        assert len(set(cycle)) == 3 and [q for q, _ in outgoing[:45]] == cycle * 15
        for q in cycle:
            assert row["retired"][f"{S}/{q}"] == 15
        assert [(i, j) for i, j, _ in pulses[S, W]] == [
            (i, i) for i in range(1, 16 + funded)
        ]
    if funded:
        assert outgoing[-1] == (W, mark)
    marked = [(i, j) for i, j, t in pulses[S, W] if t]
    if genuine:
        assert all(t in (0, mark) for i, j, t in pulses[S, W])
        if clocked:
            assert marked == [(i, i) for i in range(command + 5, 17)]
        else:
            assert marked == [(1, command + 5)]
    else:
        assert not marked
    return book[W], (command if genuine else None), (marked[0][0] if genuine else None)


def main():
    data = load(HERE / "books.json.gz")
    old = load(HERE.parent.parent / "books.json.gz")
    rows = {}
    for key, row in data.items():
        sense, source, mode = key.split("/")
        raw = OLD["original"](old[f"{sense}/16/{source}/pilot/0"])
        rows[key] = one(row, raw, source, mode)
    assert len(rows) == 20
    for sense in ("-1", "1"):
        d, mir = [rows[f"{sense}/{source}/clock"] for source in ("direct", "mirror")]
        assert d[1:] == mir[1:] == (8, 13)
        assert d[0] != mir[0]
        assert rows[f"{sense}/direct/both-J"][0] == mir[0]
        assert rows[f"{sense}/mirror/late"][1:] == (9, 14)
        ratio = Fraction(mir[2] - mir[1], d[2] - d[1] - 1)
        assert ratio == Fraction(5, 4) and ratio**2 < Fraction(15, 7)
        # Bracket fifteen S ticks with H at the very same W, in the same book.
        h = [i for i, e in enumerate(mir[0]) if e[:2] == (H, W)]
        s = [i for i, e in enumerate(mir[0]) if e[:2] == (S, W)][:15]
        assert all(h[i] < e < h[i + 1] for i, e in enumerate(s))
        assert h[0] < s[0] < s[-1] < h[15]
        period_cap = Fraction(16 - 1, 15 - 1)
        assert period_cap == Fraction(15, 14)
        h = [i for i, e in enumerate(d[0]) if e[:2] == (H, W)]
        arrival = next(i for i, e in enumerate(d[0]) if e[:2] == (S, W) and e[2])
        ack = next(i for i, e in enumerate(d[0]) if e[:2] == (V, W))
        assert ack < h[8] < h[12] < arrival
        calibrated_bound = period_cap * (mir[2] - mir[1]) / (13 - 9)
        assert calibrated_bound == Fraction(75, 56) and calibrated_bound**2 < Fraction(
            15, 7
        )
    print("All 20 fixed-priority source, drive and shutter comparisons pass.")
    print(
        "V launches between W ticks 8 and 9. W's marked science receipt is tick 13 itself."
    )
    print(
        "The delayed release gives tick 14. The clock can pay all 15 ticks without science."
    )
    print(
        "Uniform W period: fixed-mount reflected/direct registered duration at most 5/4."
    )


if __name__ == "__main__":
    assert __debug__
    main()
