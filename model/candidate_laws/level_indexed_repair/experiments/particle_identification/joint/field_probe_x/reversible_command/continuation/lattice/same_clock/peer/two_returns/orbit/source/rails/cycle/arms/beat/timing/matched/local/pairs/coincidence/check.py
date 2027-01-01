"""Predict P's reports and check each worker's complete history independently."""

from collections import defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAIR = run_path(str(HERE.parent / "check.py"))
load = PAIR["BASE"]["load"]
BOOKS = "39ce661001ad8be3581d32aac7bf9fc4bb69e1f651950bc56c76342efe90a851"
PROBES = "d6eeb1a7378cb0727a90dcf9c21c064ceb814351d8457fa081ad2dc54db36385"
SPLIT = "31579a398b1b430edfebdfc65a509786bb03b793f5ef0543e86ef6732c1c5bba"
XY = ("00", "01", "10", "11")
P, H = 0, 1
# Each triple lists actual cyclic payees, replacing inactive doors by 20.
SEND = [
    [1, 2, 4],
    [6, 8, 0],
    [20, 3, 0],
    [20, 2, 20],
    [0, 20, 5],
    [4, 20, 20],
    [10, 7, 1],
    [20, 16, 6],
    [15, 9, 1],
    [20, 8, 20],
    [11, 12, 6],
    [20, 13, 10],
    [20, 14, 10],
    [20, 20, 11],
    [20, 12, 20],
    [17, 8, 16],
    [15, 7, 18],
    [20, 19, 15],
    [16, 20, 20],
    [20, 20, 17],
]
AIMS = (1, 0, 0, 2, 0, 4, 7, 6, 9, 8, 11, 13, 14, 11, 12, 16, 18, 19, 16, 17)
PEERS = (1, 2, 4, 7, 9, 10, 13, 14, 15, 18, 19)


def layout(lab):
    ids = lab["ids"] + [lab["sink"]]
    assert len(set(ids)) == 21
    assert lab["near"] == [[ids[i] for i in ds] for ds in SEND]
    assert lab["hand"] == [ds.index(t) for ds, t in zip(SEND, AIMS, strict=True)]
    assert lab["stock"] == [lab["fuel"] + 1] * 2 + [1] * 4 + [
        3,
        1,
        3,
        1,
        1,
        2,
        2,
        1,
        1,
        1,
        2,
        2,
        1,
        1,
    ]
    assert tuple(i for i, u in enumerate(ids[:-1]) if u % 2) == PEERS
    for vs, rec in zip(SEND, lab["priority"], strict=True):
        assert [s for s in rec if s >= 0] == sorted(
            (ids[t] for t in vs if t != 20), reverse=lab["reverse"]
        )


def command(key):
    out = [11, 13] if key[0] == "1" else [16, 18]
    out += [12, 14] if key[1] == "1" else [17, 19]
    if len(key) == 4:
        return (
            out + ([6, 7] if key[2] == "1" else []) + ([8, 9] if key[3] == "1" else [])
        )
    return (
        out
        + {
            "Y": [6, 7, 6, 6, 10],
            "E": [6, 7, 6, 8, 9],
            "N": [8, 9, 8, 8, 15],
            "J": [6, 7, 6, 6, 8],
            "K": [8, 9, 8, 8, 6],
        }[key[2]]
    )


def replay(lab, key, row):
    """All registration pairs reconstructed together from the paid commands."""

    ids = lab["ids"] + [lab["sink"]]
    send = [[ids.index(v) for v in ds] for ds in lab["near"]]
    take = [[ids.index(v) for v in ds if v >= 0] for ds in lab["priority"]]
    lanes = [[i for i, u in enumerate(ids[:-1]) if u % 2 == side] for side in range(2)]
    hand = lab["hand"][:]
    stock = lab["stock"] + [0]
    words = [bytearray() for _ in send]
    known = [[0] * 20 for _ in send]
    hist = [[] for _ in send]

    def issue(u):
        assert stock[u] > 1
        v = send[u][hand[u]]
        words[u].append(hand[u])
        hand[u] = (hand[u] + 1) % 3
        stock[u] -= 1
        stock[v] += 1
        return v

    def receipt(v, u):
        words[v].append(3 + take[v].index(u))
        dates = list(map(max, known[v], known[u]))
        dates[v] = len(hist[v]) + 1
        hist[v].append(dates)
        known[v] = dates

    def meter(u):
        out = defaultdict(bytearray)
        for j in range(stock[u] - 1):
            d = (hand[u] + j) % 3
            out[u].append(d)
            v = send[u][d]
            if v != 20:
                out[v].append(3 + take[v].index(u))
        return {str(v): b.hex() for v, b in out.items()}

    for i, u in enumerate(command(key), 1):
        v = issue(u)
        assert v != 20
        receipt(v, u)
        if i == 4:
            assert stock[:-1] == lab["stock"]
    simple = len(key) == 4
    tests = [meter(i) for i in range(20)] if simple else []
    if simple:
        assert stock[:-1] == lab["stock"]
    else:
        assert not hist[P] and len(hist[H]) == 1 and sum(map(len, hist)) == 9
    j = step = 0
    while stock[20] < 2 * lab["fuel"] + 8:
        moves = set()
        for u in lanes[step % 2]:
            for _ in range(min(3, stock[u] - 1)):
                moves.add((u, issue(u)))
        for v, q in enumerate(take):
            for u in q:
                if (u, v) in moves:
                    receipt(v, u)
        if (P, H) in moves:
            j += 1
            if j in ((2, 3) if simple else (1, 2, 3)):
                tests.append(meter(H))
        step += 1
        assert step < 5000
    assert stock[:-1] == [1] * 20 and tests == row["work"]
    assert [w.hex() for w in words] == row["words"]
    for v in PEERS:
        assert row[str(v)] == [[r[v] for r in hist[P]], [r[0] for r in hist[v]]]
    return tuple(bytes(t for t in w if t < 3) for w in words)


def check(lab, probes, split):
    layout(lab)
    base = lab["rows"]
    assert set(base) == {xy + cd for xy, cd in product(XY, repeat=2)}
    assert set(probes) == {xy + t for xy, t in product(XY, "YEN")}
    assert set(split) == {xy + t for xy, t in product(XY, "JK")}
    rows = {**base, **probes, **split}
    payees = [replay(lab, k, r) for k, r in rows.items()]
    fuel = lab["fuel"]
    assert all(w == payees[0] for w in payees)
    assert sum(map(len, payees[0])) == {32: 516, 1024: 14393}[fuel]
    for key, r in rows.items():
        x, y = map(int, key[:2])
        if len(key) == 4:
            c, d = map(int, key[2:])
            bit = c * x * y + d * (1 - x) * (1 - y)
            assert [PAIR["jobs"](t, u) for u, t in enumerate(r["work"][:20])] == [
                s - 1 for s in lab["stock"]
            ]
            for u, setting in ((11, x), (12, y), (16, 1 - x), (17, 1 - y)):
                assert int(str(10 if u < 15 else 15) in r["work"][u]) == setting
        else:
            bit = {
                "Y": y,
                "E": int(x == y),
                "N": 1 - y,
                "J": x * y,
                "K": (1 - x) * (1 - y),
            }[key[2]]
            # Locate each refusal trial by H's book alone. Stop just before
            # H pays P for the first, second or third time.
            door = lab["near"][H].index(lab["ids"][P])
            book = bytes.fromhex(r["words"][H])
            balance, stops = fuel, []
            for event in book:
                if event == door:
                    stops.append(balance)
                    if len(stops) == 3:
                        break
                balance += 1 if event >= 3 else -1
            assert stops == [PAIR["jobs"](t, H) for t in r["work"]]
            assert stops[0] == fuel + 3
        # A common buyer reading and common cost test on all preparations.
        assert PAIR["contact"](lab, r, H, 2) == (4, 4 + bit)
        assert [PAIR["contact"](lab, r, H, j)[1] for j in (1, 3)] == [3, 7]
        assert [PAIR["jobs"](t, H) for t in r["work"][-2:]] == [
            fuel + 1 + bit,
            fuel + 1,
        ]
        assert r["words"][P] == rows["0000"]["words"][P]
        assert r["1"] == probes[("00Y", "01Y")[bit]]["1"]

    # Opening either registration does not alter the ordinary words.
    passive = [base[xy + "00"] for xy in XY]
    assert len({r["words"][H] for r in passive}) == 1
    assert all(a[str(i)][0] == passive[0][str(i)][0] for a in passive for i in PEERS)
    assert [
        i for i in PEERS if any(a[str(i)][1] != passive[0][str(i)][1] for a in passive)
    ] == [18]
    assert [r["18"][1][1] for r in passive] == [0, 0, 0, 3]
    for u in (10, 15):
        assert len({r["words"][u][:6] for r in passive}) == 4
    assert all(
        probes[xy + "Y"]["words"][:2] == probes["0" + xy[1] + "Y"]["words"][:2]
        for xy in XY
    )
    assert [
        i + 1
        for i, (s, t) in enumerate(
            zip(probes["00Y"]["1"][0], probes["01Y"]["1"][0], strict=True)
        )
        if s != t
    ] == [4]
    for setting, complete, partial in (("Y", 15, 10), ("N", 10, 15)):
        assert len({probes[xy + setting]["words"][complete][:6] for xy in XY}) == 4
        assert len({probes[xy + setting]["words"][partial] for xy in XY}) == 2
    for xy in XY:
        x, y = map(int, xy)
        assert probes[xy + "Y"]["13"][0][3:5] == [x * y, x]
        assert probes[xy + "N"]["7"][0][4] == 2 - x
    assert len({tuple(probes[xy + "E"]["1"][0]) for xy in XY}) == 2
    assert probes["00E"]["words"][H] != probes["11E"]["words"][H]

    # Compute these columns only from P's dated readings. These linear
    # identities extend from point preparations to every common mixture.
    def column(t):
        return [rows[xy + t]["1"][0][3] - 4 for xy in XY]

    for t in "YEN":
        assert sorted(column(t)[:2]) == sorted(column(t)[2:])
    assert sum(column("J")[:2]) == 0 and sum(column("J")[2:]) == 1
    for i, (y, e, j, k) in enumerate(zip(*map(column, "YEJK"), strict=True)):
        weights = (e - j, y - j, 1 - e - y + j, j)
        assert weights == tuple(int(u == i) for u in range(4))
        assert k == e - j
        paid = PAIR["jobs"](split[XY[i] + "K"]["work"][1], H)
        assert int(paid >= fuel + 2) == e - j


def main():
    cases = load(HERE / "books.json.gz", BOOKS)
    questions = load(HERE / "probes.json.gz", PROBES)
    split = load(HERE / "separate.json.gz", SPLIT)
    for lab, rows, extra, config in zip(
        cases,
        questions,
        split,
        product((2, 202), (False, True), (32, 1024)),
        strict=True,
    ):
        assert (lab["level"], lab["reverse"], lab["fuel"]) == config
        check(lab, rows, extra)
    print(
        "128 probe controls and 160 five-payment questions. Eleven registrations each."
    )
    print(
        "P receipt 4 for 00 01 10 11. Y 4545, equality 5445, reverse 5454. J 4445, K 5444. K = E minus J after subtracting 4."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    main()
