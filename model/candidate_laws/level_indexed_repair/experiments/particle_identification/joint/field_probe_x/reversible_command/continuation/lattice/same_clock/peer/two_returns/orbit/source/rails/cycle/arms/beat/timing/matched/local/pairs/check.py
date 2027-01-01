"""Independently reconstruct every history and test the common cost prediction."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "check.py"))
BEAT = BASE["BEAT"]
PAIRS = "366618547ed5bd748573452396a2a61b1cc5aa50c2b1adb5c8b44a06c7a75f19"
CUT = "771f7b0113eee23b92b09d9697c8f9558ddc889d591180764e4b149339b5cc66"
P, H, C1, M, D, C3, R = 0, 1, 6, 7, 8, 10, 11
PEERS = (1, 2, 4, 7, 9, 11)
CODES = ("00", "01", "10", "11")


def layout(lab, reported):
    ids = lab["ids"] + [{2: 129, 202: 19}[lab["level"]]]
    sink = lab["sink"]
    near = lab["near"][:] + [[sink, sink, ids[C1]]]
    near[C1] = [ids[R], ids[M], ids[H]]
    order = lab["priority"][:] + [[ids[C1], -1, -1]]
    order[C1] = sorted(near[C1], reverse=lab["reverse_priority"])
    hand = lab["hand"][:] + [2]
    hand[C1], hand[M] = 0, 1
    stock = lab["stock"][:] + [1]
    stock[C1], stock[M], stock[C3] = 2, 3, 3
    assert reported == dict(ids=ids, near=near, priority=order, stock=stock, hand=hand)
    return {**lab, **reported}


def replay(lab, code, row, fuel):
    """An optional contact pair on each edge, then ordinary alternating service."""
    ids = lab["ids"] + [lab["sink"]]
    send = [[ids.index(v) for v in ds] for ds in lab["near"]]
    take = [[ids.index(v) for v in ds if v >= 0] for ds in lab["priority"]]
    lanes = [[i for i, u in enumerate(ids[:-1]) if u % 2 == side] for side in range(2)]
    hand = lab["hand"][:]
    stock = lab["stock"] + [0]
    stock[H] = fuel + 1
    words = [bytearray() for _ in send]
    known = [[0] * 12 for _ in send]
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
            if v != 12:
                out[v].append(3 + take[v].index(u))
        return {str(v): b.hex() for v, b in out.items()}

    for on, (u, v) in zip(code, [(M, C3), (C1, R)], strict=True):
        if on == "1":
            assert issue(u) == v
            receipt(v, u)
            assert issue(v) == u
            receipt(u, v)
    assert stock[H] == fuel + 1 and stock[P] == 1025
    assert stock[2:12] == lab["stock"][2:]
    full = fuel == 1024
    tests = [meter(u) for u in range(12)] if full else []
    j = step = 0
    turns = []
    while stock[12] < 1029 + fuel:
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
            if j in ((3, 4) if full else (10, 450)):
                tests.append(meter(H))
        if (H, P) in moves and j in (4, 59):
            if j == 4:
                counters = (
                    stock[:],
                    hand[:],
                    list(map(len, hist)),
                    list(map(len, words)),
                )
            turns.append([(stock[u], hand[u]) for u in (C1, M, C3, R)])
        step += 1
        assert step < 5000
    assert len(turns) == 2 and turns[0] == turns[1]
    assert stock[:12] == [1] * 12 and tests == row["tests"]
    assert row["words"] == [w.hex() for w in words]
    for v in PEERS if full else (H, M):
        assert row[str(v)] == [[x[v] for x in hist[P]], [x[P] for x in hist[v]]]
    return [bytes(z for z in w if z < 3) for w in words], counters


def jobs(ticket, u):
    return len(bytes.fromhex(ticket.get(str(u), "")))


def contact(lab, row, peer, j):
    """Local P receipt index, direct H credit or M stamp from that registration."""
    rank = 3 + lab["priority"][P].index(lab["ids"][H])
    positions = [y == rank for y in bytes.fromhex(row["words"][P]) if y >= 3]
    t = [i for i, direct in enumerate(positions, 1) if direct][j - 1]
    return t, row[str(peer)][0][t - 1]


def echoes(lab, row, short=False):
    for k in (0, 1):
        j = 10 + 440 * k
        sent = 12 + 770 * k
        arrival = sent + 6
        stamp = 6 + 216 * k
        assert contact(lab, row, H, j) == (arrival, 19 + 797 * k - short * k)
        assert contact(lab, row, M, j) == (arrival, stamp)
        assert row["7"][1][stamp - 1] == sent
        assert max(row["7"][0][: arrival - 1]) < stamp


def full_trial(lab, code, row):
    tickets = row["tests"]
    assert [jobs(tickets[u], u) for u in range(12)] == [a - 1 for a in lab["stock"]]
    # Predict the two settings from one next payment each on a copy.
    x = int(bytes.fromhex(tickets[M]["7"])[0] == lab["near"][M].index(lab["ids"][C1]))
    y = int("7" in tickets[C1])
    assert f"{x}{y}" == code
    q = x * y
    view = {"words": row["words"], "front": row["1"]}
    marks, (a, b) = BEAT["buyer"](lab, view, P, 570)
    _, (c, d) = BEAT["buyer"](lab, view, H, 570)
    assert a == b == d == (b[:8] * 72)[:570] and sum(b[:8]) == 3
    assert c[:4] == (1, q, 1 - q, 0)
    assert marks[3] == 5 + q and marks[4] == 7
    assert contact(lab, row, M, 3)[1] == 1 + y + q
    assert [jobs(w, H) for w in tickets[12:]] == [1023 + q, 1022]
    assert sum(c[3:58]) == 24 and c[3:-55] == c[58:]
    assert all(marks[j + 440] - marks[j] == 797 for j in range(4, 131))
    assert marks[449:451] == [813, 816]
    # Any lower initial amount must already have interrupted a full group.
    need = [3 * j - marks[j] for j in range(1, 451)]
    assert max(need) == 534 and need.index(534) == 448
    echoes(lab, row)


def compare(lab, rows, cuts):
    assert set(rows) == set(CODES)
    first = rows["00"]
    acts, cuts_at_four = zip(
        *(replay(lab, k, rows[k], 1024) for k in CODES), strict=True
    )
    assert all(c == cuts_at_four[0] for c in cuts_at_four)
    starts = cuts_at_four[0][-1]
    for k, r in rows.items():
        assert [w[2 * t :] for w, t in zip(r["words"], starts, strict=True)] == [
            w[2 * t :] for w, t in zip(first["words"], starts, strict=True)
        ]
        assert all(contact(lab, r, M, j)[1] == 4 - (k == "11") for j in range(4, 10))

    assert all(a == acts[0] for a in acts) and sum(map(len, acts[0])) == 10861
    for code, row in rows.items():
        full_trial(lab, code, row)
        assert first["words"][0] == row["words"][0]
        if code != "11":
            assert first["1"] == row["1"] and first["words"][1] == row["words"][1]
        for fuel in (533, 534):
            cut = cuts[f"{fuel}/{code}"]
            replay(lab, code, cut, fuel)
            echoes(lab, cut, fuel == 533)
            assert [jobs(w, H) for w in cut["tests"]] == [fuel - 8, fuel - 531]
            assert cut["tests"][1]["1"] == ("020001" if fuel == 534 else "0102")
            # Read H directly. With 533 the D payment slips to the next service.
            h = bytes.fromhex(cut["words"][1])
            start = [i for i, z in enumerate(h) if z == 2][448]
            assert h[start : start + 2] == bytes([2, 0])
            assert (h[start + 2] == 1) == (fuel == 534)
            assert contact(lab, cut, H, 449)[1] == 813
    assert all(first[str(u)] == rows["10"][str(u)] for u in PEERS)
    assert [u for u in range(12) if first["words"][u] != rows["10"]["words"][u]] == [
        M,
        C3,
    ]

    def marks(k):
        return BEAT["buyer"](
            lab, dict(words=rows[k]["words"], front=rows[k]["1"]), P, 570
        )[0]

    assert [
        i
        for i, (u, v) in enumerate(zip(marks("00"), marks("11"), strict=True))
        if u != v
    ] == [3]


def main():
    labs = [
        lab
        for lab in BASE["load"](HERE.parents[3] / "free.json.gz", BEAT["HASH"])
        if lab["side"] == lab["extension"] == 2
    ]
    panels = BASE["load"](HERE / "pairs.json.gz", PAIRS)
    cuts = BASE["load"](HERE / "cut.json.gz", CUT)
    assert len(labs) == 4
    for lab, (info, rows), short in zip(labs, panels, cuts, strict=True):
        compare(layout(lab, info), rows, short)
    print("16 preparations with identical 10,861 payments per panel, 32 budget tests")
    print(
        "H dates 5,5,5,6. P12 to P18 and P782 to P788. Cost 523. Full budget threshold 534."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
