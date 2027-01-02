"""Check both registered pairs and reconstruct the partial turn from signed records."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "early.py"))
D = E["R"]["D"]
START = E["R"]["S"]["START"][0]
DIGEST = "1f4c8e365fab5ed2255ab3387ddfc6c5e4d2493ba760491f2aff34217769c0cf"
BASE = (96, 288, 189, 279, 648, 409, 579, 216)
STEP = (12, 36, 9, -9, -36, 17, -17, -12)


def target(x):
    return {u: n + Q(x * d, 104) for u, n, d in zip(D, BASE, STEP, strict=True)}


def check_turn(x, words, opening):
    # Compare the balanced prediction to the measured count using just
    # partial turns. Every noncollector arc appears once in a full turn.
    count = dict(zip(D, E["R"]["counts"](words), strict=True))
    prediction = target(x)
    tail = dict.fromkeys(D, 0)
    average = dict.fromkeys(D, 0)
    end = []
    for (u, doors), hand, w in zip(D.items(), opening, words, strict=True):
        grant = x if u == 3 else 1040 - x if u == 10 else 0
        issued = [k for k in bytes.fromhex(w) if k < 3]
        assert len(issued) == count[u] + grant
        assert issued == [(hand + j) % 3 for j in range(len(issued))]
        end.append((hand + len(issued)) % 3)
        for door, v in enumerate(doors):
            if v:
                average[v] += (prediction[u] + grant) / 3
                tail[v] += int((door - hand) % 3 < len(issued) % 3) - Q(
                    len(issued) % 3, 3
                )
    assert average == prediction
    delta = {u: count[u] - prediction[u] for u in D}
    assert all(
        delta[v] == tail[v] + sum(delta[u] / 3 for u in D if v in D[u]) for v in D
    )
    return count, end


def check_rank(counts):
    # An unchanged anchor and a fresh contrast in each new column.
    settings = (2, 3, 4, 5, 7, 0)
    stations = (40, 3, 8, 23, 19, 21)
    for k, u in enumerate(stations):
        seq = [counts[x][u] for x in settings]
        assert seq[0] > 0
        if k:
            assert len(set(seq[:k])) == 1 and seq[k] != seq[0]
    assert [tuple(counts[x][u] for u in (40, 8, 23, 19)) for x in (2, 4, 5, 7)] == [
        (216, 287, 647, 96),
        (216, 288, 647, 96),
        (216, 288, 646, 96),
        (216, 289, 646, 97),
    ]
    assert all(counts[x] == target(x) for x in range(0, 1041, 104))
    # Last used doors in a proposed vector of whole turns lead to collection.
    last = {u: D[u][h - 1] for u, h in zip(D, START, strict=True)}
    for u in D:
        for _ in D:
            if not u:
                break
            u = last[u]
        assert not u


def check():
    early = E["read"]()
    repeated = E["R"]["read"](HERE / "cancel.json.gz", DIGEST)
    assert len(early) == len(repeated) == 2
    seen = 0
    for (key, *rows), (again, *pairs) in zip(early, repeated, strict=True):
        assert key == again
        old = {x: record for x, _, _, _, record in rows}
        counts = {}
        for x, (words, _) in old.items():
            counts[x], _ = check_turn(x, words, START)
        check_rank(counts)
        assert [(x, y) for x, y, *_ in pairs] == [
            (a, b)
            for z in (104, 106)
            for i in range(8)
            for a, b in ((i, z - i), (z - i, i))
        ]
        for x, y, first, second in pairs:
            if x in old:
                assert first[:2] == old[x]
            initial = list(START)
            total = dict.fromkeys(D, 0)
            for amount, (words, _, end) in zip((x, y), (first, second), strict=True):
                n, h = check_turn(amount, words, initial)
                assert h == end
                initial = h
                total = {u: total[u] + n[u] for u in D}
            # Concatenation preserves the initial record of both readers.
            joined = [a + b for a, b in zip(first[0], second[0], strict=True)]
            raw = [a + b for a, b in zip(first[1], second[1], strict=True)]
            books = E["P"]["decode"](joined, key[0])
            marks = E["B"]["propagate"](books, E["B"]["payments"](books))
            assert [marks[19], marks[40]] == E["F"]["clip"](raw, [121, 122])
            reset = x + y == 104
            expected = (
                (204, 612, 387, 549, 1260, 835, 1141, 420)
                if reset
                else (204, 611, 386, 548, 1259, 835, 1140, 420)
            )
            assert tuple(total.values()) == expected
            d = sum(b < 3 for b in bytes.fromhex(joined[6]))
            assert (d - total[3], d) == ((104, 1245) if reset else (106, 1246))
            assert tuple(initial) == (START if reset else (1, 2, 2, 1, 2, 0, 0, 2))
            assert all(total[u] == counts[104][u] + counts[x + y - 104][u] for u in D)
            if x == 2:
                assert n[8] == (325 if reset else 324)
            seen += 1
    assert seen == 64
    print(
        "64 pairs, two orders, two priorities. 8 reads 325 after 2 then 102, 324 after 2 then 104."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check()
