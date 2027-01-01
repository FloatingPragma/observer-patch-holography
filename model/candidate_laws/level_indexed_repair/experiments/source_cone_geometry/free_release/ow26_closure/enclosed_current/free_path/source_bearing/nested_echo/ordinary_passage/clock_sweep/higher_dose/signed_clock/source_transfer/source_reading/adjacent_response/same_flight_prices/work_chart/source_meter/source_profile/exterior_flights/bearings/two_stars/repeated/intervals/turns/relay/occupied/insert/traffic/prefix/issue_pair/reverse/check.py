"""Read the six returns without using a fitted sequence of flight times."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

# Reuse the archive loader only. Match each contact by its door and ordinal here.
B = run_path(str(Path(__file__).resolve().parents[1] / "receiver.py"))


def matching(roster, words):
    send, receive = {}, {}
    back = ((7, 16), (7, 18), (33, 16), (33, 52), (35, 18), (35, 52))
    for u, v in (*back, *((v, u) for u, v in back)):
        door = roster[str(u)][0].index(v)
        inlet = 3 + roster[str(v)][1].index(u)
        out = (i for i, c in enumerate(words[u]) if c == door)
        into = (j for j, c in enumerate(words[v]) if c == inlet)
        for i, j in zip(out, into, strict=True):
            send[v, j] = (u, i)
            receive[u, i] = (v, j)
    return send, receive


def intakes(words, send, responses):
    """Check the actual six requests immediately preceding the six returns."""
    starts = {}
    for u, i, first, second in responses:
        w = words[u]
        while i and w[i - 1] < 3:
            i -= 1
        k = i
        while k and w[k - 1] >= 3:
            k -= 1
        intake = [send.get((u, m), (None, None)) for m in range(k, i)]
        a, b = [m for m, (v, _) in enumerate(intake) if v in (first, second)]
        assert b == a + 1 and (intake[a][0], intake[b][0]) == (first, second)
        starts[first, u], starts[second, u] = intake[a][1], intake[b][1]
    for u, v, w in ((16, 33, 7), (18, 7, 35), (52, 35, 33)):
        assert starts[u, w] == starts[u, v] + 1


def loops(roster, early, row):
    words = {n: bytes.fromhex(row["words"][str(n)]) for n in (7, 16, 18, 33, 35, 52)}
    send, receive = matching(roster, words)
    for j in range(72):
        # Anchor both chains at the same intake at 16.
        k = 3 + early + 6 * j
        assert words[16][k : k + 3] == bytes((3, 4, 5))
        u, a = send[16, k]
        assert u == 7 and words[7][a : a + 2] == bytes((1, 2))
        u, b = receive[7, a + 1]
        assert u == 18 and words[18][b] == 3
        end = b + 1 + int(words[18][b + 1] == 4)
        assert words[18][end] == 5
        u, c = send[18, end]
        assert u == 35 and words[35][c : c + 2] == bytes((2, 0))
        u, d = receive[35, c + 1]
        assert u == 52 and d >= 1 and words[52][d - 1 : d + 1] == bytes((3, 4))
        u, p = send[52, d - 1]
        v, q = send[16, k + 2]
        assert (u, v) == (33, 33)
        span = words[33][min(p, q) : max(p, q) + 1]
        assert span == (bytes((0, 1)) if early else bytes((1, 2, 0)))
        assert q - p == (1 if early else -2)
        if j == 54 and "journals" in row and "79" in row["journals"]:
            intakes(words, send, ((7, a, 16, 18), (35, c, 18, 52), (33, p, 16, 52)))
        # Assuming spacing tau, subtract the signed send gaps at 33, 35 and 7.
        offset = q - p + 1 + 1
        yield d, p, q, offset


def journal(row, d):
    """The journal includes the cut entry. Word indices start just after it."""
    w = bytes.fromhex(row["words"]["52"])
    log = row["journals"]["52"]
    cut = row["cuts"]["52"]
    assert len(log) == cut + 301 and d < 300
    pair = log[cut + d : cut + d + 2]
    assert [event["kind"] for event in pair] == ["credit", "credit"]
    assert [event["gateway"] for event in pair] == [7, 1]
    tip = log[cut]["clock"]["credit"] + sum(c >= 3 for c in w[: d + 1])
    assert [event["clock"]["credit"] for event in pair] == [tip - 1, tip]
    return pair


def check():
    count = Counter()
    roster = None
    for r, early, row in B["panel"]():
        if roster is None:
            roster = r
        assert roster == r
        count.update(offset for _, _, _, offset in loops(r, early, row))
    assert count == {0: 2232, 3: 2232}

    # Pair identical purchases on the two preparations. Check both source copies.
    data = B["THIRD"]["purchases"]()
    assert len(data) == 2
    matched = trials = 0
    for rows in data.values():
        for x, y in product((0, 1), repeat=2):
            late, early = (rows[f"{e}/{x}/{y}"] for e in (0, 1))
            assert late["cuts"] == early["cuts"]
            assert late["journals"] == early["journals"]
            for u in ("7", "18", "35", "52"):
                assert late["words"][u] == early["words"][u]
            n = 0
            for j, (left, right) in enumerate(
                zip(loops(roster, 0, late), loops(roster, 1, early), strict=True)
            ):
                d, p, q, lo = left
                assert right[:2] == (d, p)
                assert right[3] - lo == 3
                if d < 300:
                    pair = journal(late, d)
                    assert pair == journal(early, d)
                    n += 1
                if j != 54:
                    continue
                assert (d, p, q, right[2]) == (286 + 2 * x, 304, 302, 305)
                # Conditional illustration. In units of tau, the forward
                # sum is 1538. With equal intake spans at 16 and 18, the
                # reverse sum needs different gaps on identical readings.
                required = tuple(1538 + record[3] for record in (left, right))
                assert required == (1538, 1541)
                for row in (late, early):
                    w = bytes.fromhex(row["words"]["33"])
                    assert sum(c >= 3 for c in w[: p + 1]) == 139
                    pair = journal(row, d)
                    assert [ev["clock"]["credit"] for ev in pair] == [177 + x, 178 + x]
                    assert [ev["latestForeignCredit"] for ev in pair] == [113 + x] * 2
                    assert [ev["contact"][1:] for ev in pair] == [[0, 72], [0, 69]]
                trials += 1
            assert n == 57
            matched += n
    assert (matched, trials) == (456, 8)
    return count, matched, trials


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
