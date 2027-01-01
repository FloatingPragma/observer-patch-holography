"""Predict a response at 64 and two clock readings from the signed books of 33 and 38."""

from bisect import bisect_right
from collections import Counter
import gzip
from hashlib import sha256
import json
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "read.py"))
BURN, WORKERS = reader["BURN"], reader["WORKERS"]


def arms(doors, u, parent):
    """Pair the two reply cycles, taking each relative phase class once."""
    cycles = [signals(doors, v, u) for v in doors[u] if v in doors and v != parent]
    left, right = cycles + [[(0,)]] * (2 - len(cycles))
    for a in left:
        for b in right:
            n = lcm(len(a), len(b))
            for offset in range(gcd(len(a), len(b))):
                x = tuple(a[i % len(a)] for i in range(n))
                y = tuple(b[(i + offset) % len(b)] for i in range(n))
                yield x, y, tuple(3 - t - z for t, z in zip(x, y, strict=True))


def signals(doors, u, parent):
    """A reply to the parent occurs at the final parent call of each turn."""
    return [
        tuple(bit for m in gaps for bit in (0,) * (m - 1) + (1,))
        for x, y, gaps in arms(doors, u, parent)
    ]


def model(full):
    doors = {u: reader["CONTACTS"][u] for u in WORKERS + ([1] if full else [])}
    assert doors[33] == (96, 38, 0)
    table = list(arms(doors, 33, 38))
    assert len(table) == (1 if full else 6)
    out = []
    for x, y, gaps in table:
        assert (len(x), sum(gaps)) == ((1128, 2521) if full else (72, 161))
        for j in range(len(x)):
            a, b = j + len(x), j + len(x) + 18
            X, Y = (sum((v * 3)[a:b]) for v in (x, y))
            assert X in ({7, 8} if full else {7}) and Y in {6, 7}
            out.append(
                ((gaps * 3)[a - 49 : b], (x * 3)[a - 49 : b], X == 8, 3 * (54 - X - Y))
            )
    return out


def decoder(bank, source, target, n, after=False):
    """A suffix ending just before the 18 turns or just after. Check sharpness."""

    def fit(size):
        end = 67 if after else 49
        lut = {}
        for row in bank:
            key = row[source][end - size : end]
            if lut.setdefault(key, row[target]) != row[target]:
                return None
        return lut

    assert fit(n - 1) is None
    answer = fit(n)
    assert answer is not None
    return answer


def calibration():
    long, short = model(True), model(False)
    for bank, n in [(long, 46), (long + short, 49)]:
        gap_to_ticks = decoder(bank, 0, 3, n)
        gap_to_flag = decoder(bank, 0, 2, n)
        bit_to_flag = decoder(bank, 1, 2, n)
    for source, k in [(0, 23), (1, 3)]:
        readout = decoder(long + short, source, 2, 18, after=True)
        reduced = {row[source][-18:] for row in short}
        special = {key for key, yes in readout.items() if yes}
        assert len(special) == k and set(readout) - reduced == special
        assert {row[source][49:66] for row in long} <= {
            row[source][49:66] for row in short
        }
    assert Counter(q for _, _, event, q in long if event) == {117: 18, 120: 6}
    active = [row + (3 * row[0][-1],) for row in long if row[2]]
    closing = decoder(active, 0, 4, 7)
    return gap_to_ticks, gap_to_flag, bit_to_flag, closing


def cuts(row, words, doors, issues):
    """Join the workers' books at the entrances used by the old survey."""
    core = list(doors)
    last = dict(zip(core, ((k - 1) % 3 for k in row["first"])))
    count, pairs = Counter(), {}
    period = reader["periods"](doors, 56)[0][0]
    for j in range(BURN + period):
        if j == BURN:
            start = count.copy()
        if j >= BURN and last[33] == 1 and last.get(1, 2) != 2:
            key = tuple(last[u] for u in WORKERS)
            i = bisect_right(issues, count[33] - 1) - 1
            assert issues[i] == count[33] - 1
            twins = pairs.setdefault(key, {})
            assert last[1] not in twins
            twins[last[1]] = (j, i)
        prev, u = 45, 56
        while u in doors:
            last[u] = (last[u] + 1) % 3
            v = doors[u][last[u]]
            assert words[u][count[u]] == (prev, v)
            count[u] += 1
            prev, u = u, v
    return start, count, pairs


def replay(row, predictions):
    gap_to_ticks, gap_to_flag, bit_to_flag, closing = predictions
    full = row["extended"]
    ids = row["sites"][:-4]
    doors = dict(zip(ids, row["doors"][:-4], strict=True))
    words = {}
    for u, inc, tape in zip(ids, row["incoming"][:-4], row["words"], strict=True):
        b = bytes.fromhex(tape)
        words[u] = [
            (inc[x - 3], doors[u][y]) for x, y in zip(b[::2], b[1::2], strict=True)
        ]

    def wire(u, v):
        sent = [j for j, (_, target) in enumerate(words[u]) if target == v]
        got = [j for j, (src, _) in enumerate(words[v]) if src == u]
        assert len(sent) == len(got)
        return sent, got

    a, c = wire(33, 38)
    h, received = wire(38, 33)
    anchors = dict(zip(h, received, strict=True))
    for j, k in zip(a, c, strict=True):
        r = anchors[k - 1]
        assert j - 2 <= r <= j and all(s != 38 for s, _ in words[33][r + 1 : j + 1])
    start, end, pairs = cuts(row, words, doors, a)
    gaps, bits, other = [], [], []
    for i in range(len(a) - 1):
        turn = words[33][a[i] + 1 : a[i + 1] + 1]
        assert [t for s, t in turn] == [0, 96, 38]
        senders = [s for s, t in turn]
        x, y, m = map(senders.count, (96, 0, 38))
        assert x == (senders[2] == 96) and y == (senders[1] == 0)
        delta = c[i + 1] - c[i]
        assert delta == 3 * m
        gaps.append(delta // 3)
        bits.append(x)
        other.append(y)
    chain = [wire(v, u) for u, v in [(33, 96), (96, 129), (129, 64)]]

    def test(i):
        assert 49 <= i and i + 18 < len(a)
        q = c[i + 18] - c[i]
        flag = sum(bits[i : i + 18]) == 8
        Y = sum(other[i : i + 18])
        assert a[i + 18] - a[i] == 54
        assert q == 3 * (54 - 7 - flag - Y)
        history = tuple(gaps[i - 49 : i])
        assert gap_to_ticks[history] == q
        assert gap_to_flag[history] == bit_to_flag[tuple(bits[i - 49 : i])] == flag
        if flag:
            assert closing[history[-7:]] == 3 * gaps[i + 17]
        return q, flag, Y

    marks, counts = [], Counter()
    for i, j in enumerate(a):
        if not start[33] <= j < end[33]:
            continue
        q, flag, _ = test(i)
        counts[q, flag] += 1
        if flag:
            first, last = j, a[i + 18]
            for (sent, got), turns in zip(chain, [7, 3, 1], strict=True):
                lo, hi = bisect_right(got, first), bisect_right(got, last) - 1
                assert hi - lo == turns
                first, last = sent[lo], sent[hi]
                assert last - first == 3 * turns
            (mark,) = [j for j in range(first + 1, last + 1) if words[64][j][0] == 1]
            marks.append(mark)
    period = end[64] - start[64]
    native = [j for j in range(start[64], end[64]) if words[64][j][0] == 1]
    assert sorted(j % period for j in marks) == sorted(j % period for j in native)
    assert len(marks) == (216 if full else 0)
    print("Extended", full, "reversed", row["reverse"], dict(counts))
    if full:
        assert counts[117, True] == 162 and counts[120, True] == 54
        comparison, final_turn = Counter(), Counter()
        for key, twin in pairs.items():
            (j, i), (k, other_index) = twin[0], twin[1]
            q, flag, Y = test(i)
            r, new, Z = test(other_index)
            assert not flag and Y == Z and r == q - 3 * new
            comparison[q, r] += 1
            if new:
                assert (
                    gaps[i : i + 17] == gaps[other_index : other_index + 17]
                    and bits[i : i + 17] == bits[other_index : other_index + 17]
                )
                final_turn[3 * gaps[i + 17], 3 * gaps[other_index + 17]] += 1
            if key == (0, 2, 2, 1, 2, 1, 1, 0, 1, 1, 1, 1):
                assert (j, k, i + 1, other_index + 1, q, r) == (
                    4815,
                    155418,
                    172,
                    5548,
                    120,
                    117,
                )
        assert comparison == {
            (120, 117): 1404,
            (123, 120): 468,
            (120, 120): 23868,
            (123, 123): 7956,
        }
        assert final_turn == {(9, 6): 1170, (6, 3): 702}
        print("Matched last doors", dict(comparison), "Final turn", dict(final_turn))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    decoders = calibration()
    raw = gzip.decompress((HERE / "doors.gz").read_bytes())
    assert sha256(raw).hexdigest() == reader["DIGEST"]
    for row in json.loads(raw):
        replay(row, decoders)
