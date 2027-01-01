"""Test a one-bit correction to the date of 16's receipt from 33."""

from collections import Counter
from pathlib import Path
from runpy import run_path

B = run_path(str(Path(__file__).resolve().parents[1] / "receiver.py"))
A, C = B["A"], B["T"]["C"]
UNIT = 1536  # One integer step is tau.
PERIOD = 12 * UNIT
HALF = UNIT // 2
# First intake after the cut and inclusive ranges for receipts and sends.
WINDOW = {
    16: (-1, (0, 86), (0, 71)),
    7: (-2, (-1, 71), (-1, 70)),
    18: (-2, (-1, 70), (-1, 70)),
    29: (-1, (0, 71), (0, 71)),
    33: (-1, (0, 85), (-1, 70)),
    35: (-2, (-2, 70), (-1, 70)),
    52: (-2, (0, 71), (-2, 85)),
}


def chart(u, word, shift=3):
    """Date events using this word up to and including the current contact."""
    origin, rx, tx = WINDOW[u]
    j = origin - 1
    z = paid = rank = 0
    incoming = False
    flag = 0
    for i, c in enumerate(word):
        if u == 16 and i == 1:
            flag = int(c == 5)
        if c >= 3:
            if not incoming:
                j += 1
                n = 0
                past = paid
            incoming = True
            if rx[0] <= j <= rx[1]:
                if u in (33, 35):
                    value = 11 * HALF + n * UNIT
                    if c == 4:
                        value += 3 * past - int(u == 35)
                elif u == 52:
                    value = -3 * HALF + 1 + (c - 3) * (UNIT + 2)
                else:
                    value = {
                        16: -2 * UNIT,
                        7: 3 * UNIT,
                        18: -2 * UNIT + 1,
                        29: 3 * UNIT + 1,
                    }[u] + (c - 3) * UNIT
                    if u == 16 and c == 5:
                        value += flag * shift
                yield i, PERIOD * j + value
            n += 1
            paid += int(c == 4)
        else:
            z += 1
            if incoming:
                rank = 0
            incoming = False
            if tx[0] <= j <= tx[1]:
                if u == 52:
                    value = 9 * HALF + z - 2
                elif u == 33:
                    # Door zero pays 52, door two pays 54. The 16 payment
                    # comes first or last. Use only the current issue rank.
                    value = 17 * HALF + ({0: 1, 2: 0}.get(c, -1 if rank == 0 else 2))
                else:
                    value = {
                        16: 2 * UNIT - 1,
                        7: 8 * UNIT,
                        18: 3 * UNIT - 1,
                        29: 9 * UNIT,
                        35: 19 * HALF + 1,
                    }[u] + rank
                yield i, PERIOD * j + value
            rank += 1


def dates(roster, row, shift=3):
    words = row["words"]
    fixed = {}
    spans = Counter()
    for u in WINDOW:
        w = bytes.fromhex(words[str(u)])
        out = {i: v for i, _, v in A["contacts"](words, roster, u)}
        last, prior = -2, 0
        for i, t in chart(u, w, shift):
            if w[i] < 3:
                if last + 1 == i:
                    assert t == prior + 1
                last, prior = i, t
                key = out[i]
                delta = {
                    (16, 33): 3 * HALF + 1,
                    (33, 16): 3 * HALF + 1,
                    (18, 35): HALF - 1,
                    (35, 18): HALF - 1,
                }
                val = t + 2 * UNIT + delta.get((u, key[0]), 0)
                spans[u, "send"] += 1
            else:
                key = u, i
                val = t
                spans[u, "receive"] += 1
            assert fixed.setdefault(key, val) == val, (u, i, t, key, val, fixed[key])
    return fixed, spans


def check():
    total = lines = 0
    spans = Counter()
    for roster, e, row in B["panel"]():
        fixed, measured = dates(roster, row)
        graph = C["graph"](
            row,
            roster,
            e,
            fixed=fixed,
            scale=HALF,
            flight_excess={(18, 35): HALF - 1, (35, 18): HALF - 1},
        )
        assert C["solve"](graph, 3 * HALF + 1, 3 * HALF + 1, True)
        spans.update(measured)
        total += len(graph[0]) - row["loss"]
        lines += 1
        if lines in (1, 2, 54):
            print(lines, flush=True)
    assert (lines, total) == (62, 2784198)
    return lines, total, spans


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
