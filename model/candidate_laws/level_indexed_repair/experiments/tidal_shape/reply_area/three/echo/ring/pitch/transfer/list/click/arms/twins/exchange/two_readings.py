"""Two simultaneous sponsor readings of signed currents in one aperture."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "three_probes.py"))
J = run_path(str(HERE / "current_gate.py"))
FIT = run_path(str(HERE / "fit.py"))
ARCHIVE = HERE / "two_readings.json.gz"
DIGEST = "30251170b43298fcbcd99198dc8603ec7d034cbc3ab37ac8ed466e6fff42b2b5"
BOTH = ((113, 118), (114, 118), (113, 119), (114, 119))
UPPER = ((115, 118), (116, 119))
LOWER = ((117, 117), (118, 116))
CONTROL = (114, 117)


def cases():
    for p, s, a, c in product((False, True), (0, 4, 10, 17), (0, 1), (0, 1)):
        for e, f in BOTH + UPPER + LOWER + (CONTROL,):
            yield p, s, a, c, e, f


def orders(s, a, c, e, f):
    todo = T["D"]["plan"](s, a, c, f)
    todo[8][-1] = (e + 6 * s, 1)
    return todo


def stop(s, e, i):
    return 41 + 2 * s + i


def acquire():
    return list(T["acquire"](jobs=cases(), orders=orders, stop_at=stop))


def records():
    data = decompress(ARCHIVE.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    rows = json.loads(data)
    assert [tuple(r[:6]) for r in rows] == list(cases())
    if "--native" in sys.argv:
        assert rows == acquire()
    return rows


def read(row):
    p, s, a, c, e, f, log, raw, at19, at40, bills = row
    books = tuple(map(bytes.fromhex, raw))
    T["D"]["verify_log"](log, books, orders(s, a, c, e, f))
    assert T["D"]["P"]["G"]["REPORTS"](p, books) == [at40[0], at19[0]]
    active = (e, f) != CONTROL
    g = T["S"]["sample"](books[5], 10, 54 + 3 * s, check_rates=True)
    assert g == 1 + 2 * (a ^ c)
    cuts = J["C"]["capture"](p, s, books)
    upper, lower = J["paths"](cuts, books)
    earlier = J["C"]["window"](cuts, 72, 1)[0][0] ** 2
    k = 42 + 2 * s
    path = int(at40[0][k - 2] == k - 4)
    excess = at19[0][k - 1] - (k - 2)
    pair = (e, f)
    if pair in BOTH:
        assert (upper, lower) == (1, g - 2)
        assert path == int(e == 114)
    elif pair in LOWER:
        assert (upper, lower) == (0, 1) and path == 0
    else:
        assert (upper, lower) == (1, 0) and path == 1
    assert earlier == 2 * (3 - g)
    assert excess == int(active and g == 1)
    assert len(bills) == 3
    assert [len(bytes.fromhex(t[1])) for t in bills] == [
        401 - 10 * s - 5 * i for i in range(3)
    ]
    assert T["S"]["turns"](books[7])[k - 2] == 78 + 4 * s + int(
        pair in LOWER and not excess
    )
    assert at40[0][k - 2] == 38 + 2 * s + (
        0 if path else -1 if pair in LOWER and excess else 1
    )
    if pair in BOTH:
        assert (upper - lower) ** 2 == 4 * excess
    prediction, r, paid, prices, arrivals, sends = FIT["forecast"](
        *row[:6], orders(s, a, c, e, f)
    )
    assert prediction == raw and sorted(paid) == sorted(log)
    assert (r[0], r[7]) == (at19[0], at40[0])
    for i, (pos, word, rc) in enumerate(bills):
        assert pos == T["S"]["receipt"](books[0], stop(s, e, i)) and rc == 8
        assert bytes.fromhex(word) == bytes(j % 3 for j in range(prices[pos]))
    return upper, lower, path, excess


def joint(block):
    # Rows are preparations, columns labelled by the joint binary result (P,Z).
    # A single apparatus independent of the preparation, no extra register.
    labels = list(product((0, 1), repeat=2))
    states = [(1, 0), (0, 1), (1, 1), (1, -1)]

    def matrix(bias=False):
        result = []
        for state in states:
            x, y = block[state]
            weights = (2, 1) if bias and state == states[0] else (1, 1)
            result.append(
                [
                    F(weights[0] * (k == x) + weights[1] * (k == y), sum(weights))
                    for k in labels
                ]
            )
        return result

    def products(m):
        # Exactly two non-vanishing determinant terms of the squared moduli.
        from itertools import permutations
        from math import prod

        return sorted(
            q
            for pi in permutations(range(4))
            if (q := prod(m[i][j] for i, j in enumerate(pi)))
        )

    balanced = matrix()
    assert products(balanced) == [F(1, 16)] * 2
    assert products(matrix(True)) == [F(1, 24), F(1, 12)]
    # Prepare the difference of two coordinate vectors, divided by sqrt(2).
    # Compression to sum-zero preserves each state and every probability.
    projector = [[F(i == j) - F(1, 4) for j in range(4)] for i in range(4)]
    for row in balanced:
        i, j = [a for a, prob in enumerate(row) if prob]
        state = [int(k == i) - int(k == j) for k in range(4)]
        assert [
            sum(q * x for q, x in zip(v, state, strict=True)) for v in projector
        ] == state
        assert [F(x * x, 2) for x in state] == row


def check(rows):
    groups, prior, full = {}, {}, {}
    for row in rows:
        p, s, a, c, e, f, log, raw, at19, at40, bills = row
        val = read(row)
        A, B, P, Z = val
        k = 42 + 2 * s
        end = T["S"]["receipt"](bytes.fromhex(raw[0]), k)
        before = raw[0][: 2 * end], at19[0][: k - 1], bills
        key = p, s, e, f
        assert prior.setdefault(key, before) == before
        if (e, f) in BOTH:
            view = raw[7], at40
            assert full.setdefault(key, view) == view
            j = f - 118
        elif (e, f) == CONTROL:
            continue
        else:
            j = (UPPER if (e, f) in UPPER else LOWER).index((e, f))
        groups.setdefault((p, s, a, j, A, B), []).append((P, Z))
    assert len(groups) == 128 and len(full) == 32
    for p, s, a, j in product((False, True), (0, 4, 10, 17), (0, 1), (0, 1)):
        joint(
            {
                (x, y): v
                for (r, t, b, k, x, y), v in groups.items()
                if (r, t, b, k) == (p, s, a, j)
            }
        )
    for (_, _, _, _, A, B), out in groups.items():
        assert len(out) == 2
        p = F(A * A, A * A + B * B)
        z = F((A - B) ** 2, 2 * (A * A + B * B))
        assert F(sum(x for x, y in out), 2) == p
        assert F(sum(y for x, y in out), 2) == z
        counts = Counter(out)
        for i, j in product((0, 1), repeat=2):
            assert F(counts[i, j], 2) == (p if i else 1 - p) * (z if j else 1 - z)
    print(
        len(rows),
        "settings",
        len(groups),
        "pairs",
        len(full),
        "fixed path-detector journals",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(records())
