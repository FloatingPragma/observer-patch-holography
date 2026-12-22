"""Enclose a full 12-by-12 exterior probability minor using the explicit native rotations."""

import argparse
from decimal import Decimal, ROUND_FLOOR
from itertools import product
import json
from pathlib import Path
from mpmath import iv
import certify as original

HERE = Path(__file__).resolve().parent
ABC = list(product(range(3), repeat=4))
NODES = original.NODES
SCHEDULE = original.SCHEDULE
PROBES = ((0, 1), (1, 5), (1, 7))


def factor(gram, edge, bit):
    i, j = map(NODES.index, edge)
    return [(1 + (1 - 2 * bit) * gram[xyz[i], xyz[j]] ** 2) / 2 for xyz in ABC]


def proceed(frames, exposure, word, weights, turns):
    frames = frames.copy()
    weights = weights.copy()
    for edge, bit in zip(exposure, word, strict=True):
        a, b = edge
        next_weights = factor(frames[a].T * frames[b], edge, bit)
        weights = [x * y for x, y in zip(weights, next_weights, strict=True)]
        if bit:
            frames[a] = turns[edge] * frames[a]
            frames[b] = turns[edge] * frames[b]
    return frames, weights


def compact(x):
    val = Decimal(str(float(x.mid)))
    step = Decimal(1).scaleb(val.copy_abs().adjusted() - 9)
    low = (val / step).to_integral_value(rounding=ROUND_FLOOR) * step - step
    high = low + 3 * step
    assert iv.mpf(str(low)).b <= x.a and x.b <= iv.mpf(str(high)).a
    return [str(low), str(high)]


def determinant(rows):
    table = [r.copy() for r in rows]
    sign = 1
    det = iv.mpf(1)
    for j in range(len(rows)):
        pivot = max(range(j, len(rows)), key=lambda i: abs(float(table[i][j].mid)))
        if pivot != j:
            table[j], table[pivot] = table[pivot], table[j]
            sign = -sign
        d = table[j][j]
        assert d.b < 0 or d.a > 0
        det *= d
        for i in range(j + 1, len(rows)):
            ratio = table[i][j] / d
            for k in range(j + 1, len(rows)):
                table[i][k] -= ratio * table[j][k]
    return sign * det


def run():
    cal = json.loads((HERE / "exterior.json").read_text())
    recipes = cal["measured_words"]
    turns = {e: original.active(e) for e in set(SCHEDULE) | set(PROBES)}
    banks = [
        proceed(
            {p: iv.eye(3) for p in NODES},
            SCHEDULE,
            [(w >> j) & 1 for j in range(4)],
            [iv.mpf(1) for _ in ABC],
            turns,
        )
        for w in range(16)
    ]
    rows = []
    for indices, word in recipes:
        assert 1 <= len(indices) <= 2
        times = [PROBES[i] for i in indices]
        a = [iv.mpf(0) for _ in range(81)]
        for frames, prior in banks:
            _, passed = proceed(frames, times, word, prior, turns)
            a = [x + y for x, y in zip(a, passed, strict=True)]

        def freq(i, j, k):
            p = 9 * i + 3 * j + k
            return sum(a[3 * p : 3 * p + 3]) / 3

        rows.append(
            [
                freq(i, j, k) + freq(i, 2, 2) - freq(i, j, 2) - freq(i, 2, k)
                for i, j, k in product(range(3), range(2), range(2))
            ]
        )
    det = determinant(rows)
    assert det.a > 0 or det.b < 0
    return dict(precision=iv.dps, sources=len(rows), determinant=compact(det))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = run()
    out = HERE / "exterior-rank.json"
    if parser.parse_args().write:
        out.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(out.read_text())
    print(
        "Certified the two-contact exterior response minor from the native matrices.",
        data["determinant"],
    )
