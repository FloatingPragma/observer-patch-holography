"""Recover the actual shared sign along with one local line on the fixed physical source."""

from fractions import Fraction as F
import json

from workspace import HERE, result

# Fine order is pair, then public plus/minus. Only the unequal pairs have a minus record.
PAIR = [0, 0, 1, 1, 2, 3, 3]
SIGN = [0, 1, 0, 1, 0, 0, 1]
REF = [F(x, 18) for x in [4, 4, 2, 2, 4, 1, 1]]
DIRECTION = [F(x, 2) for x in (1, 1, -1, -1, -2, 1, 1)]
SOURCE = ((0, 0), (0, 1), (1, 0), (1, 1))
T = F(1, 24)


def group(p, g):
    return [sum(v for v, i in zip(p, g) if i == j) for j in range(4)]


def tv(p, q):
    return sum(abs(x - y) for x, y in zip(p, q)) / 2


def decode(x, rows):
    return [sum(count * row[j] for count, row in zip(x, rows)) for j in range(7)]


def run():
    data = json.loads((HERE / "spectral-cap.json").read_text())
    arms = data["held_variations"]["native"]["pair_word_banks"]
    raw = [[a[i][s] for i, s in zip(PAIR, SIGN)] for a in arms]
    input_laws = [[p + s * T * q for p, q in zip(REF, DIRECTION)] for s in [-1, 1]]
    records = []
    for side in (0, 1):
        g = [2 * SOURCE[i][side] + s for i, s in zip(PAIR, SIGN)]
        base = group(REF, g)
        slope = group(DIRECTION, g)
        same = [
            [p / base[i] if j == i else F(0) for p, j in zip(REF, g)] for i in range(4)
        ]
        # Route the two changing coarse bins into the increasing/decreasing fine cells.
        # The unchanged coarse bins reconstruct the nonnegative remainder of the reference.
        down = slope.index(F(-1, 2))
        up = slope.index(F(1, 2))
        rows = [[] for _ in range(4)]
        for i, mask in (
            (up, [q > 0 for q in DIRECTION]),
            (down, [q < 0 for q in DIRECTION]),
        ):
            mass = sum(p for p, b in zip(REF, mask) if b)
            rows[i] = [p / mass if b else F(0) for p, b in zip(REF, mask)]
        den = 1 - base[up] - base[down]
        remainder = [
            (p - base[up] * u - base[down] * v) / den
            for p, u, v in zip(REF, rows[up], rows[down])
        ]
        for j in range(4):
            if not rows[j]:
                rows[j] = remainder
        assert all(sum(row) == 1 and min(row) >= 0 for row in rows)
        assert decode(base, rows) == REF
        coarse = [group(p, g) for p in input_laws]
        loss = (tv(*input_laws) - tv(*coarse)) / 2
        errors = [tv(decode(c, rows), p) for c, p in zip(coarse, input_laws)]
        assert max(errors) == loss == 3 * T / 2
        preserving = max(tv(decode(c, same), p) for c, p in zip(coarse, input_laws))
        empirical = [group(a, g) for a in raw]
        total = sum(raw[0])
        # Score the fixed positive-derivative event in each fine/coarse alphabet.
        # Their excess divided by two is the data-processing lower bound in expectation.
        fin_delta = sum(b - a for q, a, b in zip(DIRECTION, *raw) if q > 0) / total
        coarse_delta = sum(b - a for q, a, b in zip(slope, *empirical) if q > 0) / total
        point = (fin_delta - coarse_delta) / 2
        import math

        # Each record's difference of event indicators is in [-1,1].
        width = 2 * math.sqrt(math.log(2 * 1000 / 0.005) / (2 * total))
        assert point - width < loss < point + width
        records.append(
            dict(
                known_endpoint=side,
                coarse_laws=[[str(v) for v in row] for row in coarse],
                counted_arms=empirical,
                exact_lower=str(loss),
                unrestricted_decoder=[[str(v) for v in row] for row in rows],
                unrestricted_errors=[str(z) for z in errors],
                preserving_reference_decoder_upper=str(preserving),
                counted_witness=point,
                simultaneous_99=[point - width, point + width],
            )
        )
    return dict(
        fine_source_reference=[str(v) for v in REF], amplitude=str(T), receipts=records
    )


if __name__ == "__main__":
    result("row19_overlap/public-recovery", run())
