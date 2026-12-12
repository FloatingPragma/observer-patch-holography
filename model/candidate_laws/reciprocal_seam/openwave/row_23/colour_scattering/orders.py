"""Discriminate order-reversing contact from reflection and a shared itinerary."""

import argparse
from fractions import Fraction as F
import json
from math import factorial
from pathlib import Path
from subprocess import check_output

import sympy as sp

from .measure import C, HERE, I, N, R, digest, require, source, terminal


def bounds(receipt):
    K = sp.Matrix(receipt["joint"]).applyfunc(R)
    blank = sp.Matrix(receipt["independent"]).applyfunc(R)
    odd = I[:, 0] - I[:, -1]
    channels = {}
    for mu in [R(1, 4), R(4)]:
        G = terminal(K, mu)
        e = (C.T * G * C)[0] / 2
        o = (odd.T * G * odd)[0] / 2
        channels[mu] = (e, o)
        for i in range(5):
            for j in range(5 - i):
                t, u = R(i, 4), R(j, 4)
                ref = blank.copy()
                ref[0, 0] += t / N
                ref[-1, -1] += t / N
                ref[0, -1] += u / N
                ref[-1, 0] += u / N
                B = terminal(ref, mu)
                T = B.inv() * (G - B) * B.inv()
                v = 1 - t - u
                w = u - t
                require(
                    T
                    == (v * (1 + v * e) * C * C.T + w * (1 + w * o) * odd * odd.T) / 2,
                    "orientation mismatch",
                )
                require((T == sp.zeros(N - 1)) == (i == j == 2), "wrong degeneracy")
    lo, hi = channels.values()
    a, b = [x - y for x, y in zip(lo, hi)]
    require(min(a, b) > 0, "no positive separation")
    return dict(
        A=str(a),
        B=str(b),
        gap_floor=str(a * b / (2 * (a + b))),
        minimizing_hold=str(a / (a + b)),
        grid_points=15,
    )


def permutations(rows):
    separate = []
    for name in ("red", "green"):
        separate.append(
            {(s[0], j): (idle[0], swap[0]) for s, j, idle, swap, _ in rows[name]}
        )
    words = sorted({tuple(row[0]) for row in rows["both"]})
    index = {w: i for i, w in enumerate(words)}
    neighbours = [[] for _ in words]
    for start, j, idle, swap, _ in rows["both"]:
        for tag in range(2):
            require(
                separate[tag][start[tag], j] == (idle[tag], swap[tag]),
                "independent copies disagree",
            )
        neighbours[index[tuple(start)]].append(index[tuple(swap)])
    require(len(words) == 90 and all(len(n) == 10 for n in neighbours), "missing word")
    for k, n in enumerate(neighbours):
        require(sum(v != k for v in n) <= 4, "exchange norm bound")
        for h in n:
            require(n.count(h) == neighbours[h].count(k), "non-Hermitian")
    return words, neighbours


def power_series(words, neighbours, degree):
    # Exact integer powers of twice the sum of the ten odd projections.
    v = [int(w == (0, 1)) for w in words]
    for _ in range(degree + 1):
        yield v
        v = [N * z - sum(v[i] for i in adj) for z, adj in zip(v, neighbours)]


def coherent(words, neighbours):
    degree = 60
    bank = list(power_series(words, neighbours, degree))
    output = []
    for t in (F(1, 2), F(1), F(2)):
        remainder = (4 * t) ** (degree + 1) / factorial(degree + 1)
        require(remainder < F(1, 10**24), "insufficient expansion")
        # The common denominator avoids rounding before the final read.
        denominator = (2 * t.denominator) ** degree * factorial(degree)
        factor = [
            (-1) ** ((n + 1) // 2)
            * t.numerator**n
            * (2 * t.denominator) ** (degree - n)
            * (factorial(degree) // factorial(n))
            for n in range(degree + 1)
        ]
        x = [sum(f * w for f, w in zip(factor[::2], seq[::2])) for seq in zip(*bank)]
        y = [sum(f * w for f, w in zip(factor[1::2], seq[1::2])) for seq in zip(*bank)]
        p = [F(a * a + b * b, denominator**2) for a, b in zip(x, y)]
        require(abs(sum(p) - 1) <= 3 * remainder, "lost probability")
        i, j = words.index((0, 1)), words.index((1, 0))
        cross = F(-2 * (x[i] * y[j] - y[i] * x[j]), denominator**2)
        joint = p[i] + p[j]
        if t == F(1, 2):
            require(abs(cross) - 3 * remainder > F(1, 10), "no resolved coherence")
        left = sum(prob for w, prob in zip(words, p) if 0 in w and 1 not in w)
        right = sum(prob for w, prob in zip(words, p) if 1 in w and 0 not in w)
        absent = sum(prob for w, prob in zip(words, p) if 0 not in w and 1 not in w)

        def pointer(c):
            matrix = [
                [(joint + s * q * c) / 4 for q in (1, -1)] + [left / 2] for s in (1, -1)
            ]
            matrix += [[right / 2, right / 2, absent]]
            require(
                min(sum(matrix, [])) >= 0
                and abs(sum(sum(matrix, [])) - 1) <= 3 * remainder,
                "invalid local read",
            )
            mean = matrix[0][0] + matrix[1][1] - matrix[0][1] - matrix[1][0]
            return mean, [[round(float(p), 12) for p in row] for row in matrix]

        xy, active = pointer(cross)
        erased, copy = pointer(0)
        require(xy == cross and erased == 0, "sign comparison")
        output.append(
            dict(
                exposure=str(t),
                xy=round(float(xy), 12),
                ordered=active,
                dephased=copy,
                xy_erased=0,
            )
        )
    return output


def result(ldc):
    receipt = json.loads((HERE / "readings.json").read_text())
    raw = check_output(
        ["node", HERE / "contacts.mjs", ldc], input=json.dumps(source()).encode()
    )
    import hashlib

    require(
        hashlib.sha256(raw).hexdigest() == receipt["raw_sha256"], "changed contacts"
    )
    rows = json.loads(raw)
    words, neighbours = permutations(rows)
    return dict(
        inputs={
            name: digest(HERE / name)
            for name in ["readings.json", "orders.py", "ORDER.md", "Contact.lean"]
        },
        noncrossing=bounds(receipt),
        shared_decisions=2 * len(rows["both"]),
        local_sign_order=["+", "-", "blue"],
        coherent=coherent(words, neighbours),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ldc", type=Path, default=HERE.parents[6] / "large-defect-collider"
    )
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--record", action="store_true")
    mode.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    path = HERE / "orders.json"
    data = json.dumps(result(args.ldc), indent=2) + "\n"
    if args.record:
        with path.open("x") as file:
            file.write(data)
    else:
        require(path.read_text() == data, "order result differs")
    print("Verified contact bounds, common schedules and full-ring sign readings.")
