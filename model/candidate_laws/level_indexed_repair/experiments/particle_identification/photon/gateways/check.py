"""Exact rank certificates for the installed gateway responses and Maxwell test face."""

import argparse
import ast
from fractions import Fraction
import gzip
import json
from math import factorial, isqrt
from pathlib import Path
import sys

LAW = Path(__file__).resolve().parents[4]
PRIME = 11
PAIR_WORDS = (
    "0",
    "1",
    "10",
    "010",
    "110",
    "0010",
    "1010",
    "1110",
    "00010",
    "10010",
    "01010",
    "01110",
)
THREE_WORDS = (
    "0",
    "1",
    "7",
    "10",
    "70",
    "71",
    "010",
    "110",
    "710",
    "170",
    "770",
    "1010",
)


def literal(file, name):
    """Read only the committed literal, without importing the numeric backend."""
    for stmt in ast.parse((LAW / file).read_text()).body:
        if isinstance(stmt, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == name for t in stmt.targets
        ):
            return ast.literal_eval(stmt.value)
    raise ValueError(f"Missing calibration {file}/{name}")


def columns(faces, numbering):
    oriented = [tuple(numbering.index(j) for j in face) for face in faces]
    successors = [{} for _ in numbering]
    for a, b, c in oriented:
        for i, j, k in ((a, b, c), (b, c, a), (c, a, b)):
            successors[i][j] = k
    opposite = [numbering.index(11 - n) for n in numbering]
    rings = []
    matrices = []
    for s in successors:
        ring = [min(s)]
        while len(ring) < 5:
            ring.append(s[ring[-1]])
        assert len(set(ring)) == 5 and s[ring[-1]] == ring[0]
        rings.append(ring)
        matrix = {}
        for rim, step, value in ((ring, 1, 1), ([opposite[j] for j in ring], 2, 4)):
            for a, i in enumerate(rim):
                j = rim[(a + step) % 5]
                matrix[j, i], matrix[i, j] = value, -value
        for i in range(12):
            matrix[12, i], matrix[i, 12] = 1, -1
        matrices.append(matrix)
    return matrices, rings


def evaluate(word, matrices):
    """D_i acts on the first twelve response coordinates by the bracket identity."""
    result = [int(i == word[-1]) for i in range(12)]
    for i in reversed(word[:-1]):
        out = [0] * 12
        for (r, c), entry in matrices[i].items():
            if r < 12 and c < 12:
                out[r] += entry * result[c]
        result = [x % PRIME for x in out]
    return result


def determinant(columns):
    a = [list(row) for row in zip(*columns)]
    value = 1
    for k in range(len(a)):
        pivot = next((j for j in range(k, len(a)) if a[j][k]), None)
        if pivot is None:
            return 0
        if k != pivot:
            a[k], a[pivot] = a[pivot], a[k]
            value = -value
        p = a[k][k]
        value = value * p % PRIME
        for j in range(k + 1, len(a)):
            scale = a[j][k] * pow(p, -1, PRIME) % PRIME
            a[j] = [(v - scale * w) % PRIME for v, w in zip(a[j], a[k])]
    return value


def characters(matrices):
    """Prove that the span of brackets is exactly the sum-zero hyperplane."""
    differences = set()
    for d in matrices:
        assert all(d[c, r] == -a for (r, c), a in d.items())
        for j in range(12):
            assert d[12, j] == 1
            col = [d.get((i, j), 0) for i in range(12)]
            # Check the two coefficients separately before specializing phi.
            for v in (1, 4):
                assert col.count(v) == col.count(-v)
            if col.count(0) == 10 and 1 in col:
                differences.add(tuple(sorted((col.index(1), col.index(-1)))))
    # The simple brackets alone contain a spanning tree of unit differences.
    assert len(differences) == 30
    reached = {0}
    for _ in range(11):
        for edge in differences:
            if reached.intersection(edge):
                reached.update(edge)
    assert reached == set(range(12))
    assert [matrices[1].get((j, 0), 0) for j in range(12)] == [
        int(j == 5) - int(j == 7) for j in range(12)
    ]


def recorded_arms(gateways):
    """Use the issuing chart, and independently match the payer and tag on receipt."""
    path = Path(__file__).resolve().parents[2] / "charge/loop/books.json.gz"
    with gzip.open(path) as f:
        packet = json.load(f)
    paths = (
        (32670726, 32670723, 32670744, 32670751),
        (32670726, 32670725, 32670748, 32670751),
    )
    results = set()
    n = 0
    for setting, cases in packet["shots"].items():
        roster = packet["rosters"][int(setting.split("/")[0])]
        for label, shot in cases.items():
            if not label.endswith("/joint"):
                continue
            n += 1
            (stage,) = shot["stages"]
            books = {int(k): bytes.fromhex(w) for k, w in stage["books"].items()}
            words = []
            for arm in paths:
                out, back = [], []
                for u, v in zip(arm, arm[1:]):
                    side = roster[str(u)][0].index(v)
                    slot = roster[str(v)][1].index(u)
                    sent = [w // 8 for w in books[u] if w % 8 == side]
                    received = [w // 8 for w in books[v] if w % 8 == 3 + slot]
                    assert len(sent) == 1 and sent == received
                    out.append(gateways[side])
                    back.append(gateways[roster[str(v)][0].index(u)])
                words.append((tuple(out), tuple(back)))
            results.add(tuple(words))
    assert n == 54
    assert results == {(((0, 0, 1), (1, 7, 7)), ((1, 7, 1), (1, 0, 1)))}
    return results.pop()


def column(matrices, sequence, source):
    """Enclose a response column with rational arithmetic and a norm bound."""
    # Distinct sparse weights ±1, ±4 encode ±1, ±phi before the modular substitution.
    zero = Fraction(0)
    vec = [(Fraction(i == source), zero) for i in range(13)]
    degree = 18
    for generator, sign in sequence:
        term = vec
        total = vec.copy()
        for k in range(1, degree + 1):
            out = [(zero, zero)] * 13
            for (r, c), entry in matrices[generator].items():
                a, b = term[c]
                if abs(entry) == 4:
                    a, b = b, a + b
                t = Fraction(sign * (1 if entry > 0 else -1), 4 * k)
                x, y = out[r]
                out[r] = (x + t * a, y + t * b)
            term = out
            total = [(x + a, y + b) for (x, y), (a, b) in zip(total, term)]
        vec = total
    precision = 10**24
    root = isqrt(5 * precision**2)
    phi_bounds = [Fraction(precision + root + d, 2 * precision) for d in (0, 1)]
    # The 24 unit entries to/from slot 12 and the two cycles give
    # ||D||_F² = 24 + 10 + 10*phi² < 64. Each exact exponential is orthogonal.
    # At t=1/4, exp(2)<8 gives this Taylor remainder for each factor.
    delta = Fraction(8 * 2 ** (degree + 1), factorial(degree + 1))
    error = (1 + delta) ** len(sequence) - 1
    for a, b in vec:
        low, high = sorted(a + b * f for f in phi_bounds)
        yield low - error, high + error


def transition(matrices, sequence, source, target):
    return next(
        pair for i, pair in enumerate(column(matrices, sequence, source)) if i == target
    )


def squared(matrices, sequence):
    low, high = transition(matrices, sequence, 0, 1)
    assert low * high > 0
    return tuple(sorted((low**2, high**2)))


def relative_trace(matrices, left, right):
    # U_right^T U_left in chronological order. Cancel the common last pulse.
    assert left[-1] == right[-1]
    seq = [(i, 1) for i in left[:-1]] + [(i, -1) for i in reversed(right[:-1])]
    bounds = [transition(matrices, seq, j, j) for j in range(13)]
    return tuple(sum(end) for end in zip(*bounds))


def wave(faces):
    """Two magnetic steps in the formal source-free face-0 fixture."""
    boundary = []
    for a, b, c in faces:
        boundary.append(
            {
                tuple(sorted((i, j))): 1 if i < j else -1
                for i, j in ((a, b), (b, c), (c, a))
            }
        )

    def response(a):
        return [sum(sign * a.get(e, 0) for e, sign in f.items()) for f in boundary]

    held = response(boundary[0])
    assert {i: x for i, x in enumerate(held) if x} == {0: 3, 1: -1, 2: -1, 5: -1}
    assert response({e: -v for e, v in boundary[0].items()}) == [-v for v in held]
    edges = {e for f in boundary for e in f}
    assert len(edges) == 30
    for marked in range(12):
        gradient = {(i, j): int(j == marked) - int(i == marked) for i, j in edges}
        assert response(gradient) == [0] * 20
    # Formal demoA(2) = 2*demoA(1) - C^T C demoA(1), with demoA(0)=0.
    step_two = {
        e: 2 * boundary[0].get(e, 0)
        - sum(b * f.get(e, 0) for b, f in zip(held, boundary))
        for e in edges
    }
    later = response(step_two)
    assert later[0] == -6 and [later[i] for i in (1, 2, 5)] == [4] * 3
    assert later.count(-1) == 6 and later.count(0) == 10 and sum(later) == 0
    return held, later


def installed(matrices):
    sys.path.insert(0, str(LAW))
    import ports
    import numpy as np

    checked = ports.run()
    assert checked["brackets"] == 144 and checked["controlRank"] == 11
    for i, sparse in enumerate(matrices):
        for r in range(13):
            for c in range(13):
                x = sparse.get((r, c), 0)
                assert ports.A[i, r, c] == (x if abs(x) == 1 else 0)
                assert ports.B[i, r, c] == (x // 4 if abs(x) == 4 else 0)
    assert tuple(ports.gateway(i) for i in range(3)) == (0, 1, 7)
    a, b = ports.A, ports.B

    def comm(x, y):
        return x @ y - y @ x

    square = comm(b[1], b[0])
    assert np.array_equal(comm(a[1], a[0]) + square, a[5] - a[7])
    assert np.array_equal(comm(a[1], b[0]) + comm(b[1], a[0]) + square, b[5] - b[7])
    first_column = a[5, :, 0] - a[7, :, 0]
    assert dict(zip(np.flatnonzero(first_column), first_column[first_column != 0])) == {
        1: -2,
        10: 1,
        11: 1,
    }
    assert not (b[5, :, 0] - b[7, :, 0]).any()


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the gateway certificate")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--installed", action="store_true")
    args = parser.parse_args()
    faces = literal("screen.py", "FACES")
    numbering = literal("ports.py", "LEAN")
    matrices, rings = columns(faces, numbering)
    characters(matrices)
    (left, _), (right, _) = recorded_arms(tuple(numbering.index(i) for i in faces[0]))

    def evaluate_digits(w):
        return evaluate(tuple(map(int, w)), matrices)

    pair = determinant([evaluate_digits(w) for w in PAIR_WORDS])
    three = determinant([evaluate_digits(w) for w in THREE_WORDS])
    assert pair == three == 9 and (4 * 4 - 4 - 1) % PRIME == 0
    for i, rim in enumerate(rings):
        for j in rim:
            basis = [
                evaluate(tuple((i, j)[int(c)] for c in w), matrices) for w in PAIR_WORDS
            ]
            assert determinant(basis) != 0
    duplicate = [evaluate((0,) * len(w), matrices) for w in PAIR_WORDS]
    assert determinant(duplicate) == 0
    first, second = wave(faces)
    low, high = squared(matrices, ((0, -1), (1, -1), (0, 1), (1, 1)))
    assert Fraction("0.01377993294") < low < high < Fraction("0.01377993302")
    for word, minimum, maximum in (
        (left, "0.02391908282", "0.02391908289"),
        (right, "0.00420223975", "0.00420223979"),
    ):
        lo, hi = squared(matrices, [(i, 1) for i in word])
        assert Fraction(minimum) < lo < hi < Fraction(maximum)
        print(word, "squared transfer in", (minimum, maximum))
    low, high = relative_trace(matrices, left, right)
    print("Trace of relative transport", float(low), float(high))
    assert Fraction("6.78143089") < low < high < Fraction("6.78143090")
    for power in (1, 2):
        lo, hi = ((1 + (v / 13) ** power) / 2 for v in (low, high))
        print("Conditional bright probability, power", power, float(lo), float(hi))
    if args.installed:
        installed(matrices)
    print(f"Pair determinant {pair}, triple determinant {three} modulo {PRIME}.")
    print(
        "60 directed adjacent pairs span; duplicate-command control has zero determinant."
    )
    print(
        "Installed four-pulse transition squared lies in (0.01377993294, 0.01377993302)."
    )
    print(
        "Formal Maxwell fixture: face 0 reads 3; faces 1, 2, 5 read -1; other faces read 0."
    )
    print(
        "Following step, all nonzero face readings:",
        {i: v for i, v in enumerate(second) if v},
    )


if __name__ == "__main__":
    main()
