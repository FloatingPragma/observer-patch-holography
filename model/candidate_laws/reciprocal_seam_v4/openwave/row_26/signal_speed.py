"""Sharp centroid speeds of a positive ordered score on the six-holder path."""

from itertools import permutations
import json
from math import isqrt
from pathlib import Path

from flint import fmpq, fmpq_poly, fmpz_mat
import numpy as np

from . import bend_action as bend

OUT = Path(__file__).with_suffix(".json")
# Coefficients of the two-root polynomial, highest degree last.
ROOTS = {
    "B": ((2, -19, 35), (9, -79, 140), (485, -4752, 9072), (6473, -70912, 143360)),
    "A": ((3, -22, 35), (9, -79, 140), (2, -19, 35), (6473, -70912, 143360)),
}


def real(x, y=None):
    """Real block representation of x+i y. All entries are integers."""
    if y is None:
        y = np.zeros_like(x)
    return fmpz_mat(np.block([[x, -y], [y, x]]).tolist())


def matrices(stock):
    words = sorted(set(permutations(stock)))
    loc = {w: j for j, w in enumerate(words)}
    eye = np.eye(len(words), dtype=int)
    swap = [
        eye[[loc[w[:k] + (w[k + 1], w[k]) + w[k + 2 :]] for w in words]]
        for k in range(5)
    ]
    twice_odd = [real(eye - s) for s in swap]
    twice_turn = [real(eye + s, s - eye) for s in swap]
    even, odd = [], []
    for i, w in enumerate(words):
        j = loc[w[::-1]]
        if i == j:
            even.append(eye[i])
        if i < j:
            even.append(eye[i] + eye[j])
            odd.append(eye[i] - eye[j])
    # Drop the constant null direction by setting one even coordinate to zero.
    bases = [real(np.stack(columns, axis=1)) for columns in (even[1:], odd)]
    stops = {}
    for stop, first in enumerate(("B", "A")):
        score = [4 * twice_odd[0]]
        for j in range(1, 5):
            k = bend.edge(j, stop)
            t = twice_turn[k]
            score.append(
                2 * twice_odd[k] + t.transpose() * twice_odd[2 * j - 1 - k] * t
            )
        score.append(4 * twice_odd[4])
        step = real(eye)
        for k in range(stop, 5, 2):
            step = twice_turn[k] * step
        # Four times Q and X. The visit itself is scaled by 8 or 4.
        stops[first] = (
            sum(score[1:], score[0]),
            sum((j * a for j, a in enumerate(score[1:], 1)), 0 * score[0]),
            step,
            8 >> stop,
        )
    return bases, stops, real(eye)


def polynomials(stock):
    """Exact characteristic polynomials in squared speed on the odd subspace."""
    (even, odd), stops, identity = matrices(stock)
    result = {}
    for first in "BA":
        q, moment, _, _ = stops[first]
        assert (even.transpose() * q * odd).is_zero()
        left = (even.transpose() * q * even).inv()
        right = (odd.transpose() * q * odd).inv()
        result[first] = []
        scale = 1
        u = identity
        stop = first
        for n in range(1, 5):
            _, _, turn, den = stops[stop]
            u = turn * u
            scale *= den
            stop = "A" if stop == "B" else "B"
            q1, x1, _, _ = stops[stop]
            assert u.transpose() * q1 * u == scale**2 * q
            step = u.transpose() * x1 * u - scale**2 * moment
            for w in even, odd:
                assert (w.transpose() * step * w).is_zero()
            d = even.transpose() * step * odd
            sq = right * d.transpose() * left * d / (n * scale**2) ** 2
            result[first].append(sq.charpoly())
    return result


def certify():
    marker = polynomials("000001")
    full = polynomials("001122")
    rows = {}
    z = fmpq_poly([0, 1])
    for first in "BA":
        rows[first] = []
        for j, (c, b, a) in enumerate(ROOTS[first]):
            p = fmpq_poly([c, b, a])
            small = marker[first][j]
            assert small == (z * p / a) ** 2
            quotient, remainder = divmod(full[first][j], small**2)
            assert not remainder
            assert all(x > 0 for x in quotient(z + fmpq(9, 25)))
            assert p(fmpq(9, 25)) < 0 and p(1) > 0
            # Bracket the speed to 1e-9 using integer squares.
            scale = 10**9
            top = (-b * scale**2 + isqrt((b * b - 4 * a * c) * scale**4)) // (2 * a)
            lower = isqrt(top)
            assert p(fmpq(lower**2, scale**2)) < 0 < p(fmpq((lower + 1) ** 2, scale**2))
            rows[first].append(lower)
    return rows


def pulse(sign):
    """Direct five-stop record for the launch amplitudes in bend_action."""
    x = np.eye(6)[0] + sign * bend.V
    data = []
    for t in range(5):

        def odd(edge, z):
            a = z[edge] - z[edge + 1]
            return (a.real**2 + a.imag**2) / 4

        q = [2 * odd(0, x)]
        for j in range(1, 5):
            k = bend.edge(j, t)
            q.append(odd(k, x) + 2 * odd(2 * j - 1 - k, bend.turn(x, k)))
        q.append(2 * odd(4, x))
        data.append(q)
        for e in range(t % 2, 5, 2):
            x = bend.turn(x, e)
    return np.array(data)


def report():
    return dict(
        holders=bend.HOLDERS,
        manifest=bend.MANIFEST,
        floor_in_billionths=certify(),
        positive_arms=dict(plus=pulse(1).tolist(), minus=pulse(-1).tolist()),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
