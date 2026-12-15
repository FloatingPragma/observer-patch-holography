"""One-marker charge from two layers. Exact operators, either sweep origin.

Let P_j project onto the odd difference at edge j. On a path with one
marker, disjoint projectors annihilate and P_a P_b P_a=P_a/4 on adjacent
edges. Thus the interior score at the meeting of upcoming a and other b is
2(P_a+P_b)−2(1+i)P_b P_a−2(1−i)P_a P_b. Include 2P at each end.
Every edge occurs twice. Writing P,R for the sums on the two matchings,
the total is 4(P+R)−2(1+i)RP−2(1−i)PR, exactly the stated sweep polynomial
for F=(I−(1+i)R)(I−(1+i)P). This proves the formula for every length ≥2.

The skew pairing uses only period two and unitarity. Its identification
with the sum of site scores needs the separate marker argument above.
"""

from itertools import combinations
import sympy as sp

ii = sp.I
phase = (1 + ii) / sp.sqrt(2)


def operators(n, first, count=1):
    words = list(combinations(range(n), count))
    eye = sp.eye(len(words))

    def swap(j):
        def move(i):
            return 2 * j + 1 - i if i in (j, j + 1) else i

        return eye.extract(
            [words.index(tuple(sorted(map(move, w)))) for w in words], range(len(words))
        )

    trans = [swap(j) for j in range(n - 1)]
    odd = [(eye - s) / 2 for s in trans]
    turns = [(1 - ii) * (eye + ii * s) / 2 for s in trans]
    # The local score used in six_radii.scores and test_stress_balance.chain.
    total = 2 * (odd[0] + odd[-1])
    for j in range(1, n - 1):
        a, b = (j, j - 1) if j % 2 == first else (j - 1, j)
        total += odd[a] + 2 * turns[a].H * odd[b] * turns[a]

    def layer(h):
        # Independent path permutation on one marker, product otherwise.
        if count == 1:
            perm = list(range(n))
            for j in range(h, n - 1, 2):
                perm[j], perm[j + 1] = j + 1, j
            return (1 - ii) * (eye + ii * eye.extract(perm, range(n))) / 2
        out = eye
        for t in turns[h::2]:
            out = t * out
        return out

    a, b = layer(first), layer(1 - first)
    f = (b * a).expand()
    q = (2 * eye - (1 - ii) * f - (1 + ii) * f.H).expand()
    # Maps from u_t to z_{t+r} after cancelling the common phase at t.
    prev, now, nxt, later = phase * b.H, eye, phase.conjugate() * a, -ii * f
    w = (phase * nxt - phase.conjugate() * prev).expand()
    w_next = (phase * later - phase.conjugate() * now).expand()
    form = (now.H * w_next - nxt.H * w).expand()
    assert (form - form.H).expand().is_zero_matrix
    assert (q + sp.sqrt(2) * form).expand().is_zero_matrix
    return a, q, total.expand()


def test_endpoints_and_time_pairing():
    for n in range(2, 10):
        layers = [operators(n, h) for h in (0, 1)]
        for h, (a, q, direct) in enumerate(layers):
            assert q == direct
            assert (a.H * layers[1 - h][1] * a - q).expand().is_zero_matrix


def test_two_marker_limit():
    # On four sites two disjoint pairs may both be odd.
    _, q, total = operators(4, 0, 2)
    # Launch markers at 0 and 2 (the second pair in combinations order).
    assert (q[1, 1], total[1, 1]) == (3, 4)
