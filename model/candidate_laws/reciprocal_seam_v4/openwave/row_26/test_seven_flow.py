"""One marked colour in A…G. Independent all-column and coherent controls.

Stop 5 is prepared directly or by the unitary preimage of the first five
visits. Read the six signed local instruments on fresh terminal copies.
Other copies go through CD/BF then AB/DE without an intermediate readout.
"""

from itertools import combinations
import sympy as s


A, B, C, D, E, F, G = range(7)
ID = s.eye(7)
H = s.sqrt(2) / 2
Z = s.diag(1, -1)
X = s.Matrix([[0, 1], [1, 0]])
Y = s.Matrix([[0, -s.I], [s.I, 0]])
DIRECTIONS = (X, H * (-X + Y), X, Y, H * (-X + Y), H * (X + Y))
POINTS = s.Matrix(
    [[0, -2, 0], [1, -1, 1], [0, 0, 0], [1, 1, 1], [0, 2, 0], [3, -1, 0], [3, 1, 0]]
)
N = [ID[:, k] * ID[k, :] for k in range(7)]


def swap(i, j):
    col = list(range(7))
    col[i], col[j] = j, i
    return ID[:, col]


def visit(i, j):
    return (ID + s.I * swap(i, j)) / (1 + s.I)


U = visit(C, D) * visit(B, F)
V = visit(A, B) * visit(D, E) * U


def reduced(factors):
    # Product of full one-site effects, restricted only after taking the
    # product. Multiplying their one-marker compressions instead would fail.
    def entry(i, j):
        if i != j and (i not in factors or j not in factors):
            return 0
        return s.prod(m[int(i == k), int(j == k)] for k, m in factors.items())

    return s.Matrix(7, 7, entry)


def clean(a):
    return a.applyfunc(s.expand)


def test_exact_both_tilts_all_inputs():
    for z, t in [(H, H), (s.Rational(1, 2), s.sqrt(3) / 2)]:
        settings = [z * Z + t * w for w in DIRECTIONS]
        assert all(clean(o * o) == s.eye(2) and o == o.H for o in settings)
        mu = [reduced({k: o}) for k, o in enumerate(settings)]
        n = [clean((ID - q / z) / 2) for q in mu]
        assert n == N[:6]

        def corr(i, j):
            table = reduced({i: settings[i], j: settings[j]})
            if z == H:
                return clean(table - ID / 2 + n[i] + n[j])
            return clean(s.Rational(2, 3) * (table + ID / 4 - (mu[i] + mu[j]) / 2))

        cd = (n[C] - n[D]) / 2 + corr(C, D)
        bf = (n[B] - n[F]) / 2 - corr(B, F)
        ab = (n[A] - n[B] + bf) / 2 + H * (corr(A, B) + corr(A, F))
        de = (n[D] - n[E] + cd) / 2 + H * (corr(D, E) + corr(C, E))
        for expected, oper in [
            (cd, N[C] - U.H * N[C] * U),
            (bf, N[B] - U.H * N[B] * U),
            (ab, N[A] - V.H * N[A] * V),
            (de, V.H * N[E] * V - N[E]),
        ]:
            assert clean(expected - oper) == s.zeros(7)
        predicted = [ab + cd + 2 * bf - de, ab + cd + de, ab + cd - bf - de]
        for k, delta in enumerate(predicted):
            position = s.diag(*POINTS[:, k])
            assert clean(delta - (V.H * position * V - position)) == s.zeros(7)


def test_stationary_and_opposite_arms():
    # Add a purely imaginary B,F entry to the stationary uniform comparison.
    for sign in [-1, 1]:
        pair = (ID[:, B] + sign * s.I * ID[:, F]) / s.sqrt(2)
        state = (ID - N[B] - N[F] + 2 * pair * pair.H) / 7
        assert state.trace() == 1 and state == state.H
        for i, j in combinations(range(7), 2):
            odd = (ID - swap(i, j)) / 2
            assert (state * odd).trace() == s.Rational(1, 7)
        assert state.diagonal() == (ID / 7).diagonal()
        assert (state * reduced({B: X, F: Y})).trace() == sign * s.Rational(2, 7)
        cycle = swap(B, F) * swap(A, B)
        assert (state * (s.I * (cycle - cycle.H) / 2)).trace() == -sign * s.Rational(
            1, 7
        )
        assert clean(U * pair * pair.H * U.H) == N[F if sign == 1 else B]
        end = clean(V * state * V.H)
        assert (end - state).diagonal() * POINTS / 2 == sign * s.Matrix(
            [[5, 1, -1]]
        ) / 28


def test_all_single_frequencies_through_six():
    # K is purely imaginary at stop five. The raw single frequencies
    # are also blind at every earlier stop and at the next one.
    j = ID[:, D] * ID[E, :] + ID[:, E] * ID[G, :]
    k = s.I * (j - j.H)
    assert k.eigenvals() == {0: 5, s.sqrt(2): 1, -s.sqrt(2): 1}
    q = ID
    operators = [q]
    for backwards in (
        visit(B, C),
        visit(D, G),
        visit(A, B) * visit(D, E),
        U,
        visit(B, C),
    ):
        q = backwards.H @ q
        operators.append(q)
    for sign in [-1, 1]:
        state = (2 * ID + sign * k) / 14
        for op in operators + [U]:
            assert clean(op * state * op.H).diagonal() == (ID / 7).diagonal()
        for i, j in combinations(range(7), 2):
            assert (state * (ID - swap(i, j)) / 2).trace() == s.Rational(1, 7)
        delta = clean(V * state * V.H - state)
        assert delta.diagonal() == sign * (N[D] - N[E]).diagonal() / 28
        assert delta.diagonal() * POINTS / 2 == sign * s.Matrix([[1, -1, 1]]) / 56

    # Infinitesimal variations in all three velocity coordinates around
    # ID/7 are possible if one keeps the complete singles history to five.
    def row(effect):
        return [
            s.expand(effect[i, j]).as_real_imag()[1]
            for i, j in combinations(range(7), 2)
        ]

    table = s.Matrix([row(op.H * at * op) for op in operators for at in N])
    velocity = POINTS.T * s.Matrix([row(V.H * at * V) for at in N])
    assert table.rank() == 7
    assert table.col_join(velocity).rank() == 10
