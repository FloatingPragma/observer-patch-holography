"""Brackets and turns of the twelve port answers of the cell code, at 50 decimal digits.

A law-independent calculation on the code, cited by the closing table of the gauge paper
(row "Brackets and turns of the code"). The twelve answers are H_p = P_p - Q_p on C^5, three
colours and one pair. P_p is the ray of spin one along the vertex direction n_p of the
icosahedron on the colours, Q_p the ray of spin one half along the Galois-conjugate direction
m_p on the pair. The script checks:

* P_p and Q_p are projectors, every H_p is Hermitian, and the twelve answers add up to
  diag(4, 4, 4, -6, -6);
* Tr(H_p H_q) is 2 for p = q, 0 for opposite ports and 4/5 otherwise, with the eigenvalues 10
  on the equal push, 2 six times and 2/5 five times;
* each of the 66 brackets i[H_a, H_b] lies in the real span of the twelve answers, and the
  coefficients have rank 11;
* the fifth turns U_opp(p)(-2 pi/5) U_p(2 pi/5) carry every answer into an answer by
  conjugation, keep the incidence and the orientation of the ports, and generate the 60
  rotations of the icosahedron, which move every port to every other.

Every residual is below 1e-40. The construction follows the port monitor kept with the archived
laws of this repository. Run: python3 port_code_brackets.py
"""

from __future__ import annotations

from itertools import combinations
import json

import mpmath as mp

mp.mp.dps = 50
TOL = mp.mpf("1e-40")

ROWS = (
    (0, 1, "g"), (1, "g", 0), (-1, "-g", 0), (0, -1, "-g"), (1, "-g", 0), ("g", 0, 1),
    ("-g", 0, -1), (-1, "g", 0), (0, 1, "-g"), ("g", 0, -1), ("-g", 0, 1), (0, -1, "g"),
)


def frame(g):
    """Twelve unit vectors with entries 0, +-1 and +-g, in the registered order of the ports."""
    s = mp.sqrt(1 + g * g)

    def entry(x):
        return g if x == "g" else -g if x == "-g" else mp.mpf(x)

    return [[entry(x) / s for x in row] for row in ROWS]


def zeros():
    return mp.matrix(5, 5)


def rays(n, m):
    x, y, z = n
    cross = [[0, -z, y], [z, 0, -x], [-y, x, 0]]
    p, q = zeros(), zeros()
    for i in range(3):
        for j in range(3):
            p[i, j] = ((1 if i == j else 0) - n[i] * n[j] - 1j * cross[i][j]) / 2
    u, v, w = m
    q[3, 3], q[3, 4] = (1 + w) / 2, (u - 1j * v) / 2
    q[4, 3], q[4, 4] = (u + 1j * v) / 2, (1 - w) / 2
    return p, q


def norm(a):
    return mp.mnorm(a, 1)


def dagger(a):
    return a.transpose_conj()


def trace(a):
    return sum(a[i, i] for i in range(a.rows))


def main() -> dict:
    sqrt5 = mp.sqrt(5)
    n_frame = frame((1 + sqrt5) / 2)
    m_frame = frame((1 - sqrt5) / 2)
    P, Q = zip(*(rays(n, m) for n, m in zip(n_frame, m_frame)))
    H = [p - q for p, q in zip(P, Q)]
    eye = mp.eye(5)

    def dot(a, b):
        return sum(x * y for x, y in zip(a, b))

    opposite = [min(range(12), key=lambda q, p=p: dot(n_frame[p], n_frame[q])) for p in range(12)]

    # Projectors, Hermitian answers, their sum.
    for p in range(12):
        assert norm(P[p] * P[p] - P[p]) < TOL and norm(Q[p] * Q[p] - Q[p]) < TOL
        assert norm(dagger(H[p]) - H[p]) < TOL
    total = sum(H[1:], H[0])
    assert norm(total - mp.diag([4, 4, 4, -6, -6])) < TOL

    # Trace form.
    gram = mp.matrix(12, 12)
    for p in range(12):
        for q in range(12):
            gram[p, q] = mp.re(trace(H[p] * H[q]))
            expected = 2 if p == q else 0 if q == opposite[p] else mp.mpf(4) / 5
            assert abs(gram[p, q] - expected) < TOL
    eigenvalues = sorted(mp.eigsy(gram)[0])
    expected_spectrum = [mp.mpf(2) / 5] * 5 + [mp.mpf(2)] * 6 + [mp.mpf(10)]
    assert all(abs(a - b) < TOL for a, b in zip(eigenvalues, expected_spectrum))
    ones = mp.matrix([1] * 12)
    assert norm(gram * ones - 10 * ones) < TOL

    # The 66 brackets lie in the real span of the answers.
    coefficients = mp.matrix(66, 12)
    worst = mp.mpf(0)
    for k, (a, b) in enumerate(combinations(range(12), 2)):
        bracket = 1j * (H[a] * H[b] - H[b] * H[a])
        rhs = mp.matrix([mp.re(trace(H[p] * bracket)) for p in range(12)])
        c = mp.lu_solve(gram, rhs)
        rebuilt = sum((c[p] * H[p] for p in range(1, 12)), c[0] * H[0])
        worst = max(worst, norm(rebuilt - bracket))
        for p in range(12):
            coefficients[k, p] = c[p]
    assert worst < TOL
    singular = sorted(mp.svd_r(coefficients, compute_uv=False), reverse=True)
    rank = sum(1 for s in singular if s > mp.mpf("1e-30"))
    assert rank == 11 and singular[11] < TOL

    # Fifth turns permute the answers and generate the rotation group.
    angle = 2 * mp.pi / 5

    def pulse(p, theta):
        e = mp.exp(1j * theta)
        return eye + (e - 1) * P[p] + (mp.conj(e) - 1) * Q[p]

    gram_n = [[dot(a, b) for b in n_frame] for a in n_frame]
    generators = []
    for p in range(12):
        turn = pulse(opposite[p], -angle) * pulse(p, angle)
        assert norm(dagger(turn) * turn - eye) < TOL
        perm = []
        for q in range(12):
            moved = turn * H[q] * dagger(turn)
            target = min(range(12), key=lambda r, moved=moved: norm(moved - H[r]))
            assert norm(moved - H[target]) < TOL
            perm.append(target)
        assert sorted(perm) == list(range(12))
        assert all(abs(gram_n[perm[i]][perm[j]] - gram_n[i][j]) < TOL for i in range(12) for j in range(12))
        moved_frame = mp.matrix([n_frame[perm[i]] for i in range(12)])
        orientation = mp.det(moved_frame.T * mp.matrix(n_frame) / 4)
        assert abs(orientation - 1) < TOL
        generators.append(tuple(perm))
    group = {tuple(range(12))}
    todo = list(group)
    while todo:
        current = todo.pop()
        for g in generators:
            word = tuple(g[i] for i in current)
            if word not in group:
                group.add(word)
                todo.append(word)
    assert len(group) == 60
    assert len({word[0] for word in group}) == 12

    return {
        "answers": 12,
        "sum": [4, 4, 4, -6, -6],
        "trace_values": {"same": 2, "opposite": 0, "other": "4/5"},
        "trace_spectrum": {"10": 1, "2": 6, "2/5": 5},
        "brackets_checked": 66,
        "bracket_coefficient_rank": rank,
        "largest_bracket_residual_below": "1e-40",
        "fifth_turns": len(generators),
        "rotations_generated": len(group),
        "transitive_on_ports": True,
        "digits": mp.mp.dps,
    }


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True))
