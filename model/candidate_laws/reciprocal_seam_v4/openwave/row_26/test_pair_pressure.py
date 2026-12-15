"""Exact dyadic comparisons on all 3^6 colour columns for pair_pressure.md."""

import numpy as np
from scipy.sparse import eye, kron


def adj(x):
    return x.conj().T


N = 6
IDENTITY = eye(3**N, format="csr")
ZERO = IDENTITY * 0
WORDS = np.arange(3**N).reshape((3,) * N)
P = [(IDENTITY - IDENTITY[WORDS.swapaxes(i, i + 1).ravel()]) / 2 for i in range(N - 1)]
T = [IDENTITY - (1 + 1j) * p for p in P]
A = T[1] @ T[3]
B = T[0] @ T[2] @ T[4]


def scores(parity):
    """The two ordered local odd comparisons, followed by the face rule."""
    q = [2 * P[0]]
    for i in range(1, N - 1):
        active = i if i % 2 == parity else i - 1
        other = 2 * i - 1 - active
        q.append(P[active] + 2 * adj(T[active]) @ P[other] @ T[active])
    q.append(2 * P[-1])
    m = [-x if i % 2 == parity else x for i, x in enumerate(q)]
    d = [ZERO] * N
    for i in range(parity, N - 1, 2):
        d[i] = d[i + 1] = P[i]
    j, k = [ZERO], [2 * d[0]]
    for i in range(N - 1):
        if i % 2 == parity:
            j.append(ZERO)
            k.append(-2 * P[i])
        else:
            left, right = q[i] - d[i], q[i + 1] - d[i + 1]
            j.append(left - right)
            k.append(left + right)
    return q, m, j + [ZERO], k + [2 * d[-1]], d


def test_all_colours_and_waits():
    for h, u in [(1, A), (0, B)]:
        q, m, j, k, d = scores(h)
        q1, m1 = scores(1 - h)[:2]
        for op in q + m + j + k:
            assert not (op - adj(op)).count_nonzero()
            assert not op[:, 0].count_nonzero()
        for i in range(N):
            next_q = adj(u) @ q1[i] @ u
            next_m = adj(u) @ m1[i] @ u
            assert not (next_q - q[i] - j[i] + j[i + 1]).count_nonzero()
            assert not (next_m - m[i] - k[i] + k[i + 1]).count_nonzero()
            assert not (next_m + m[i] - j[i] - j[i + 1]).count_nonzero()
            assert not (next_q + q[i] - k[i] - k[i + 1] - 4 * d[i]).count_nonzero()
        for side in (0, -1):
            assert not j[side].count_nonzero()
            assert not (k[side] - (0 if h else 2) * P[side]).count_nonzero()


def test_same_product_launch_as_extension():
    launch = IDENTITY[:, int("010020", 3)]  # 121131 in one-based colours
    for h, initial, expected in [
        (1, launch, [0, 1.5, -1, 1, -1, 1.5, 0]),
        (0, A @ launch, [0.5, -0.5, 1.875, -0.75, 1.875, -0.5, 0.5]),
    ]:
        k = scores(h)[3]
        assert [(adj(initial) @ op @ initial)[0, 0] for op in k] == expected


def test_end_algebra_propagates():
    # Both initial origins admit the two crossing orders, with both turn signs.
    for direction in (1, -1):
        for edge in range(N - 1):
            site = edge if direction == 1 else edge + 1
            first, last = (A, B) if edge % 2 == 0 else (B, A)
            for reverse in (False, True):
                v, w, turn = (
                    (adj(first), adj(last), adj(T[edge]))
                    if reverse
                    else (first, last, T[edge])
                )
                sweep = w @ v
                allowed = [B @ A, A @ B, adj(B @ A), adj(A @ B)]
                assert any(not (sweep - s).count_nonzero() for s in allowed)
                # V only couples 'site' to the known side or leaves it waiting.
                prior = edge - direction
                local = T[prior] if 0 <= prior < N - 1 else IDENTITY
                if reverse:
                    local = adj(local)
                for x in np.eye(9).reshape(9, 3, 3):
                    here = kron(
                        eye(3**site), kron(x, eye(3 ** (N - site - 1))), format="csr"
                    )
                    y = adj(v) @ here @ v
                    assert not (y - adj(local) @ here @ local).count_nonzero()
                    out = sweep @ y @ adj(sweep)
                    assert not (out - turn @ here @ adj(turn)).count_nonzero()
                    # Restrict spectator legs to colour 1, trace the known site.
                    pick = np.arange(9) * 3 ** (N - edge - 2)
                    block = out.tocsr()[pick][:, pick].toarray().reshape((3,) * 4)
                    axis = site - edge
                    trace = np.trace(block, axis1=axis, axis2=axis + 2)
                    assert np.array_equal(2 * trace, 3 * x + np.trace(x) * np.eye(3))


def test_disconnect_switches_on_a_local_ambiguity():
    # Remove 12 from A. O=P01 is then conserved, so opposite alternating
    # corrections to sites 0,1 and twice that to their shared face survive.
    odd = P[0]
    assert (adj(A) @ odd @ A - odd).count_nonzero()
    assert odd.count_nonzero() and not odd[:, 0].count_nonzero()
    for u, sign in [(T[3], 1), (B, -1)]:
        m = [sign * odd, -sign * odd] + [ZERO] * 4
        k = [ZERO, 2 * sign * odd] + [ZERO] * 5
        for i in range(N):
            after = -adj(u) @ m[i] @ u
            assert not (after + m[i]).count_nonzero()
            assert not (after - m[i] - k[i] + k[i + 1]).count_nonzero()
