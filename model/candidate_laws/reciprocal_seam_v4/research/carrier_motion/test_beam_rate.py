"""Bound the free tails and timings by interval arithmetic on four positions.

Three occupied names have 6 possible orders. Work on order amplitudes
and weight their interference directly by the measured class comparisons.
"""

import json
from itertools import permutations
from pathlib import Path

from flint import acb, acb_mat, arb, ctx

HERE = Path(__file__).parent
RAW = json.loads((HERE / "beam_rate_passages.json").read_bytes())
ORD = list(permutations(range(3)))


def identity(n=24):
    return acb_mat([[int(i == j) for j in range(n)] for i in range(n)])


def gates():
    g = arb.pi() / 4
    d = arb(1) / 216
    u = (g * g + d * d).sqrt()
    j = acb(0, 1)
    scale = (-j * (g + d)).exp()
    a = scale * (u.cos() + j * d * u.sin() / u)
    b = scale * (u.cos() - j * d * u.sin() / u)
    t = scale * j * g * u.sin() / u
    z = (-2 * j * d).exp()
    mats = []
    for edge in range(3):
        M = acb_mat(24, 24)
        for v in range(4):
            for h, word in enumerate(ORD):
                k = v * 6 + h
                if v in (edge, edge + 1):
                    q = z ** (2 - edge)
                    M[k, k] = q * (b if v == edge else a)
                    M[6 * (2 * edge + 1 - v) + h, k] = t * q
                else:
                    p = edge - int(v < edge)
                    flip = word[:p] + word[p : p + 2][::-1] + word[p + 2 :]
                    q = z ** (3 - v) / (1 + j)
                    M[k, k] = q
                    M[6 * v + ORD.index(flip), k] = j * q
        mats.append(M)
    return mats


def adj(m):
    return m.transpose().conjugate()


def weight(numer):
    # Source excess is numer/18. Relative three-cycles have expectation
    # 1/9-2z, transpositions 1/3. Divide by the six initial orders.
    seq = [9, 0, 3, 1 - numer]
    return acb_mat(
        [
            [arb(seq[sum(x != y for x, y in zip(a, b, strict=True))]) / 54 for a in ORD]
            for b in ORD
        ]
    )


def expectation(B, W):
    z = (W * B).trace()
    assert z.imag.contains(0)
    return z.real


def bound(h, ops):
    f = RAW["first_write"][h]
    Y = acb_mat([[int(i == 18 + j) for j in range(6)] for i in range(24)])
    for m in ops[:f]:
        Y = m * Y
    # A advances a pre-inspection amplitude past a miss.
    Q = identity()
    r = "IGHV".index(h)
    for k in range(6):
        Q[6 * r + k, 6 * r + k] = 0
    T = identity()
    for i in range(f, f + 3):
        T = ops[i % 3] * T
    M = T * Q
    D = identity() - Q
    Z = Y
    for j in range(12):
        hit = adj(Z) * D * Z
        for name, num in (("selected", 1), ("remaining", -2), ("blank", 0)):
            recorded = RAW["readings"][name][h]["first_twelve"][j]
            assert abs(expectation(hit, weight(num)) - recorded) < arb("6e-14")
        Z = M * Z
    # Sum (A^k)*A^k for k=0,...,511. Bound the geometric remainder.
    S = identity()
    for i in range(9):
        S += adj(M) * S * M
        M = M * M
        if i == 5:
            assert (adj(M) * M).trace().real < arb(".0082")
    assert 3 * 64 * arb(".0082") ** 8 / (1 - arb(".0082")) < arb("5e-15")
    duration = adj(Y) * S * Y
    for name, num in (("selected", 1), ("remaining", -2), ("blank", 0)):
        val = f + 3 * (expectation(duration, weight(num)) - 1)
        assert val.rad() < arb("1e-19")
        assert abs(val - RAW["readings"][name][h]["first_moment"]) < arb("1e-11")


def test_bounds():
    with ctx.workprec(2048):
        ops = gates()
        for h in "IGHV":
            bound(h, ops)


def test_timing():
    from . import beam_rate as b

    data = b.make()
    assert data == json.loads((HERE / "beam_rate.json").read_bytes())
    for arm in ("selected", "remaining", "blank"):
        x = data["arrival"][arm]["G"]
        for gain, bias in ((1.5, -7), (0.5, 13)):
            first = gain * x["first"] + bias
            next_time = gain * (x["first"] + 3) + bias
            mean = gain * x["mean"] + bias
            assert (
                abs((mean - first) / (next_time - first) - x["elapsed_spacing_ratio"])
                < 6e-12
            )
    assert abs(data["held"]["GHI_only"]["I_from_G"] + 0.000069526344) < 1e-11
    assert data["held"]["BFA_only"]["measured_G"] == 0
    assert (
        data["arrival"]["selected"]["G"]["mean"] + 0.5
        < data["arrival"]["remaining"]["G"]["mean"]
    )


def test_route_control_and_return():
    # Resolving every vacancy gives a classical chain in order I,G,H,V.
    import numpy as np

    p = RAW["readings"]["blank"]["H"]["first_twelve"][0]
    launch = np.array([0.0, 0.0, 0.0, 1.0])
    mean = 0
    for k in range(1, 601):
        j = (k - 1) % 3
        launch[j : j + 2] = np.array([[1 - p, p], [p, 1 - p]]) @ launch[j : j + 2]
        mean += k * launch[1]
        launch[1] = 0
    assert abs(mean - (9 / p - 4)) < 1e-10
    assert launch.sum() < 1e-13
    with ctx.workprec(128):
        T = identity()
        for gate in gates():
            T = gate * T
        Q = identity()
        for i in range(18, 24):
            Q[i, i] = 0
        for n in (0, 1, -2):
            state = acb_mat(24, 24)
            W = weight(n)
            for i in range(24):
                for j in range(24):
                    if i // 6 == j // 6:
                        state[i, j] = W[i % 6, j % 6]
            # The uniform position extension is stationary and resolves
            # its first return input plus all miss continuations.
            diff = state - Q * T * state * adj(T) * Q - (identity() - Q) * state
            assert max(map(abs, diff.entries())) < arb("1e-30")
            assert abs(state.trace() - 4) < arb("1e-30")
