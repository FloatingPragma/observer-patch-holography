"""Certified two-location evolution, independent of the full stock and link sector."""

import json
from itertools import permutations
from pathlib import Path

from flint import acb_mat, arb, arb_mat, ctx

from . import fork as f

BASIS = tuple(permutations(range(5), 2))
INDEX = {pair: i for i, pair in enumerate(BASIS)}
DEPTH = (1, 2, 2, 3, 0)
OUT = Path(__file__).with_name("fork.json")


def matrix(items, charge):
    """One layer of contact action. p is charged, h is the neutral source."""
    # A permutation transports each of the two locations, also on a mutual exchange.
    scale = arb.pi() / 4
    hamiltonian = acb_mat(20, 20)
    for i, (p, h) in enumerate(BASIS):
        hamiltonian[i, i] = arb(DEPTH[p] * charge**2) / 108
        for x, y in items:
            switch = {x: y, y: x}
            j = INDEX[switch.get(p, p), switch.get(h, h)]
            if i != j:
                hamiltonian[i, i] += scale
                hamiltonian[j, i] -= scale
    return (hamiltonian * (-1j)).exp()


def adj(m):
    return m.conjugate().transpose()


def mask(positions):
    return acb_mat(
        [
            [int(i == j and p in positions) for j in range(20)]
            for i, (p, _) in enumerate(BASIS)
        ]
    )


def inputs(q):
    u = matrix(f.EDGES[2:], q) * matrix(f.EDGES[1:2], q) * matrix(f.EDGES[:1], q)
    v = acb_mat([[int(pair == (f.E, h)) for h in range(4)] for pair in BASIS])
    return u, v


def measure(m):
    squared = adj(m) * m
    return [squared[k, k].real for k in range(4)]


def e_clock(u, start):
    # Only the charged position is read. No which-way information about the neutral.
    projectors = [mask([f.A, f.B, f.C, f.D]), mask([f.E])]
    branches = [start]
    for _ in range(2):
        branches = [p * u * u * v for v in branches for p in projectors]
    return arb_mat([measure(v) for v in branches])


def diag(m, start):
    w = adj(start) * m * start
    return [w[i, i].real for i in range(4)]


def stopping(u, start):
    """All first hits via operator sums doubled through 512 visits."""
    q = mask([f.A, f.B, f.E]) * u
    d = mask([f.D]) * u
    c = mask([f.C]) * u
    first = []
    v = start
    for _ in range(4):
        first.append([measure(c * v), measure(d * v)])
        v = q * v
    delay = mask(range(5))
    prob = adj(d) * d
    for _ in range(9):
        delay += adj(q) * delay * q
        prob += adj(q) * prob * q
        q = q * q
    delta = sum(abs(z) ** 2 for z in q.entries())
    assert delta < arb("1e-24")
    # Remaining survival sum is bounded by 512 delta / (1-delta).
    error = arb(0, "1e-20")
    return (
        first,
        [x + error for x in diag(prob, start)],
        [x + error for x in diag(delay, start)],
    )


def split(w):
    """Interpolate between equally weighted exterior and interior pairs."""
    return (w[1] + w[3] - w[0] - w[2]) / 2


def fmt(x):
    if isinstance(x, arb_mat):
        return fmt(x.tolist())
    if isinstance(x, list):
        return [fmt(v) for v in x]
    y = round(float(x), 12)
    assert abs(x - arb(str(y))) < arb("1e-12")
    return y


def certificate(charge):
    u, start = inputs(charge)
    e = e_clock(u, start)
    first, far, ticks = stopping(u, start)
    inside = arb_mat([[0, 1, 0, 1]])
    # Three distinct first hits plus normalization at each receiver.
    c = arb_mat([[1] * 4, *(z[0] for z in first[1:])])
    d = arb_mat([[1] * 4, *(z[1] for z in first[1:])])
    gate = inside * c.inv()
    assert all(x > 0 for x in gate.entries()[1:])
    reader = arb_mat([far, ticks, [0, 1, 0, 1]]) * e.inv()
    gains = [sum(map(abs, row)) for row in reader.tolist()]
    for i in (0, 2):
        for j in (1, 3):
            assert far[i] > far[j]
    # The same total split and time can occur at a different entropy slope.
    change = arb_mat([[1] * 4, far, ticks, [0, 1, 0, 1]]).solve(
        arb_mat([[0], [0], [0], [1]])
    )
    assert all(abs(x) < 10 for x in change.entries())
    # The first contact of D is blind. Retain D's second count instead.
    second = arb_mat([first[1][1]])
    direct = arb_mat([[1] * 4, far, ticks, first[1][1]])
    response = (second * change)[0, 0]
    assert response < -arb(1) / 40
    assert all(entry > 0 for entry in e.entries())
    assert split(ticks) > 0 and ticks[1] < ticks[2]
    # A second view of the same source, determined without the other probe.
    joint = arb_mat([*first[1], *first[2], *first[3]]) * e.inv()
    return {
        "E_joint_00_01_10_11": fmt(e),
        "det_E_C_D": fmt([m.det() for m in (e, c, d)]),
        "through_four_C_D": fmt(first),
        "x_from_C": fmt(gate),
        "eventual_D_probability": fmt(far),
        "mean_local_first_count": fmt(ticks),
        "uniform_D_and_count": fmt([sum(far) / 4, sum(ticks) / 4]),
        "slopes_D_and_count": fmt([split(far), split(ticks)]),
        "E_to_D_count_x": fmt(reader),
        "E_to_C_D_at_2_3_4": fmt(joint),
        "absolute_error_gains": fmt(gains),
        "unit_x_shift_at_fixed_D_and_count": fmt(change.entries()),
        "D_second_response_at_fixed_D_and_count": fmt(response),
        "x_from_one_D_count_D2": fmt(inside * direct.inv()),
    }


def report():
    f.registration()
    f.primary()
    with ctx.workprec(256):
        return {
            "manifest": f.archive.stream.PIN,
            "homes_ABCDE": list(f.HOMES),
            "placements_in_column_order": "ABCD",
            "strict_negative": certificate(-3),
            "supplied_positive": certificate(1),
        }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
