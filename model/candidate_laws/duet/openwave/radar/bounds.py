"""Rigorous 160-bit enclosures in the geometric triplet basis.

One spare half on the all-single, blank L0. Launch and receipt ports are
(1, 4, 6) at 0. Rows of each reported matrix index the launch. All other
homes stay upper except the one thermal triplet at b.
"""

from decimal import Decimal
import json

from flint import acb, acb_mat, arb, ctx

from ... import candidate as law
from ..flight.certificate import geometric


def channel(u):
    """Conjugation restricted to the first three coordinates, in row-major order."""
    return acb_mat(
        [
            [u[i // 3, j // 3] * u[i % 3, j % 3].conjugate() for j in range(9)]
            for i in range(9)
        ]
    )


def add_block(matrix, dest, origin, block):
    for i in range(9):
        for j in range(9):
            matrix[9 * (dest - 1) + i, 9 * (origin - 1) + j] += block[i, j]


def filters(projections, extra):
    ready, wait = acb_mat(4, 4), acb_mat(4, 4)
    for score in (0, 1):
        x = (arb(6 + extra) / 2 - score) / 16
        ready += projections[score] * acb(-x / 2, x).exp()
        wait += projections[score] * (1 - (-x).exp()).sqrt()
    r = channel(ready)
    return r, r + channel(wait)


def return_blocks(graph, b):
    """Port and clock matrices plus the density summed over pre-return offers."""
    eye, _, turns, projections = geometric()
    identity = channel(eye)
    quiet = {p: (channel(u) + channel(v)) * arb("0.5") for p, (u, v) in turns.items()}
    meters = [filters(projections, extra) for extra in (0, 1)]
    a = (-arb(1) / 16).exp()
    rho = (projections[0] + projections[1] * a) * (1 / (1 + 2 * a))
    d = ((arb(5).sqrt() - 3) / 32).exp()
    z = (-arb(1) / 32).exp()
    rate = d * d * z / 600

    neighbours = [dict() for _ in range(20)]
    for pair, p in zip(graph.mesh.pair, graph.mesh.port, strict=True):
        i, j = map(int, pair)
        neighbours[i][j] = neighbours[j][i] = int(p)
    assert sorted(neighbours[0]) == [1, 4, 6] and b not in neighbours[0]
    assert all(len(row) == 3 for row in neighbours)
    assert all(sum(i in f for f in graph.face_homes) == 3 for i in (0, b))
    # Each home has 165/1200 of the offers. Nonadjacent homes can
    # share a question only through a face, at 25/1200 per face.
    touch = arb(165) / 1200
    common = sum(0 in f and b in f for f in graph.face_homes)
    shared = arb(common) / 48

    # Each transient holder h has a 3 by 3 unnormalised density at b.
    # K = identity minus the continuation map. W counts all questions
    # at 0. H removes receipts from the continuation marks.
    K, W, H = (acb_mat(171, 171) for _ in range(3))
    launch = acb_mat(171, 3)
    trace = acb_mat(3, 171)
    for i, h in enumerate(sorted(neighbours[0])):
        for j in range(9):
            launch[9 * (h - 1) + j, i] = rho[j // 3, j % 3]
            trace[i, 9 * (h - 1) + j] = int(j % 4 == 0)
        add_block(H, h, h, identity * rate)

    for h in range(1, 20):
        r, meter = meters[int(h == b)]
        add_block(K, h, h, (identity - meter) * touch)
        add_block(W, h, h, identity * touch + (meter - identity) * shared)
        # A ready triplet turns only on a load question with both ready.
        for j, port in neighbours[b].items():
            weight = d * (z if j == h else 1) * 13 / 600
            add_block(K, h, h, (identity - quiet[port]) * r * weight)
        # Redirect successful payments, keeping both endpoints' filters.
        for j in neighbours[h]:
            move = identity * rate
            if b in (h, j):
                move = r * (d * (z if h != b else 1) / 600)
            add_block(K, h, h, move)
            if j:
                add_block(K, j, h, -move)

    green = K.inv()
    source = green * launch
    detector = trace * green * rate
    P = (detector * launch).transpose()
    # The terminal payment is itself one question and one ready tick.
    Q = P + (detector * (W - H) * source).transpose()
    R = P + (detector * (W * d - H) * source).transpose()
    return P, Q, R, source


def contrasts(graph, b):
    P, Q, R, _ = return_blocks(graph, b)
    d = ((arb(5).sqrt() - 3) / 32).exp()
    memory = R - Q * d - (P - P * P) * (1 - d)
    # Keep the three launch ports separate. Include every return in the mean.
    locator = dict(
        same=[rounded(P[i, i], 17) for i in range(3)],
        ticks=[rounded(sum(R[i, j] for j in range(3)), 14) for i in range(3)],
    )
    return P[0, 1] - P[1, 0], Q[0, 1] - Q[1, 0], memory[0, 0], locator


def rounded(value, places):
    """Certify the absolute error of a real decimal measurement."""
    assert value.imag.contains(0) and value.imag.rad() < arb("1e-34")
    n = int((value.real * 10**places + arb("0.5")).floor().unique_fmpz())
    result = str(Decimal(f"{n}e-{places}"))
    assert abs(value.real - arb(result)) < arb(f"0.5e-{places}")
    return result


def bracket(value, sign):
    """Verify signed strict bounds and export exact decimal endpoint strings."""
    assert value.imag.contains(0)
    assert value.imag.rad() < arb("1e-34") and value.real.rad() < arb("1e-34")
    assert sign * value.real > 0
    k = int((value.real * 10**26).floor().unique_fmpz())
    ends = [str(Decimal(f"{i}e-26")) for i in (k, k + 1)]
    assert arb(ends[0]) < value.real < arb(ends[1])
    assert all(sign * arb(x) > 0 for x in ends)
    return ends


def certify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    assert law.BETA == 1 / 16 and law.MINIMUM2 == 6
    graph = law.LocalRepair([1] * 20, *law.graph())
    results = {}
    with ctx.workprec(160):
        for b in range(1, 20):
            if b in (1, 4, 6):
                continue
            p, q, residual, locator = contrasts(graph, b)
            row = dict(locator=locator)
            if b in (2, 9, 18, 13):
                row.update(
                    direction=bracket(p, -1 if b in (2, 9) else 1),
                    questions=bracket(q, -1 if b == 18 else 1),
                    memory=bracket(residual, -1),
                )
            results[str(b)] = row
    return results


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
