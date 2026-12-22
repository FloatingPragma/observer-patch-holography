"""Direction-sensitive reserve returns on the four-half experiment."""

import json

from flint import acb, acb_mat, arb, ctx

from ..flight.certificate import geometric
from . import bounds, timed_pair, far_ports


def transfer(home, source, sense=1):
    """Forward propagation at one unobserved triplet and 19 possible holders."""
    eye, _, turns, projectors = geometric()
    identity = bounds.channel(eye)
    quiet = {
        p: (bounds.channel(u) + bounds.channel(v)) * arb("0.5")
        for p, (u, v) in turns.items()
    }
    a = (-arb(1) / 16).exp()
    rho = (projectors[0] + projectors[1] * a) * (1 / (1 + 2 * a))
    d = ((arb(5).sqrt() - 3) / 32).exp()
    z = (-arb(1) / 32).exp()

    def meters(n):
        if sense == 1:
            return bounds.filters(projectors, n)
        ready, wait = acb_mat(4, 4), acb_mat(4, 4)
        for score in (0, 1):
            r = ((arb(score) - 3 - arb(n) / 2) / 16).exp()
            arg = (3 + arb(n) / 2 - score) / 16
            ready += projectors[score] * acb(-arg / 2, sense * arg).exp()
            wait += projectors[score] * (1 - r).sqrt()
        R = bounds.channel(ready)
        return R, R + bounds.channel(wait)

    channels = [meters(i) for i in (0, 1)]
    graph = timed_pair.GRAPH
    neighbours = [{} for _ in range(20)]
    for (j, k), p in zip(graph.mesh.pair, graph.mesh.port, strict=True):
        j, k = map(int, (j, k))
        neighbours[j][k] = neighbours[k][j] = int(p)
    assert source not in neighbours[home] and home != source
    assert (
        sum(w for op, w in timed_pair.SLOTS.items() if source in graph.actors(op))
        == 165
    )
    ports = sorted(neighbours[home])
    table = {j: i + 1 for i, j in enumerate(x for x in range(20) if x != home)}
    A = acb_mat(171, 171)
    start = acb_mat(171, 3)
    read = acb_mat(3, 171)
    for i, port in enumerate(ports):
        for k in range(9):
            loc = 9 * (table[port] - 1) + k
            start[loc, i] = rho[k // 3, k % 3]
            read[i, loc] = int(k % 4 == 0)
    for h, i in table.items():
        ready, total = channels[int(h == source)]
        diagonal = identity * 6 + (identity - total) * 165
        for j, p in neighbours[source].items():
            diagonal += (identity - quiet[p]) * ready * (26 * d * (z if j == h else 1))
        for j in neighbours[h]:
            if j == home:
                move = identity * (2 * d * d * z**4)
            elif source in (h, j):
                move = ready * (2 * d * (z if j == source else 1))
            else:
                move = identity * (2 * d * d * z)
            diagonal += move
            if j != home:
                bounds.add_block(A, table[j], i, -move)
        bounds.add_block(A, i, i, diagonal)
    P = (read * A.solve(start) * (2 * d * d * z**4)).transpose()
    return P


def summary(p):
    return dict(
        diagonal=[bounds.rounded(p[i, i], 17) for i in range(3)],
        odd=[
            bounds.rounded(p[i, j] - p[j, i], 27) for i, j in ((0, 1), (0, 2), (1, 2))
        ],
        any_return=bounds.rounded(sum(p.entries()) / 3, 17),
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    far_ports.check_reflection()
    with ctx.workprec(192):
        normal = transfer(12, 3)
        reflected = transfer(12, 4)
        plain = transfer(12, 3, 0)
        negative = transfer(12, 3, -1)
        threshold = arb("1e-38")
        perm = (1, 0, 2)
        for i in range(3):
            for j in range(3):
                assert abs(plain[i, j] - plain[j, i]) < threshold
                assert abs(normal[i, j] - negative[j, i]) < threshold
                assert abs(normal[i, j] - reflected[perm[i], perm[j]]) < threshold
        assert (normal[0, 1] - normal[1, 0]).real > arb("4.94965e-16")
        assert (normal[1, 2] - normal[2, 1]).real > arb("4.1887e-15")
        return dict(
            native=summary(normal), reflected=summary(reflected), real=summary(plain)
        )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
