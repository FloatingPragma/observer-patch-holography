"""Interval rank certificate independent of the floating-point SVD."""

from itertools import product
import json

from flint import arb, arb_mat, acb_mat, ctx
import numpy as np

from ..flight.certificate import geometric, adj
from . import conjugate_check, payment_reader as reader, timed_pair as gate


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    fs = [gate.solve(k)[0] for k in ("first", "ticks")]
    fit = reader.design(fs)
    decoder = np.linalg.pinv(fit[:, 1:])
    # Exact symmetry of the scalar response tables. All other hands are upper.
    perm = [2, 1, 0, 4, 3, 5, 9, 8, 7, 6, 14, 13, 12, 11, 10, 19, 18, 17, 16, 15]
    g = gate.GRAPH
    assert perm[1] == 1 and perm[3:5] == [4, 3]
    for collection in (g.mesh.pair, g.face_homes):
        assert {tuple(sorted(perm[a] for a in row)) for row in collection} == set(
            map(tuple, collection)
        )
    ports = {tuple(e): p for e, p in zip(g.mesh.pair, g.mesh.port, strict=True)}
    assert all(
        ports[tuple(sorted((perm[i], perm[j])))] == p
        for (i, j), p in ports.items()
        if {i, j}.intersection((3, 4))
    )
    with ctx.workprec(160):
        pulses = conjugate_check.pulses()

        def axis(n, t):
            u = pulses[0, t]
            for _ in range(abs(n)):
                u = u * pulses[1, 1 if n > 0 else -1]
            z = adj(u) * acb_mat([[-1, 0], [0, 1]]) * u
            return [z[1, 0].real, z[1, 0].imag, (z[0, 0] - z[1, 1]).real / 2]

        # A one-off quiet turn on 3–8 can move the ground ray.
        _, ground, turns, _ = geometric()
        mix = 1 - abs((adj(ground) * turns[0][1] * ground)[0, 0]) ** 2
        gamma = (3 + arb(5).sqrt()) / 2
        p = ((gamma - 3) / 16).exp()
        r = [((e - arb("3.5")) / 16).exp() for e in (0, gamma)]
        u = [r[0] + p * r[0] ** 2 * mix * ((arb(1) / 16).exp() - 1), r[1]]
        extra = arb_mat([[x * y * p**3 for y in r] for x in u])
        mean = arb_mat([["0.25"], ["0.75"]])
        d = arb_mat([["-0.25"], ["0.25"]])

        def feature(pair, f):
            n, m = pair
            l1 = (d.transpose() * f * mean)[0, 0]
            l2 = (mean.transpose() * f * d)[0, 0]
            k = (d.transpose() * f * d)[0, 0]
            out = [arb(0)] * 15
            for t in (-1, 1):
                a, b = axis(n, t), axis(-m, -t)
                row = (
                    [l1 * x for x in a]
                    + [l2 * y for y in b]
                    + [k * x * y for x, y in product(a, b)]
                )
                out = [x + y / 2 for x, y in zip(out, row, strict=True)]
            return out

        # timing_bound.verify() bounds every entry of each of the first two tables.
        tables = [
            arb_mat([[arb(float(x), "2e-10") for x in row] for row in f]) for f in fs
        ]
        a = arb_mat(
            [feature(pair, f) for pair, f in product(reader.GRID, tables)]
            + [feature((0, 0), extra)]
        )
        c = arb_mat(decoder.tolist())
        discrepancy = arb_mat(np.eye(15, dtype=int).tolist()) - c * a
        for i in range(15):
            assert sum(abs(discrepancy[i, j]) for j in range(15)) < arb("0.0001")
            assert sum(abs(c[i, j]) for j in range(19)) < 35059
        assert arb(35059) / (1 - arb("0.0001")) < 35063
    return dict(rank=15, without_extra=14, rows=19, gain_bound=35063)


if __name__ == "__main__":
    print(json.dumps(verify()))
