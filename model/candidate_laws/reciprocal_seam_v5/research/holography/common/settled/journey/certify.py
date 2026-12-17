"""Independent interval calculation of the unmarked response and its control."""

import json

from flint import acb, arb, arb_mat, ctx

from ..crossing import bounds
from . import free as f
from . import ordered as o


def val(a):
    assert a.is_finite() and a.rad() < arb("1e-29")
    return round(float(a), 13)


def pulse(z, layer):
    rates = [[int(a) ** 2 for a in u] for u in z.fluxes]
    idle = [
        bounds.phase(sum(c for k, c in enumerate(row) if k not in layer))
        for row in rates
    ]
    gates = []
    for j in layer:
        op = []
        for i, w in enumerate(z.swaps[j]):
            n, m = rates[i][j], rates[w][j]
            h, g = bounds.block(n, m) if w != i else (bounds.phase(n), acb(0))
            op.append((int(w), h, g))
        gates.append(op)

    def apply(v):
        v = [a * b for a, b in zip(v, idle, strict=True)]
        for gate in gates:
            v = [x * v[i] + y * v[j] for i, (j, x, y) in enumerate(gate)]
        return v

    return apply


def infer(trials, epoch):
    weights, *moments = zip(*trials, strict=True)
    total = sum(weights)
    n, x, y, z = [sum(row) / total for row in moments]
    r = (x * x + y * y + z * z).sqrt()
    high, low = (n + r) / 2, (n - r) / 2
    assert low > arb("0.15") and 1 - n > arb(".39")
    factor = -(high / low).log() / (2 * r)
    coeff = [(1 - n).log() - (high * low).log() / 2, x * factor, y * factor, z * factor]

    # Derivatives at equal launch weights with respect to normalized input transfers.
    def tangent(row):
        return [
            4 * (a - w * sum(row) / total) / total
            for a, w in zip(row, weights, strict=True)
        ]

    N, X, Y, Z = [tangent(row) for row in moments]
    derivative = [
        sum(row[j] * c for row, c in zip((N, X, Y, Z), coeff, strict=True))
        for j in range(4)
    ]
    action = [u - v for u, v in zip(N, X, strict=True)]

    def fair(row):
        return (row[2] + row[3] - row[0] - row[1]) / 2

    if epoch == 2:
        assert fair(derivative) > arb(".0379") and fair(action) < arb("-.223")
    A = arb_mat([[1] * 4, N, X, [1, 0, 0, 0]])
    direction = A.solve(arb_mat([[0], [0], [0], [1]]))
    rS = (arb_mat([derivative]) * direction)[0, 0]
    if epoch == 4:
        assert rS > arb(".141") and max(abs(v) for v in direction.entries()) < arb(
            "1.01"
        )
    return {
        "weights_N_X_Y_Z": list(map(val, coeff)),
        "fair_entropy": val(fair(derivative)),
        "fair_action": val(fair(action)),
        "fixed_N_X": list(map(val, direction.entries())),
        "entropy_at_fixed_N_X": val(rS),
        "response_det": val(A.det()),
    }


def verify():
    with ctx.workprec(208):
        bounds.phase.cache_clear()
        bounds.block.cache_clear()
        z, q, pos, launch = f.setup()
        B = [i for i, v in enumerate(q & pos[:, 4]) if v]
        D = [int(z.swaps[o.EDGES.index(7)][i]) for i in B]
        layers = [pulse(z, layer) for layer in z.layers]
        report = {j: [] for j in (2, 4)}
        for h in range(4):
            v = [acb(int(a.real)) for a in launch[:, h]]
            for n in range(1, 5):
                for j, layer in enumerate(layers):
                    if j == len(layers) - 1 and n in report:
                        g = sum(abs(v[i]) ** 2 for i, s in enumerate(q) if s)
                        a = sum(abs(v[i]) ** 2 for i in B)
                        b = sum(abs(v[i]) ** 2 for i in D)
                        xy = 2 * sum(
                            v[i].conjugate() * v[k] for i, k in zip(B, D, strict=True)
                        )
                        report[n].append([g, a + b, xy.real, xy.imag, a - b])
                    v = layer(v)
                assert abs(sum(abs(y) ** 2 for y in v) - 1) < arb("1e-33")
        return {n: infer(trials, n) for n, trials in report.items()}


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
