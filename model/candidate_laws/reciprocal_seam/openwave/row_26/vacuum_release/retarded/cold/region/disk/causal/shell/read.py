"""Uniform two-cut source bounds with independent electric and magnetic launches."""

import argparse
from pathlib import Path
import json
from flint import arb, arb_mat, ctx
from ... import support as s
from .. import pulse

HERE = Path(__file__).parent
AGES = (0, 1, 2)


def modes(r, sector, kernels):
    """Regional Gibbs costs on the radius-seven reachable subspace."""
    full = s.basis(r, *sector)
    support = s.basis(7, *sector)
    n = len(support)
    assert full[:n] == support
    X, Y = [s.form(ker, full) for ker in kernels[:2]]
    for i, u in enumerate(full):
        for j, v in enumerate(full):
            X[i, j] /= s.dot(u, u) * s.dot(v, v)
    D = arb_mat([[int(i == j) for j in range(n)] for i in range(len(full))])
    E = D
    if sector == (0, 1):
        X, Y, D = s.d.local(X, Y, D)
        E = arb_mat(E.tolist()[:-1])
    vals, L, R = (X * Y).eig(left=True, right=True)
    weights = []
    for z in vals:
        assert z.imag.contains(0) and z.real > arb(1) / 4
        v = 2 * z.real.sqrt()
        weights.append(((v + 1) / (v - 1)).log() / v)

    def price(A, B):
        for i, w in enumerate(weights):
            for j in range(n):
                B[i, j] *= w
        out = A * B
        for i in range(n):
            for j in range(n):
                assert out[i, j].imag.contains(0)
                assert out[i, j].real.overlaps(out[j, i].real)
        M = arb_mat([[t.real for t in row] for row in out.tolist()])
        return (M + M.transpose()) / (2 * arb.pi() * arb(6).sqrt())

    return price(D.transpose() * Y * R, L * D), price(E.transpose() * R, L * X * E)


def pair(sector, kernels):
    A = modes(8, sector, kernels)
    B = modes(16, sector, kernels)
    a, b = map(s.nominal, (8, 16))
    return tuple((y * b - x * a) / (b * b - a * a) for x, y in zip(A, B, strict=True))


def launches(sector):
    init = s.basis(4, *sector)
    basis = s.basis(7, *sector)
    n = len(init)

    def times(v, w):
        return arb_mat([[s.dot(x, z) for z in v] for x in w])

    def embed(x):
        Z = times(x, basis)
        for i, v in enumerate(basis):
            for j in range(Z.ncols()):
                Z[i, j] /= s.dot(v, v)
        return Z

    def lap(v):
        return [pulse.loop.lap(z) for z in v]

    H = embed(lap(basis))
    q = embed(init + [{}] * n)
    P = embed([{}] * n + lap(init))
    norm = times(basis, basis)
    for age in AGES:
        y = norm * P
        if sector == (0, 1):
            for j in range(y.ncols()):
                assert sum(row[j] for row in y.tolist()).contains(0)
        yield q, y
        if age < max(AGES):
            z = q + P / 6
            P = P - H * z / 3
            q = z + P / 6


def work(sector, ker):
    v = s.basis(4, *sector)
    H = [pulse.loop.lap(t) for t in v]
    # The second stream has initial momentum H u, so its weight
    # is H(1-H/36) times the electric kernel.
    op = [pulse.loop.add((36, w), (-1, pulse.loop.lap(w))) for w in H]
    K = s.form(ker, v)
    J = (
        arb_mat(
            [
                [
                    sum(
                        a * b * ker(x - i, y - j)
                        for (x, y), a in p.items()
                        for (i, j), b in z.items()
                    )
                    for p in op
                ]
                for z in v
            ]
        )
        / 36
    )
    return arb_mat(
        [row + [0] * len(v) for row in K.tolist()]
        + [[0] * len(v) + row for row in J.tolist()]
    )


def block(sector, kernels):
    A, B = pair(sector, kernels)
    W = work(sector, kernels[2])
    V = work(sector, s.chart)
    data = []
    for age, (q, p) in enumerate(launches(sector)):
        T = q.transpose() * A * q + p.transpose() * B * p
        if not age:
            initial = T
        bounds = {}
        for name, matrix, den in (
            ("phase", T, W),
            ("local", T, V),
            ("change_per_phase", T - initial, W),
        ):
            if name == "change_per_phase" and age == 0:
                continue
            result = s.record(matrix, den)
            bounds[name] = [result["lower"], result["upper"]]
        data.append(bounds)
    return data


def run():
    out = {}
    with ctx.workdps(165):
        for period in (384, 192):
            k = s.d.kernels(period, 16, price=True)
            out[str(period)] = {
                f"{a},{b}": block((a, b), k)
                for a, b in s.SPLIT
                if b == 1 or a in (0, 3)
            }
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--verify", action="store_true")
    opt = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = run()
    if opt.verify:
        assert result == json.loads((HERE / "bounds.json").read_text())
        print("Verified two-disk bounds on 122 initial directions at three ages.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
