"""Relative cost of a probe against a disk reference with a hidden pulse."""

import argparse
import json
from pathlib import Path

import numpy as np
from flint import arb, arb_mat, ctx
from .. import pulse
from ... import read as disk

HERE = Path(__file__).resolve().parent
STRENGTHS = (1 / 256, 1 / 16, 1.0)


def coordinates(rings, kernels, profiles, sites):
    def value(row, z):
        return row.get(z, arb(0)) / arb(18).sqrt()

    X, Y = disk.blocks(rings, kernels)
    q = arb_mat(
        [
            [value(z, o[0]) - value(b, o[0]) / 6 for _, _, z, b in profiles]
            for o in rings
        ]
    )
    p = arb_mat(
        [
            [sum((value(b, z) for z in o), arb(0)) for _, _, _, b in profiles]
            for o in rings[:-1]
        ]
    )
    u = arb_mat(
        [
            [arb(int((x, 0) in o)) / (len(o) * arb(18).sqrt()) for x in sites]
            for o in rings
        ]
    )
    _, _, u = disk.local(X, Y, u)
    X, Y, q = disk.local(X, Y, q)
    return X, Y, q, p, u


def coefficients(X, Y, q, p, u):
    vals, L, R = (X * Y).eig(left=True, right=True)
    gaps = []
    for z in vals:
        assert z.imag.contains(0) and z.real > arb(1) / 4
        gaps.append(z.real - arb(1) / 4)

    def real(t):
        assert t.imag.contains(0)
        return float(t.real)

    # Spectral projectors of XY. All products are real and basis-independent
    # within a simple eigenspace.
    a = q.transpose() * Y * R
    b = L * q
    c = p.transpose() * R
    d = L * X * p
    A = u.transpose() * Y * R
    B = L * u
    m, n, k = q.ncols(), q.nrows(), u.ncols()
    power = np.array(
        [
            [real(a[i, z] * b[z, i] + c[i, z] * d[z, i]) for z in range(n)]
            for i in range(m)
        ]
    )
    re = np.array(
        [
            [[real(A[j, z] * b[z, i]) for z in range(n)] for j in range(k)]
            for i in range(m)
        ]
    )
    im = np.array(
        [
            [[real(B[z, j] * c[i, z]) for z in range(n)] for j in range(k)]
            for i in range(m)
        ]
    )
    # Blank modular cross coefficient for the signed launch. No change
    # of mixture is approximated here by a Gaussian.
    weights = []
    for z in vals:
        nu = z.real.sqrt()
        weights.append(((nu + arb(1) / 2) / (nu - arb(1) / 2)).log() / nu)
    mixed = []
    for i in range(m):
        row = []
        for j in range(k):
            val = sum((weights[z] * (A[j, z] * b[z, i]).real for z in range(n)), arb(0))
            assert not val.contains(0) and val.rel_accuracy_bits() > 50, (i, j, val)
            row.append(float(val))
        mixed.append(row)
    return (np.array(list(map(float, gaps))), power, re, im), mixed


def integrate(data, order=16):
    eps, power, re, im = data
    # Resolve even the narrowest pole. Integrate the positive half, doubling
    # it by symmetry. Use composite Gauss quadrature in the log distance.
    nodes, weights = np.polynomial.legendre.leggauss(order)
    length = int(-np.log(eps.min())) + 60
    v = (nodes[None, :] + 1 + 2 * np.arange((length + 1) // 2)[:, None]).ravel()
    e = np.exp(-v)
    measure = e * np.tile(weights, len(v) // order)
    t = (1 - e) * 0.5
    G = 1 / (eps[:, None] + e[None, :] * (2 - e[None, :]) / 4)
    c = power @ G
    assert np.all(c > 0)
    kernels = (re @ G) ** 2 + (im @ G * t) ** 2
    dot = -0.5 * (kernels @ measure)
    change = []
    for p in STRENGTHS:
        coeff = p * measure / (1 + p * c)
        change.append(-0.5 * (kernels * coeff[:, None, :]).sum(axis=-1))
    return dict(slope=(0.5 * c @ measure), dot=dot, change=np.stack(change, axis=2))


def survey(period):
    records = []
    profiles = [v for v in pulse.inputs() if v[1] in (0, 6 if v[0] == "one" else 2)]
    kernels = disk.kernels(period, 16)
    for radius in (8, 16):
        sites = [0, 1, 2, 4, 6, 7, 8] + (
            [9, 10, 12, 14, 15, 16] if radius == 16 else []
        )
        rings = disk.axes(radius)
        xyz = coordinates(rings, kernels, profiles, sites)
        data, mixed = coefficients(*xyz)
        one = integrate(data)
        two = integrate(data, 24)
        for name, table in one.items():
            np.testing.assert_allclose(table, two[name], rtol=5e-10, atol=1e-19)
        for k, (name, age, _, _) in enumerate(profiles):
            records.append(
                dict(
                    cut=radius,
                    profile=name,
                    age=age,
                    sites=sites,
                    entropy_slope=two["slope"][k],
                    mixed_blank=mixed[k],
                    tangent=two["dot"][k].tolist(),
                    changes=two["change"][k].tolist(),
                )
            )
    return records


def run():
    with ctx.workdps(140):
        return dict(strengths=STRENGTHS, charts={str(n): survey(n) for n in (192, 384)})


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--verify", action="store_true")
    opt = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    result = run()
    if opt.verify:
        old = json.loads((HERE / "readings.json").read_text())
        np.testing.assert_equal(list(result["strengths"]), old["strengths"])
        for n, rows in result["charts"].items():
            for row, prior in zip(rows, old["charts"][n], strict=True):
                for key, value in row.items():
                    if isinstance(value, str):
                        assert prior[key] == value
                    else:
                        np.testing.assert_allclose(
                            value, prior[key], rtol=2e-8, atol=1e-18
                        )
        print("Verified disk modular probes.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
