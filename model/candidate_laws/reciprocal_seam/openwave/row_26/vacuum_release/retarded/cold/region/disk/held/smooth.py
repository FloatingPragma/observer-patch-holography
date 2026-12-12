"""Smooth integer drives and a separate message test on the same modes."""

import argparse
import json
import numpy as np
from flint import arb, arb_mat, ctx

from .weigh import HERE, CUTS, d, s, laplace
from ..calibrate import calibration

WIDTHS = {CUTS: (1, 3, 5, 7), (16, 20): (9, 11, 13, 15)}


def profile(width):
    return {
        p: (width**2 - d.radius2(*p)) ** 4
        for orbit in d.axes(width)
        for p in orbit
        if d.radius2(*p) < width**2
    }


def work(n, field):
    # Keep the neighbours' bound independent of the Fourier clock.
    step = laplace(field)
    total = s.dot(field, field)
    roughness = s.dot(field, step) / total
    grid = np.zeros((n, n))
    for coord, value in field.items():
        grid[coord] = value
    correction = calibration(n)[2]
    ratio = (abs(np.fft.fft2(grid)) ** 2 * correction).mean() / total
    assert 1 + roughness / 54 <= ratio <= 1 + roughness / 27
    return dict(norm_squared=total, free_over_work=ratio, upper_excess=roughness / 27)


def check(t):
    assert float(t.rad()) < 1e-10 * max(1, abs(float(t)))
    return float(t)


def modes(r, fields, kernels):
    rings = d.axes(r)
    X, Y = d.blocks(rings, kernels)
    assert all(sum(field.values()) == 0 for field in fields)
    assert all(set(field) <= {p for row in rings for p in row} for field in fields)
    field = arb_mat([[v.get(row[0], 0) for v in fields] for row in rings])
    B = arb_mat([[sum(v.get(p, 0) for p in row) for v in fields] for row in rings[:-1]])
    X, Y, q = d.local(X, Y, -field / 2)
    P = B * 3
    nu2, L, R = (X * Y).eig(left=True, right=True)
    assert all(z.imag.contains(0) and z.real > arb(1) / 4 for z in nu2)
    nu = [z.real.sqrt() for z in nu2]
    T, U = q.transpose() * Y * R, L * q
    V, Z = P.transpose() * R, L * X * P
    out = []
    for i, v in enumerate(fields):
        quanta = []
        for j, w in enumerate(nu):
            count = (T[i, j] * U[j, i] + V[i, j] * Z[j, i]) / (36 * w)
            assert count.imag.contains(0) and not count.real < 0
            quanta.append(count.real)

        def entropy(price):
            return sum(
                e * (1 + 1 / (w - arb(1) / 2 + price)).log()
                for e, w in zip(quanta, nu, strict=True)
            )

        ideal = entropy(0)
        out.append(
            dict(
                scaled_entropy=check(ideal / (arb.pi() * arb(6).sqrt())),
                occupation_step=check(sum(quanta)),
                unreserved_loss_fraction=[
                    check(1 - entropy(N) / ideal) for N in (1, 2)
                ],
            )
        )
    return out


def blank(r, kernels):
    # Symplectic spectrum of every sector, retaining angular multiplicities.
    counts = []
    for ell, parity in s.SPLIT:
        if ell in (1, 2) and parity == -1:
            continue
        vectors = s.basis(r, ell, parity)
        x, y = [s.form(k, vectors) for k in kernels]
        for i, a in enumerate(vectors):
            for j, b in enumerate(vectors):
                x[i, j] /= s.dot(a, a) * s.dot(b, b)
        if (ell, parity) == (0, 1):
            x, y, _ = d.local(x, y, arb_mat(len(vectors), 1))
        for z in (x * y).eig():
            assert z.imag.contains(0) and z.real > arb(1) / 4
            counts.extend([z.real.sqrt() - arb(1) / 2] * (2 if ell in (1, 2) else 1))

    def g(u):
        return (u + 1) * (1 + u).log() - u * u.log()

    faces = sum(map(len, d.axes(r)))
    assert len(counts) == faces - 1
    return dict(
        faces=faces,
        vacuum_entropy=check(sum(map(g, counts))),
        nats_per_chart_area=[
            check(2 * sum(g(w + N) - g(w) for w in counts) / (faces * arb(3).sqrt()))
            for N in (1, 2)
        ],
    )


def trial(n):
    kernels = d.kernels(n, 20)
    readings = {}
    for cuts, widths in WIDTHS.items():
        fields = [laplace(profile(j)) for j in widths]
        sa, sb = [modes(r, fields, kernels) for r in cuts]
        a, b = map(s.nominal, cuts)
        for w, field, x, y in zip(widths, fields, sa, sb, strict=True):
            info = work(n, field)
            value = float(b) * y["scaled_entropy"] - float(a) * x["scaled_entropy"]
            ratio = 12 * value / (float(b**2 - a**2) * info["norm_squared"])
            readings[str(w)] = dict(
                cuts=list(cuts),
                **info,
                meter_over_work=ratio,
                meter_over_free=ratio / info["free_over_work"],
                small=x,
                large=y,
            )
    return dict(
        readings=readings,
        blank={str(r): blank(r, kernels) for r in CUTS},
    )


def run():
    with ctx.workdps(165):
        return {str(n): trial(n) for n in s.PERIODS}


def verify(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for key, item in a.items():
            verify(item, b[key])
    else:
        np.testing.assert_allclose(a, b, atol=1e-12, rtol=1e-12)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    if p.parse_args().verify:
        verify(run(), json.loads((HERE / "smooth.json").read_text()))
        print("Verified smooth drives, budgets and the unreserved control.")
    else:
        print(json.dumps(run(), indent=2, allow_nan=False))
