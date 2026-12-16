"""Independent finite gates, outgoing tails, branch identity and terminal tests."""

from itertools import product
import json

from flint import acb, acb_mat, arb, ctx
import numpy as np
from scipy.linalg import expm

from . import branch_ratio as b


def test_registered_pair_matrices():
    for field in (-1, 0):
        sites, guide, start = b.source(field)
        s = b.sg.dynamics.Sector(
            guide.edges,
            dict.fromkeys(sites, 0) | {sites[0]: 5, sites[1]: 4},
            guide.fluxes[start],
        )
        assert s.exterior == guide.exterior
        x, y = np.array(
            [[sites.index(s.owners[w.index(j)]) for j in (5, 4)] for w in s.words]
        ).T
        v = np.zeros((8, 8, len(x)), complex)
        v[x, y] = np.eye(len(x))
        for parity, active in enumerate(s.layers):
            u = v.copy()
            b.turn(u, field, parity)
            expected = expm(
                -1j * (s._generator(active) - s.electric[0] * np.eye(len(x)))
            )
            np.testing.assert_allclose(u[x, y], expected, rtol=0, atol=2e-14)


def apply(v, lower, upper, pitch):
    phases = {j: acb(0, -j * pitch).exp() for j in (-1, 0, 1)}
    for layer in range(2):
        out = {}
        for (x, r), amp in v.items():
            y = x + r
            a = x + (1 if x == layer else -1)
            c = y + (1 if y % 2 == layer else -1)
            for i, j in product((x, a), (y, c)):
                if i == j:
                    continue
                w = amp * lower[i % 2, x] * phases[i // 2]
                if a != y:
                    w *= upper[j % 2, y % 2]
                k = (i % 2, j - i)
                out[k] = out.get(k, 0) + w
        v = out
    return v


def certify(field):
    # Verify a rank-two window in the free two-write continuation.
    g = arb.pi() / 4
    d = arb(2 * field + 3) / 36
    lower = (acb_mat([[g, -g], [-g, g + d]]) * acb(0, -1)).exp()
    upper = (acb_mat([[g, -g], [-g, g]]) * acb(0, -1)).exp()
    p = abs(lower[1, 0]) ** 2
    mu = ((lower[0, 0] * lower[1, 1].conjugate()).real + p) / 2
    assert 0 < p < arb(".5") and mu > 0
    cap = arb(".98")
    assert (
        1 - 2 * mu**2 + arb(".06") * p.sqrt() + 3 * arb(2).sqrt() * (arb(".5") - p)
        < cap.cos()
    )
    for num, radius in ((0, 7), (6, 8), (30, 19), (60, 30), (-30, 19), (-60, 30)):
        freq, vectors = b.lines(field, num / 1000)
        K = arb.pi() + arb(num) / 1000
        a, c = map(lambda u: arb(float(u)), freq)
        error = arb(1) / 10**10
        radius_bound = error + arb(radius) / 1000 * p.sqrt()
        assert 0 < a < c < cap and radius_bound < ((c - a) / 2).sin()
        assert radius_bound < 2 * ((cap - c) / 2).sin()
        for w, ray in zip((a, c), vectors.T, strict=True):
            phase = acb(0, -w - d).exp()
            v = {
                (j, int(k)): acb(complex(z))
                for (j, k), z in zip(product((0, 1), b.OFFSETS), ray, strict=True)
            }
            n = sum(abs(z) ** 2 for z in v.values())
            assert abs(n - 1) < arb("1e-12")
            out = apply(v, lower, upper, K)
            assert (
                sum(
                    abs(out.get(i, 0) - phase * v.get(i, 0)) ** 2
                    for i in v.keys() | out.keys()
                )
                < error**2 * n
            )


def test_open_spectrum():
    with ctx.workprec(128):
        for field in (-1, 0):
            certify(field)


def test_ports_and_held_write():
    stored = json.loads(b.OUT.read_text())
    data = b.report()
    for k in ("manifest", "sites", "div"):
        assert stored[k] == data[k]
    for panel, ref in zip(data["panels"], stored["panels"], strict=True):
        f, q = panel["field"], panel["q"]
        assert f == ref["field"] and q == ref["q"]
        np.testing.assert_allclose(
            [panel["x"], panel["y"]], [ref["x"], ref["y"]], rtol=0, atol=1e-11
        )
        for j, (port, old) in enumerate(zip(panel["ports"], ref["ports"], strict=True)):
            for k in old:
                np.testing.assert_allclose(port[k], old[k], rtol=0, atol=1e-10)
            norms = np.array(port["norms"])
            assert min(norms) > 0.23
            np.testing.assert_allclose(
                port["rates"][2], port["held"], rtol=0, atol=1e-10
            )
            contrasts = (
                (np.array([*port["rates"], port["neighbour"]]) * norms) @ b.Z.conj() / 4
            )
            assert min(abs(contrasts)) > 0.154
            assert abs(np.angle(contrasts[3] / contrasts[0]) - q) < 1e-10
            assert (
                abs(b.lines(f, 0)[0][j] - b.lines(f, q)[0][j] - port["angle"]) < 1e-10
            )
