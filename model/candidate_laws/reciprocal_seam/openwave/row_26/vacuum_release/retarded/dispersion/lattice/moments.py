"""Apply the prescribed line comparison to finite, fully resolved shield transitions."""

import argparse
import json
import numpy as np
from scipy.special import roots_legendre

from . import lattice as m

GAPS = np.array([0.5, 1, 2, 4])
W = np.array([-5, 14, -14, 5]) / 19
RECEIVERS = np.array([1, 2, 3])


def extended():
    # -prod(x-b)/prod(x+a) has the six required zeros. Its residues
    # sum to zero and have unit first moment before normalization.
    ratio = m.lines.S / m.X
    roots = np.outer(RECEIVERS[:2], [1, ratio, 1 / ratio]).ravel()
    poles = 2.0 ** np.arange(-3, 5)
    v = -np.prod(poles[:, None] + roots, axis=1) / np.prod(
        poles - poles[:, None] + np.eye(len(poles)), axis=1
    )
    return poles, v / v[v > 0].sum()


def check(n, R, order=24):
    poles, v = extended()
    x, w = roots_legendre(order)
    panels = [0, 0.0004, 0.004, 0.02, 0.1, 0.3, 1, 3, 10, 30]
    u = np.concatenate([(x + 1) * (b - a) / 2 + a for a, b in zip(panels, panels[1:])])
    wt = np.concatenate([w * (b - a) / 2 for a, b in zip(panels, panels[1:])])
    xi = u * m.C / R
    positive = 4 * np.sinh(xi / 2) ** 2
    edge = -4 * np.cosh(u / 2) ** 2

    def squared(s):
        return (
            np.array([np.mean(m.kernel(n, R, k) ** 2, axis=(0, 1)) for k in s])
            * (R**2 / (m.A * m.SCALE)) ** 2
        )

    modes = squared(positive)
    off = squared(edge)
    point = np.array([np.mean(m.continuum(k) ** 2) for k in u])
    table = []
    for z in (0.005, 0.02, 0.06, R / 1800):
        delta = z * m.C / R

        def lines(gaps, s):
            angles = delta * gaps[:, None] * np.array([1, m.lines.S / m.X])
            return 2 * np.sin(angles) / (s[:, None, None] + 4 * np.sin(angles / 2) ** 2)

        def pair(s, v):
            return np.einsum(
                "iab,ija,ikb,i->jkab", v, lines(poles, s), lines(RECEIVERS, s), wt
            )

        lattice = (m.C / R) ** 2 * (pair(positive, modes) - pair(edge, off) * R / m.C)

        first = lattice[2:6]

        def polar(gaps):
            a = z * gaps
            return 2 * a / (u[:, None] ** 2 + a**2)

        analytic = (polar(poles).T * (wt * point)) @ polar(RECEIVERS)
        scale = (W @ GAPS) * RECEIVERS * z**2 * np.pi**2 / 4
        wide = (v @ poles) * RECEIVERS * z**2 * np.pi**2 / 4
        table.append(
            dict(
                z=z,
                delta=delta,
                point=(W @ analytic[2:6] / scale).tolist(),
                middle=(W @ first[:, :, 0, 0] / scale).tolist(),
                both=(W @ first.sum(axis=(2, 3)) / scale).tolist(),
                wide_point=(v @ analytic / wide).tolist(),
                wide_both=(v @ lattice.sum(axis=(2, 3)) / wide).tolist(),
                ordinary=(first[1].sum(axis=(1, 2)) / scale).tolist(),
            )
        )
    return dict(period=n, R=R, readings=table)


def run():
    return [check(4096, r) for r in (16, 32, 64, 128)]


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("--verify", action="store_true")
    out = m.HERE / "moments.json"
    data = run()
    if arg.parse_args().verify:
        for row, ref in zip(data, json.loads(out.read_text()), strict=True):
            assert row["R"] == ref["R"] and row["period"] == ref["period"]
            for a, b in zip(row["readings"], ref["readings"], strict=True):
                for x in a:
                    np.testing.assert_allclose(a[x], b[x], rtol=2e-6, atol=1e-6)
    else:
        out.write_text(json.dumps(data, indent=2) + "\n")
