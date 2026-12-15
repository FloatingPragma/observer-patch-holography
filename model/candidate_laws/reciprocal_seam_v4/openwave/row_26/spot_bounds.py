"""Interval certificate on the fourteen calibrated terminal frequency vectors."""

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from flint import arb, arb_mat, ctx

from . import spot_counts as counts

OUT = Path(__file__).with_suffix(".json")


@dataclass
class Jet:
    """Order one in s, with independent interval enclosures for both coefficients."""

    x: arb
    d: arb

    def __add__(self, b):
        return Jet(self.x + b.x, self.d + b.d)

    def __sub__(self, b):
        return Jet(self.x - b.x, self.d - b.d)

    def __mul__(self, b):
        return Jet(self.x * b.x, self.x * b.d + self.d * b.x)

    def __truediv__(self, b):
        q = self.x / b.x
        return Jet(q, (self.d - b.d * q) / b.x)


def filters(data, gain_error):
    """Linear filters for the normalized position probabilities and their spatial jets."""
    assert data["settings"][0] == [0, 0, 0]
    design = [counts.basis(np.array(x)) for x in data["settings"]]
    inv = arb_mat([[int(v) for v in row] for row in design]).inv()
    gain = np.array([arb(v, gain_error) for v in data["normalizers"]])
    coef = np.array(inv.tolist()) * gain / gain[0]
    p = np.array([arb(int(i == 0)) for i in range(14)])
    g0 = coef[1:4].sum(1)
    g = coef[1:4] - g0[:, None] * p
    h = coef[[[4, 7, 8], [7, 5, 9], [8, 9, 6]]].copy()
    for j in range(3):
        h[j, j] *= 2
    h -= h.sum(2)[:, :, None] * p
    h -= g0[:, None, None] * g + g0[None, :, None] * g[:, None]
    return p, g, h


def frame(p, g, h, rates):
    """Pick any fixed invertible basis. Floating point here only proposes a basis."""
    mid = rates.mean(0)
    a = np.array(g, float) @ mid
    metric = (a / mid[0]) @ a.T
    v = np.linalg.inv(np.linalg.cholesky(metric))
    assert arb_mat(v.tolist()).det().abs_lower() > 0
    z = np.array([[arb(x) for x in row] for row in v])
    h = np.moveaxis(z @ np.moveaxis(h, -1, 0) @ z.T, 0, -1)
    g = z @ g
    a = v @ a
    normal = np.array(h, float) @ mid - a[:, None, :] * a[None, :, :] / (2 * mid[0])
    connection = (normal / mid[0]) @ a.T
    connection = (connection + connection.swapaxes(0, 1)) / 2
    h -= np.array([arb(v) for v in connection.flat]).reshape(3, 3, 3) @ g
    return np.vstack([p, g, h.reshape(9, 14)])


def curvature(data, entry, merged, eps, gain_error="0"):
    vals = np.array(entry["frequencies"])
    rates = np.array([arb(str(x), eps) for x in vals.flat]).reshape(vals.shape)
    if merged:
        rates[:, :, 0] += rates[:, :, 5]
        rates = np.delete(rates, 5, axis=2)
    assert all(v > 0 for v in rates.flat)
    weight = frame(*filters(data, gain_error), rates.astype(float))
    lo, hi = weight @ rates
    n = lo.shape[1]
    jets = np.array(
        [Jet((a + b) / 2, 6 * (b - a)) for a, b in zip(lo.flat, hi.flat, strict=True)]
    ).reshape(13, n)
    p, first, second = jets[0], jets[1:4].T, jets[4:].T.reshape(n, 3, 3)
    grad = first / p[:, None]
    metric = first.T @ grad
    dual, det = inverse(metric)
    half = Jet(arb(1) / 2, arb(0))
    h = second / p[:, None, None] - grad[:, :, None] * grad[:, None, :] * half
    t = (first.T @ h.reshape(n, 9)).reshape(3, 3, 3)
    s = (dual @ t.reshape(3, 9)).reshape(3, 3, 3)

    return (p @ minors(metric, h, h) - minors(metric, t, s).sum()) / (det * half)


def inverse(metric):
    """Inverse and determinant with derivatives. This Gram matrix is PSD."""
    g0 = arb_mat([[v.x for v in row] for row in metric])
    assert g0.det() > 0
    g1 = arb_mat([[v.d for v in row] for row in metric])
    inv = g0.inv()
    slope = -inv * g1 * inv
    dual = np.array([[Jet(inv[i, j], slope[i, j]) for j in range(3)] for i in range(3)])
    det = Jet(g0.det(), g0.det() * (inv * g1).trace())
    return dual, det


def minors(metric, x, y):
    """Bilinear form with diagonal equal to metric:cofactor(x)."""
    j, k = np.roll(np.arange(3), -1), np.roll(np.arange(3), 1)
    z = (
        x[:, j[:, None], j] * y[:, k[:, None], k]
        - x[:, j[:, None], k] * y[:, k[:, None], j]
    )
    return (metric * z).sum((1, 2))


def read():
    return json.loads(counts.OUT.read_text(), parse_float=str)


def bound(q, limits):
    lo, hi = limits
    assert arb(lo) < q < arb(hi)
    return [lo, hi]


def report():
    data = read()
    with ctx.workprec(128):
        gain_error = "1e-8"
        cases = []
        for item, (tag, eps, limits) in zip(
            data["results"],
            [
                (4, "4e-9", [["-2.03", "-0.27"], ["4.48", "5.39"]]),
                (5, "1e-8", [["-9.47", "-6.86"], ["0.25", "1.86"]]),
            ],
            strict=True,
        ):
            assert item["probe"] == tag
            boxes = [
                bound(curvature(data, item, merged, eps, gain_error).d, pair)
                for merged, pair in enumerate(limits)
            ]
            cases.append(
                dict(
                    tag=tag,
                    frequency_abs_error=eps,
                    full_slope=boxes[0],
                    merged_slope=boxes[1],
                )
            )
    return dict(
        scope="Sufficient bounds on dR/ds for model frequencies, not sampling errors achieved.",
        source=counts.OUT.name,
        manifest_sha256=data["manifest_sha256"],
        terminal_cut=data["terminal_cut"],
        gain_abs_error=gain_error,
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
