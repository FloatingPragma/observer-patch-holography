"""Hold the marginal preparation fixed and change how an arm label is given."""

import json
from pathlib import Path

import numpy as np

from . import source_metric as sm
from . import spot_counts as c

OUT = Path(__file__).with_suffix(".json")
H = 1 / 24
ZERO = np.zeros(3)


def families(forms, t, h, fraction):
    """Two labelled branches for the same marginal P+tB."""
    p, b = forms
    centre = p + (1 - fraction) * t * b
    w = (1 + fraction * t / h) / 2
    return w * (centre + h * b), (1 - w) * (centre - h * b)


def gradients(forms, t, h, fraction, x=ZERO):
    a, b = forms
    raw = sm.jets(a + t * b, x)
    total = tuple(z.sum(axis=0, keepdims=True) for z in raw)
    p, dp, d2p = sm.ratio(raw, total)
    u, du, d2u = sm.ratio(sm.jets(b, x), raw)
    k = fraction * t
    denom = (1 - k * u) ** 2 - (h * u) ** 2
    slope = np.sqrt((1 - (k / h) ** 2) / denom)
    bend = slope * (k + (h * h - k * k) * u) / denom
    return (
        p,
        dp,
        d2p,
        u,
        slope[:, None] * du,
        slope[:, None, None] * d2u + bend[:, None, None] * sm.outer(du, du),
    )


def disclose(t, h, alpha):
    """Conditional probabilities of reporting + given same or different colours."""
    w = 2 / 3 + 4 * t
    high = w + 4 * (h - alpha * t)
    prior = (1 + alpha * t / h) / 2
    return prior * (1 - high) / (1 - w), prior * high / w


def fixed(forms, t, same, distinct):
    """Keep P(+|lottery) fixed. Normalize only by the initial variance."""
    p, dp, d2p, u, du, ddu = sm.records(forms, delta=t, x=ZERO)

    def parameters(w):
        return same + (distinct - same) * w, (distinct - same) * w * (1 - w) / 4

    prob0, d0 = parameters(2 / 3)
    norm = d0 / np.sqrt(prob0 * (1 - prob0))
    prob, d = parameters(2 / 3 + 4 * t)
    f = prob + d * u
    slope = d / norm / np.sqrt(f * (1 - f))
    bend = slope * d * (2 * f - 1) / (2 * f * (1 - f))
    return (
        p,
        dp,
        d2p,
        u,
        slope[:, None] * du,
        slope[:, None, None] * ddu + bend[:, None, None] * sm.outer(du, du),
    )


def frozen(forms, same, distinct):
    v = sm.curvature(fixed(forms, 1e-16j, same, distinct))
    return dict(
        given_same=same,
        given_different=distinct,
        scalar=float(v.real),
        slope=float(v.imag * 1e16),
    )


def contrast(forms, h=H):
    values = []
    eps = 1e-16
    for alpha in (0, 1, 1.5, 2):
        data = gradients(forms, 1j * eps, h, alpha)
        value = sm.curvature(data)
        values.append(
            dict(
                fraction=alpha, scalar=float(value.real), slope=float(value.imag / eps)
            )
        )
    return values


def observed():
    data = json.loads(sm.OUT.read_bytes())
    for r in data["panels"]:
        low, high = c.read(np.array(data["normalizers"]), np.array(r["frequencies"]))
        yield (
            (r["tag"], r["initial_GH"]),
            ((low + high) / 2, (high - low) / (2 * c.DIAL)),
        )


def report():
    return dict(
        scope="Same marginal family, different disclosure of a preparation label. No physical area calibration.",
        manifest_sha256=sm.m.reg.DIGEST,
        cut=12,
        half_step=H,
        panels=[
            dict(
                tag=tag,
                initial_GH=j,
                comparisons=contrast(forms),
                frozen=frozen(forms, 1 / 4, 5 / 8),
                lottery=frozen(forms, 0, 1),
                limiting_slope=sm.scalar(forms, x=ZERO)[1],
            )
            for (tag, j), forms in observed()
        ],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
