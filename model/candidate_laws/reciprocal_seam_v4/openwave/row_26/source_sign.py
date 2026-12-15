"""Information carried by a measured GH exchange sign on fresh marker trials."""

import json
from pathlib import Path

import numpy as np

from . import source_arms as a

OUT = Path(__file__).with_suffix(".json")
SIGN = (1 / 3, 2)
LOTTERY = (2 / 3, 4)


def components(forms, question=SIGN):
    """Two positive conditional distributions, before their common launch gain."""
    q, b = question
    return forms[0] - q * forms[1] / b, forms[0] + (1 - q) * forms[1] / b


def readings(forms, t, question=SIGN, adjust=False, x=a.ZERO):
    """Compute the Fisher difference from terminal probabilities and their jets."""
    q0, b = question
    q = q0 + b * t
    if not 0 < q.real < 1:
        raise ValueError("both outcomes must occur")
    base, yes = components(forms, question)
    raw = a.sm.jets((1 - q) * base + q * yes, x)
    total = tuple(z.sum(axis=0, keepdims=True) for z in raw)
    marginal = a.sm.ratio(raw, total)
    f, grad, hess = a.sm.ratio(a.sm.jets(q * yes, x), raw)
    r = q if adjust else q0
    norm = r * (1 - r) / b**2
    scale = 1 / np.sqrt(norm * f * (1 - f))
    bend = scale * (2 * f - 1) / (2 * f * (1 - f))
    return (
        *marginal,
        f,
        scale[:, None] * grad,
        scale[:, None, None] * hess + bend[:, None, None] * a.sm.outer(grad, grad),
    )


def surface(forms, question):
    def scalar(adjust):
        return a.sm.curvature(readings(forms, 1e-16j, question, adjust))

    fixed = scalar(False)
    return dict(
        scalar=float(fixed.real),
        centre_slope=float(fixed.imag * 1e16),
        adjusted_slope=float(scalar(True).imag * 1e16),
    )


def report():
    panels = []
    for (tag, j), forms in a.observed():
        even, odd = components(forms)
        # Per-attempt launch parity and terminal locations at zero offset.
        rates = np.stack([2 * even[:, 0, 0], odd[:, 0, 0]])
        rates /= rates.sum()
        panels.append(
            dict(
                tag=tag,
                initial_GH=j,
                joint=rates.tolist(),
                sign=surface(forms, SIGN),
                lottery=surface(forms, LOTTERY),
            )
        )
    return dict(
        manifest_sha256=a.sm.m.reg.DIGEST,
        sign_cut=1,
        terminal_cut=12,
        order=a.sm.m.NAMES,
        panels=panels,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
