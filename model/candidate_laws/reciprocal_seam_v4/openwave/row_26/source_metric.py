"""A source comparison using only the information added by disclosing the arm."""

from pathlib import Path
import json
from math import pi

import numpy as np

from . import spot_counts as c
from . import spot_metric as m

OUT = Path(__file__).with_suffix(".json")


def jets(forms, x):
    v = np.vstack((m.feature(x), np.column_stack((np.zeros(3), np.eye(3), 2 * x))))
    a = v @ forms @ v.T
    return (
        a[:, 0, 0],
        2 * a[:, 0, 1:],
        2 * a[:, 1:, 1:] + 4 * (forms[:, 4] @ v[0])[:, None, None] * np.eye(3),
    )


def outer(u, v):
    return u[..., None] * v[..., None, :]


def ratio(n, d):
    """Second order spatial derivatives of n/d, row by row."""
    a, b, c = n
    k, g, h = d
    value = a / k
    grad = (b - value[:, None] * g) / k[:, None]
    hess = (c - value[:, None, None] * h - outer(grad, g) - outer(g, grad)) / k[
        :, None, None
    ]
    return value, grad, hess


def records(forms, delta=0, h=0, x=m.CENTRE):
    # First compare terminal counts with the source label still hidden.
    base, slope = forms
    raw = jets(base + delta * slope, x)
    total = tuple(z.sum(axis=0, keepdims=True) for z in raw)
    p, dp, d2p = ratio(raw, total)
    score, du, ddu = ratio(jets(slope, x), raw)
    # The receiver infers the conditional arm probability (1+h*score)/2.
    c = 1 / np.sqrt(1 - (h * score) ** 2)
    a = c[:, None] * du
    b = c[:, None, None] * ddu + (h * h * score * c**3)[:, None, None] * outer(du, du)
    return p, dp, d2p, score, a, b


def metric(data):
    p, _, _, _, a, _ = data
    return a.T @ (p[:, None] * a)


def curvature(data):
    """Contraction in the three independent preparation directions.

    Terms containing third derivatives of the arm angle cancel before
    evaluating the curvature. No difference of nearly equal metrics is used.
    """
    p, dp, d2p, _, a, b = data
    inv = np.linalg.inv(metric(data))

    def tr(z):
        return np.trace(z, axis1=-2, axis2=-1)

    def dot(u, v):
        return np.sum(u * v, axis=-1)

    hu = b @ inv
    r = p @ (tr(hu) ** 2 - tr(hu @ hu))
    r += 2 * np.sum(
        dot(dp, a @ inv) * tr(hu) - np.einsum("ni,nij,nj->n", dp @ inv, b, a @ inv)
    )
    r += np.sum(
        np.einsum("ni,nij,nj->n", a @ inv, d2p, a @ inv)
        - tr(d2p @ inv) * dot(a, a @ inv)
    )
    # Lowered connection, last index is the output.
    connection = np.einsum("n,nij,nk->ijk", p, b, a)
    t = np.einsum("ni,nj,nk->ijk", dp, a, a)
    connection += (t + t.transpose(1, 0, 2) - t.transpose(1, 2, 0)) / 2
    u = np.einsum("ik,jl->ijkl", inv, inv) - np.einsum("ij,kl->ijkl", inv, inv)
    return r + np.einsum("ijm,kln,mn,ijkl->", connection, connection, inv, u)


def scalar(forms, h=0, x=m.CENTRE):
    data = records(forms, delta=1j * 1.0e-16, h=h, x=x)
    R = curvature(data)
    return float(R.real), float(R.imag * 1.0e16)


def run(tag, j):
    bank = m.panels(tag, j, list(range(9, 19)))
    out = {}
    for cut, forms in bank.items():
        rec = records(forms)
        values = np.linalg.eigvalsh(metric(rec))
        reading = dict(eigenvalues=values.tolist())
        if cut >= 12:
            r, s = scalar(forms)
            reading.update(
                scalar=r,
                derivative=s,
                area_coefficient=-2 * pi * s / 15,
                finite_half_step=scalar(forms, h=1 / 24),
                finite_step=scalar(forms, h=1 / 12),
            )
        out[str(cut)] = reading
    gains, hits = c.trials(bank[12], c.SETTINGS)
    held_norm, held = c.trials(bank[12], c.HELD)
    predict = (
        np.array(list(map(c.basis, c.HELD)))
        @ c.invert(gains, hits)
        / held_norm[:, None]
    )
    observed = [scalar(bank[12], x=m.CENTRE + c.STEP * y) for y in c.HELD]
    return dict(
        tag=tag,
        initial_GH=j,
        stops=out,
        frequencies=hits.tolist(),
        held=held.tolist(),
        held_curvatures=observed,
        max_held_error=float(abs(predict - held).max()),
    )


def report():
    return dict(
        scope="Change in distinguishability of the source label. No independently calibrated physical length.",
        manifest_sha256=m.reg.DIGEST,
        start=1,
        frequency_cut=12,
        site_order=m.NAMES,
        source_rates=[0.25, 5 / 12],
        step=c.STEP,
        settings=c.SETTINGS.tolist(),
        held_settings=c.HELD.tolist(),
        normalizers=c.trials(m.panels(4, 0, [12])[12], c.SETTINGS)[0].tolist(),
        panels=[run(tag, j) for tag in (4, 5) for j in (0, 7 - {4: 1, 5: 4}[tag])],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
