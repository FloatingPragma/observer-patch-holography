"""One-history tests of joint field response on unmodified L2 starts."""

import json
from math import sqrt

import numpy as np
from scipy.stats import chi2, norm

from .. import window
from ..seat_stress import forecast as f
from . import settle

ALPHA = 0.01 / 12


def sources(head, lab):
    mesh, _, _, a, b, x = f.arrangements(head, lab)
    j = x - a
    d = j * ((a + b) == 3)
    v = j * ((a + b) == 1)
    c = j * (abs(a - b) == 2)
    if not np.array_equal(d + v + c, j):
        raise ValueError("gain classification")
    return mesh, d, v, c


def predictions(mesh, opening, d, v, c):
    def predict(j):
        return np.stack([t for t, _, _ in f.path(mesh, opening, j)])[1:]

    j = d + v + c
    full = predict(j)
    curl = j @ f.circuits(mesh)[1].T
    phases = curl[..., None] * np.array([1 / 9, -1 / 6])
    # Dephase the forecast by the known last central turn. Keep all
    # earlier terms and replace only that phase by its linear tangent.
    z = full[..., 0::2] + 1j * full[..., 1::2]
    linear = z * np.exp(-1j * phases) * (1 + 1j * phases)
    tangent = np.empty_like(full)
    tangent[..., 0::2] = linear.real
    tangent[..., 1::2] = linear.imag
    return dict(
        full=full,
        meeting=predict(c),
        double=predict(d + c),
        vacancy=predict(v + c),
        tangent=tangent,
    )


def test(delta, direction):
    size = float(np.linalg.norm(direction))
    if size < 1e-10:
        return dict(norm=size, separated=False)
    z = float(np.sum(delta * direction) / (sqrt(3) * size))
    tail = float(norm.sf(z))
    return dict(
        norm=size, expected_z=size / sqrt(3), z=z, tail=tail, separated=tail < ALPHA
    )


def score(models, measured):
    full = models["full"]
    simple = models["double"] + models["vacancy"] - models["meeting"]
    tangent = models["tangent"]
    design = np.column_stack(
        [np.ones(full.size // 4)]
        + [models[k].reshape(-1, 4) for k in ("meeting", "double", "vacancy")]
    )
    u, values, _ = np.linalg.svd(design, full_matrices=False)
    rank = int(sum(values > values[0] * 1e-12))
    basis = u[:, :rank]
    contract = full.reshape(-1, 4)
    outside = (contract - basis @ (basis.T @ contract)).reshape(full.shape)
    # A truncated column could invalidate the arbitrary-coefficient test.
    if rank != design.shape[1]:
        raise ValueError("rank-deficient comparison")
    power = float(np.sum((measured - full) ** 2) / 3)
    tail = 2 * float(min(chi2.sf(power, full.size), chi2.cdf(power, full.size)))
    return dict(
        readings=full.size,
        power=power,
        two_sided=tail,
        compatible=tail >= ALPHA,
        rank=rank,
        zero_contrast=int(np.count_nonzero(np.abs(full - simple) < 1e-10)),
        separate=test(measured - simple, full - simple),
        flexible=test(measured, outside),
        tangent=test(measured - tangent, full - tangent),
    )


def inputs(h, t):
    length = min(24, h["passes"])
    head, columns = window.through(h, t, length - 1)
    mesh, d, v, c = sources(head, columns["lab"])
    return mesh, columns["lo"][0] - columns["hi"][0], d, v, c


def one(h, t):
    if h["passes"] < 2:
        return dict(writes=h["passes"])
    args = inputs(h, t)
    model = predictions(*args)
    return dict(
        writes=h["passes"],
        moves=[int(np.count_nonzero(i)) for i in args[2:]],
        **score(model, t["rate"][1:24]),
    )


def report():
    return {
        key: one(h, t)
        for key, h, t in settle.verified(settle.JOINT, settle.MIX, settle.mix_pin())
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
