"""Coherent charge transfer between two measured pair branches."""

from functools import cache
import json
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from ... import dynamics
from ..rest_reference import branch_ratio as pair
from . import scale_action

OUT = Path(__file__).with_suffix(".json")
Z = pair.Z


def packets(field, q, short):
    """Translate each profile to three cells. The last axis is the line index."""
    c = 4 if short else pair.CENTRE
    x, r = np.repeat([0, 1], len(pair.OFFSETS)), np.tile(pair.OFFSETS, 2)
    shape = pair.lines(field, q)[1]
    if short:
        accept = np.isin((x + r) // 2, [-1, 0])
        shape, x, r = shape[accept], x[accept], r[accept]
    u = np.linalg.qr(shape)[0]
    u *= np.exp(-1j * np.angle(u[(x == 0) & (r == 1)]))
    v = np.zeros((2 * c, 2 * c, 2), complex)
    for j in (-1, 0, 1):
        i = c + 2 * j + x
        v[i, i + r] = np.exp(1j * (pi + q) * j) * u / np.sqrt(3)
    return v


def rates(a, b, q):
    # Orthogonal signed windows make the preparation norms independent of the sought overlap.
    c = len(a) // 2
    h = 2 * cos(2 * q)
    w = np.full(len(a), np.sqrt(3 / (2 + h)))
    w[c : c + 2] *= np.sqrt(h)
    u = w.copy()
    u[c : c + 2] *= -1
    out = []
    for z in Z:
        v = (
            w[:, None, None, None] * a[:, :, :, None]
            + z * u[:, None, None, None] * b[:, :, None, :]
        ) / np.sqrt(2)
        p = (abs(v) ** 2).sum(axis=1)
        assert np.max(abs(p.sum(axis=0) - 1)) < 1e-12
        out.append([p[j : j + 2].sum(axis=0) for j in (c, c + 2)])
    return np.array(out)


def decode(data, q):
    h = 2 * cos(2 * q)
    contrast = np.einsum("k,kcab->cab", Z.conj(), np.asarray(data)) * (2 + h) / 2
    return -contrast[0] / h, contrast[1]


@cache
def eight(field, dose, upper, control=False):
    """Independent active first write on the eight registered sites."""
    sites, guide, start = pair.source(field)
    flux = list(guide.fluxes[start])
    for j in (3, 5):
        flux[guide.edges.index((sites[j], sites[j + 1]))] -= dose
    labels = dict.fromkeys(sites, 0) | {sites[0]: 5}
    if upper:
        labels[sites[1]] = 4
    s = dynamics.Sector(guide.edges, labels, flux)
    indices = tuple(
        np.array([sites.index(s.owners[word.index(t)]) for word in s.words])
        for t in ([5, 4] if upper else [5])
    )
    h = s._generator(s.layers[0])
    if control:
        h += np.diag((abs(np.array(s.fluxes)) == 5).sum(axis=1) / 18)
    return indices, expm(-1j * h)


def first(v, field, dose, control=False):
    if len(v) == 8:
        ix, matrix = eight(field, dose, v.ndim == 3, control)
        return matrix @ v[ix]
    assert not control
    out = v.copy()
    pair.turn(out, field, 0)
    cuts = np.array([-1, 1])
    pos = np.arange(len(v)) - pair.CENTRE
    e = -3 - field + 3 * (pos[:, None] > cuts)
    change = np.sum((e - dose) ** 2 - e**2, axis=1) / 108
    out *= np.exp(-1j * change[:, None, None])
    return out.reshape(-1, 2)


def single(field, dose, q):
    # The same pitch window, with no upper.
    j = np.arange(-1, 2)

    def arm(k):
        v = np.zeros(8, complex)
        v[4 + 2 * j] = np.exp(1j * (pi + k) * j) / np.sqrt(3)
        return v

    return abs(np.vdot(first(arm(q), field, 0), first(arm(-q), field, dose))) ** 2


def infer(positive, negative, q, n):
    r = sqrt(positive / negative)

    def residual(k):
        return 2 * sin(k) * sin(2 * q) / (1 + 2 * cos(k) * cos(2 * q)) - (r - 1) / (
            r + 1
        )

    return brentq(residual, 0, 0.2, xtol=1e-14) / (6 * n)


def panel(field, q, short, chi):
    a, b = (packets(field, k, short) for k in (q, -q))
    data = rates(a, b, q)
    m, side = decode(data, q)
    assert np.max(abs(m * np.exp(-2j * q) - side)) < 1e-12

    # Basis-independent sharp probabilities, pooled over both inputs.
    def prob(v):
        return (abs(v) ** 2).sum(axis=2) / 2

    affinity = np.sqrt(prob(a) * prob(b)).sum()
    power = np.linalg.svd(m, compute_uv=False) ** 2
    target = first(a, field, 0)
    tests = []
    inferred = []
    for dose in (1, -1, 2, -2):
        transfer = abs(target.conj().T @ first(b, field, dose)) ** 2
        ref = single(field, dose, q)
        forecast = ((1 + 2 * cos(6 * chi * dose - 2 * q)) / 3) ** 2
        tests.append(
            dict(
                dose=dose,
                single=ref,
                reference_prediction=forecast,
                prediction=(abs(m) ** 2 * forecast).tolist(),
                direct=transfer.tolist(),
            )
        )
        if dose < 0:
            measured = [np.sum(row["direct"]) for row in tests[-2:]]
            row = dict(n=-dose, chi=infer(*measured, q, -dose))
            if short:
                plus = abs(target.conj().T @ first(b, field, -dose, True)) ** 2
                row.update(
                    changed=plus.tolist(),
                    apparent=infer(plus.sum(), measured[1], q, -dose),
                )
            inferred.append(row)
    return dict(
        field=field,
        q=q,
        seats=len(a),
        rates=data.tolist(),
        loss=1 - power.mean(),
        powers=power.tolist(),
        affinity=affinity,
        held=tests,
        inferred=inferred,
    )


def report():
    prior = json.loads(scale_action.OUT.read_text())
    kernel, _, _, _ = scale_action.calibrate(prior["controls"]["native"]["records"])
    chi = kernel[0, 0]
    return dict(
        manifest=prior["manifest"],
        sites=prior["holders"],
        chi=chi,
        panels=[
            panel(f, q, short, chi)
            for f in (-1, 0)
            for q in (0.03, 0.06)
            for short in (False, True)
        ],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
