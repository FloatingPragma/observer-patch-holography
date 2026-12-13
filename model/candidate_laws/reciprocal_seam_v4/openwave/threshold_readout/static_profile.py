"""Recover static electric gradients from stationary lower populations on a path."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ...research.free_records.box import cli
from . import collapse as c


def check_branch(p, odd):
    if min(p) < 0.0481 or max(abs(np.diff(np.log(p)))) > np.log(2.04):
        raise ValueError("Charge profile outside the response box")
    correlation = (p[:-1] + p[1:] - 2 * odd) / (2 * np.sqrt(p[:-1] * p[1:]))
    if min(correlation) < 0.8:
        raise ValueError("Unresolved turn orientation")


def fixed(p, gradients, g):
    """One phase closure iteration. Unknown scalar prices cancel."""
    t = gradients / 2
    w = np.hypot(g, t)
    b = np.cos(w) + 1j * t * np.sinc(w / np.pi)
    r = abs(b)
    y = np.zeros(len(p))
    for i, ratio in enumerate((p[1:] / p[:-1], p[:-1] / p[1:])):
        angle = np.arccos((1 + r**2 - (1 - r**2) * ratio) / (2 * r))
        y[i : i + len(t)] += angle - g + (-1) ** i * (np.angle(b) - t)
    return np.diff(y) / 3


def invert(p, odd, g):
    check_branch(p, odd)
    d = np.zeros(len(p) - 1)
    for _ in range(36):
        d = np.clip(fixed(p, d, g), -0.2, 0.2)
    if max(abs(fixed(p, d, g) - d)) > 1e-11:
        raise ValueError("No stationary closure in the calibrated interval")
    return d


def mode(unitary):
    # Strip the scalar using the spatial mean of the site prices.
    z, v = np.linalg.eig(unitary)
    theta = (-np.angle(z) + 1) % (2 * np.pi) - 1
    order = np.argsort(theta)
    return v[:, order]


def release(chart, u, changed, mix=False):
    """Registered six or twelve position propagation with the recorded priorities."""
    n = len(u) + 1
    tree, at, order = c.extent.setup(n, chart)
    s = Sector(
        tree.edges, dict(zip(tree.owners, tree.initial, strict=True)), u[order] - 2
    )
    if changed:
        h = c.probe(n, True)
        s.electric += (np.array(s.fluxes) @ h[order]) ** 2 / (432 * (h @ h))
    phases = [expm(-1j * s._generator(active)) for active in s.layers]
    unitary = np.exp(3j * np.mean(s.electric)) * phases[2] @ phases[1] @ phases[0]
    v = mode(unitary)[:, :2]
    weights = np.array([0.95, 0.05] if mix else [1.0, 0.0])
    initial = (v * weights) @ v.conj().T
    before = initial.diagonal().real[np.argsort(at)]
    odd = np.zeros(n - 1)
    for gate, active in zip(phases, s.layers, strict=True):
        for k in active:
            odd[order[k]] = (abs(v - v[s.swaps[k]]) ** 2 @ weights).sum() / 4
        v = gate @ v
        p = (abs(v) ** 2 @ weights)[np.argsort(at)]
        np.testing.assert_allclose(p, before, atol=1e-13, rtol=0)
    terminal = (v * weights) @ v.conj().T
    overlap = np.trace(terminal @ initial).real
    return dict(
        profile=p.tolist(),
        odd=odd.tolist(),
        swap_reject=float(max(0, 1 - overlap) / 2),
    )


def predict(chart, d, g):
    """Predict a held mixed-wave charge profile from the measured gradients."""
    n = len(d) + 1
    tree, _, order = c.extent.setup(n, chart)
    price = np.r_[0, np.cumsum(d)]
    diff = np.diff(np.eye(n), axis=0)
    f = np.eye(n)
    for layer in tree.layers:
        links = diff[order[list(layer)]]
        h = np.diag(price - price.mean()) + g * links.T @ links
        f = expm(-1j * h) @ f
    return abs(mode(f)[:, 0]) ** 2


def pair(chart, u, changed, g, mix=False):
    n = len(u) + 1
    arms = [release(chart, sign * u, changed, mix) for sign in (1, -1)]
    p, v = [np.asarray(r["profile"]) for r in arms]
    a, b = [invert(np.asarray(r["profile"]), np.asarray(r["odd"]), g) for r in arms]
    field = u + (p - v) @ c.extent.signs(n)
    return (
        dict(
            wave=u.tolist(),
            arms=arms,
            field_gain=float(field @ u / (u @ u)),
            screened_price=float((a - b) @ field / (16 * (u @ u))),
            price=float((a - b) @ u / (16 * (u @ u))),
        ),
        (a + b) / 2,
        (a - b) / 2,
    )


def read(mounted=False):
    chart = c.extent.wiring(mounted)
    ref = Path(c.__file__).with_suffix(".json").read_bytes()
    old = json.loads(ref)
    assert old["chart"] == chart
    g, _, digest = c.extent.calibration()
    observations = []
    for changed in (False, True):
        for n in (6, 12):
            h, _, waves = c.extent.ruler(n, chart)
            broad, fine = (c.probe(n, i) for i in (False, True))
            for i, u in enumerate((broad, fine)):
                j = (i + 1) * n // 3 - 1
                np.testing.assert_allclose(
                    u / np.linalg.norm(u), waves[:, j], atol=1e-12, rtol=0
                )
                assert abs(h[j] - (0.5 + i)) < 1e-12
            b, x, v = pair(chart, broad, changed, g)
            f, y, w = pair(chart, fine, changed, g)
            np.testing.assert_allclose(x, y, rtol=0, atol=1e-12)
            forecast = [predict(chart, x + sign * (v + w), g) for sign in (1, -1)]
            held, _, _ = pair(chart, broad + fine, changed, g)
            np.testing.assert_allclose(
                forecast, [r["profile"] for r in held["arms"]], atol=2e-12, rtol=0
            )
            observations.append(
                dict(
                    n=n,
                    changed=changed,
                    broad=b,
                    fine=f,
                    forecast=np.array(forecast).tolist(),
                    held=held,
                )
            )
    mixture = pair(chart, c.probe(6, False), False, g, mix=True)[0]
    return dict(
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        collapse_sha256=sha256(ref).hexdigest(),
        calibration_sha256=digest,
        exchange=g,
        observations=observations,
        mixture_control=mixture,
    )


if __name__ == "__main__":
    cli(read, __file__)
