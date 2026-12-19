"""Propagate the conditional ball directly. All targets are delivered readings."""

import json

import numpy as np
from scipy.integrate import quad
from scipy.special import spherical_jn
from scipy.stats import chi2

from ...unison_loom import moment_map, relativity as kg
from .. import field_transfer as transfer
from . import radius, validation
from .read import HERE


def trace(info, inst, model, point):
    """Normalized spatial eigenfunctions at a proposed interior point."""
    vertices = kg.chart(info["faces"]).xyz
    M = abs(inst["C"]).sum(0) / 6
    r = np.linalg.norm(point)
    if not 0 < r <= 1:
        raise ValueError("need a noncentral point in the ball")
    values = []
    for ell, q in enumerate(model["roots"][:2], 1):
        # Choose the closest orthogonal orientation to the received modes.
        Y = moment_map.basis(vertices, ell)
        u, _, vt = np.linalg.svd(Y.T @ (M[:, None] * inst["V"][:, kg.band(ell)]))
        harmonics = moment_map.basis((point / r)[None, :], ell)[0] @ u @ vt
        norm = quad(lambda x: (x * spherical_jn(ell, q * x)) ** 2, 0.0, 1.0)[0]
        values.extend(harmonics * spherical_jn(ell, q * r) / np.sqrt(4 * np.pi * norm))
    return np.asarray(values)


def evolve(model, x0, j, m):
    h = kg.H
    phase = model["speed"] * np.repeat(model["roots"][:2], [3, 5])
    freq = phase / h
    c, s = np.cos(phase), np.sin(phase)
    k = np.sqrt(2 - 2 * c) / h
    B = k * np.sqrt(phase / s)
    q, p = np.zeros(8), -B * x0
    observations = []
    for change, polarization in zip(j, m, strict=True):
        electric = B * q
        x = h * electric / 2 - p / B
        impulse = change - h * k * polarization
        q = q + impulse / B
        p = p + B * h * impulse / 2
        q, p = c * q + s * p / freq, c * p - s * freq * q
        observations.extend([electric, k * x + polarization, B * q])
    return np.array(observations), B


def read(info, tape, model):
    inst, src, _ = transfer.prepare(info, tape["lo"][0] - tape["hi"][0])
    arg = {k: v[..., :8] for k, v in src.items()}
    yhat, B = evolve(model, **arg)
    absent, _ = evolve(model, **dict(arg, m=np.zeros_like(arg["m"])))
    observed = transfer.projected(tape, inst)[:, :8]
    # Check against the earlier surface reading after the independent rotation.
    ref = kg.propagate(**arg, k=inst["k"][:8])
    err = abs(yhat - ref).max()
    if err > 1.0e-7:
        raise ArithmeticError("different sampled field")
    alpha = inst["alpha"][:8]
    weight = kg.S * np.array([np.ones(8), 1 / alpha, np.ones(8)])

    def loss(pred):
        return np.sum(weight * (observed - pred).reshape(-1, 3, 8) ** 2)

    # With no polarization prediction use actual noisy loop reports. Each
    # residual uses a disjoint triple of pointers, no sample is counted twice.
    force = kg.H * inst["k"][:8]
    residual = observed[2::3] - observed[::3] - arg["j"] + force * observed[1::3]
    power = np.sum(kg.S * residual**2 / (2 + alpha * force**2))
    t = info["passes"]
    point = moment_map.bearings(info)[0] / 2
    psi = (yhat[2::3] / B) @ trace(info, inst, model, point)
    curved = psi * (1 - 0.75 * (0.05 + 0.10 * np.arange(1, t + 1) / 640))
    return dict(
        n=int(observed.size),
        loss=loss(yhat),
        without_m=loss(absent),
        force_loss=power,
        surface_error=err,
        hypothetical=dict(flat=psi.tolist(), growing=curved.tolist()),
    )


def run():
    model = json.loads((HERE / "wall.json").read_bytes())["calibration"]
    panels = {}
    for name, pin in [("neutral", radius.PIN), ("check", validation.PIN)]:
        cases = {}
        for key, info, tape, *_ in radius.receipts(name, pin):
            cases[key] = read(info, tape, model)
            print(key, cases[key]["surface_error"], flush=True)
        pool = {
            k: sum(r[k] for r in cases.values())
            for k in ["n", "loss", "without_m", "force_loss"]
        }
        pool["upper"] = chi2.sf(pool["loss"], pool["n"])
        pool["force_upper"] = chi2.sf(pool["force_loss"], pool["n"] // 3)
        panels[name] = dict(manifest=pin, cases=cases, pool=pool)
        print(name, pool, flush=True)
    return dict(calibration=model, panels=panels)


if __name__ == "__main__":
    (HERE / "bulk.json").write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n")
