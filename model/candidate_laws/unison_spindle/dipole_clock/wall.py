"""Conformal ambiguity and a proposed radial derivative measurement at the wall."""

import json
from itertools import chain

from scipy.special import spherical_jn
from scipy.optimize import brentq
from scipy.stats import norm
from scipy.integrate import quad
import numpy as np

from . import radius, sampling, validation, flight
from .. import field_transfer as transfer
from ..causal_clock import placement
from ...unison_loom import relativity as kg
from .read import HERE

CUT = float(norm.isf(0.01 / (2 * 18 * 4)))


def root(degree, beta):
    return brentq(
        lambda x: x * spherical_jn(degree, x, True) + beta * spherical_jn(degree, x),
        1.0,
        degree + 4.0,
        xtol=1e-14,
    )


def calibrate(k):
    phase = 2 * np.arcsin(kg.H * np.asarray(k) / 2) + 2 * np.pi * np.array([2, 3])
    beta = brentq(
        lambda b: root(2, b) / root(1, b) - phase[1] / phase[0], 0.0, 20.0, xtol=1e-14
    )
    roots = np.array([root(d, beta) for d in (1, 2, 3)])
    v = phase[0] / roots[0]
    err = max(
        abs(v * roots[:2] - phase).max(),
        max(sampling.check(p, x) for p, x in zip(phase, k, strict=True)),
    )
    if err > 1e-10:
        raise ArithmeticError("incorrect modal response")
    return dict(
        beta=beta,
        speed=v,
        roots=roots.tolist(),
        error=err,
        third=(v * roots[2]) % (2 * np.pi),
    )


def geometry(b):
    def inv(r):
        return 1 - b * (1 - r * r)

    return dict(
        centre_rate=1 / inv(0.0),
        radius=quad(lambda r: 1 / inv(r), 0.0, 1.0)[0],
        volume_ratio=quad(lambda r: 3 * r * r / inv(r) ** 3, 0.0, 1.0)[0],
        arrival_slope=1 - 4 * b,
    )


def readings(info, tape, model):
    inst, source, error = transfer.prepare(info, tape["lo"][0] - tape["hi"][0])
    y = transfer.projected(tape, inst)
    reference = kg.propagate(**source, k=inst["k"])[2:-1:3, :8]
    closing = y[2:-1:3, :8]
    opening = y[3::3, :8]
    # Verify that the field's speed is enough even with coincident origins.
    mesh, _, _, _, U, *_ = flight.ledger(info)
    i, j = mesh.pair.T
    cost = 2 * np.arcsin(np.linalg.norm(U[i] - U[j], axis=1) / 2)
    slack = placement.schedule(
        mesh, cost[None, :], np.zeros(mesh.n), 1 / model["speed"], 0.001
    )
    if slack <= 0 or len(reference) != info["passes"] - 1:
        raise ValueError("clock or shape")
    x = np.arange(1, len(reference) + 1) / 640
    basis = np.column_stack([x**p for p in range(5)])

    def project(matrix):
        return ((reference * matrix).sum(axis=1) @ basis).tolist()

    return dict(
        close=project(closing),
        opening=project(opening),
        var=project(3 * reference),
        slack=slack,
        labels=len(x),
        clock_end=geometry(0.05 + 0.10 * info["passes"] / 640),
    )


def combine(rows, beta):
    c, o, w = [
        np.sum([r[k] for r in rows], axis=0) for k in ("close", "opening", "var")
    ]

    def contrast(b, rate=0):
        a, d = 1 - 2 * b / beta, -2 * rate / beta
        return (o[0] - a * c[0] - d * c[1]) / np.sqrt(
            w[0] * (1 + a * a) + 2 * a * d * w[1] + d * d * w[2]
        )

    def allowed(b, rate):
        # Two equations in an unknown gain g, with weight 1 or t/640.
        # Bonferroni inversion. A missing finite component would need special handling.
        a, d = 1 - 2 * b / beta, -2 * rate / beta
        sets = []
        for i in (0, 1):
            j = 2 * i
            m = a * c[i] + d * c[i + 1]
            u = w[j] * (a * a) + 2 * a * d * w[j + 1] + d * d * w[j + 2]
            sets.append(bounds(o[i], m, w[j], u, norm.isf(0.01 / (2 * 2 * 2 * 18))))
        return dict(
            tests=sets,
            compatible=bool(max(r[0] for r in sets) <= min(r[1] for r in sets)),
        )

    lower, upper = bounds(o[0], c[0], w[0], w[0], CUT)
    return dict(
        n=sum(r["labels"] for r in rows) * 8,
        flat=contrast(0.0),
        fixed=contrast(0.10),
        growing=contrast(0.05, 0.10),
        constant_interval=[beta * (1 - upper) / 2, beta * (1 - lower) / 2],
        gain_flat=allowed(0.0, 0.0),
        gain_growing=allowed(0.05, 0.10),
    )


def bounds(y, x, vy, vx, z):
    A = x * x - z * z * vx
    D = x * x * y * y - A * (y * y - z * z * vy)
    if A <= 0 or D < 0:
        # The vacuous outer interval cannot contribute an exclusion.
        return [-np.finfo(float).max, np.finfo(float).max]
    return [(x * y - np.sqrt(D)) / A, (x * y + np.sqrt(D)) / A]


def run():
    data = json.loads((HERE / "sampling.json").read_bytes())
    model = calibrate(data["layout"]["calibration"])
    if model["speed"] <= data["synchronous"]["required"]:
        raise ArithmeticError("slow")
    panel = dict(neutral={}, check={})
    rows = chain(radius.receipts(), radius.receipts("check", validation.PIN))
    for key, info, tape, *_ in rows:
        group = "neutral" if key.startswith("L2-721") else "check"
        r = readings(info, tape, model)
        panel[group][key] = dict(raw=r, individual=combine([r], model["beta"]))
        print(key, r["labels"], flush=True)
    pools = {
        key: combine([c["raw"] for c in group.values()], model["beta"])
        for key, group in panel.items()
    }
    return dict(
        manifests=[radius.PIN, validation.PIN],
        cut=CUT,
        calibration=model,
        initial=geometry(0.05),
        end=geometry(0.15),
        cases=panel,
        pools=pools,
    )


if __name__ == "__main__":
    result = run()
    (HERE / "wall.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    print(result["pools"])
