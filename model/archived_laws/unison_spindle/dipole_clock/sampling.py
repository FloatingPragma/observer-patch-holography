"""Conditional surface and Neumann ball readings on the same Spindle deliveries."""

import json

import numpy as np
from scipy.optimize import brentq
from scipy.special import spherical_jn

from ...unison_loom import relativity as kg, quantum_surface as quantum
from .. import field_transfer as transfer
from ..causal_clock import placement
from . import flight, radius
from .read import HERE


def radial(ell):
    """First positive j'_ell zero for degrees 1, 2, 3."""
    if ell not in (1, 2, 3):
        raise ValueError("unbracketed degree")
    return brentq(
        lambda x: spherical_jn(ell, x, derivative=True), ell + 1, ell + 2, xtol=1e-14
    )


def check(phase, k):
    """Verify the full affine transformation and the initial quiet covariance."""
    h = kg.H
    a = np.sqrt(phase / np.sin(phase))
    shear = h * k * k / 2
    freq = phase / h
    T = np.array([[a, 0], [a * shear, 1 / a]])
    c, s = np.cos(phase), np.sin(phase)
    R = np.array([[c, s / freq], [-freq * s, c]])
    start = np.column_stack([np.linalg.inv(T), [0, a]])
    target = np.array([[1 - h * h * k * k, h, h], [-h * k * k, 1, 1]])
    covariance = T @ np.diag([3 / freq, 3 * freq]) @ T.T
    return max(
        abs(T @ R @ start - target).max(), abs(covariance - quantum.quiet(k)).max()
    )


def layouts():
    # Every ordering matters, even for the very same angular chart.
    from itertools import chain
    from ..causal_clock import records

    panel = {}
    faces = None
    for key, info, *_ in chain(radius.receipts(), records.receipts()):
        if faces is None:
            faces = info["faces"]
        if faces != info["faces"] or key in panel:
            raise ValueError("wrong comparison layout")
        mesh, _, _, _, U, *_ = flight.ledger(info)
        i, j = mesh.pair.T
        arc = 2 * np.arcsin(np.linalg.norm(U[i] - U[j], axis=1) / 2)[None, :]
        limit = placement.interval(mesh, arc)
        limit["synchronous"] = 1 - placement.schedule(
            mesh, arc, np.zeros(mesh.n), 1.0, 0.0
        )
        panel[key] = (mesh, arc, limit)
    return panel


def branches(inst, panel, synchronous=False):
    term = "synchronous" if synchronous else "minimum_speed"
    lower = max(limit[term] for mesh, arc, limit in panel.values())
    k = np.array([inst["k"][kg.band(d)].mean() for d in (1, 2)])
    theta = 2 * np.arcsin(kg.H * k / 2)
    data = dict(required=lower, calibration=k.tolist(), branches={})
    for name, L in [
        ("surface", np.array([2.0, 6.0, 12.0])),
        ("ball", np.array([radial(d) ** 2 for d in (1, 2, 3)])),
    ]:
        for n in range(10000):
            turns = 2 * np.pi * n
            a, b = theta + turns
            v2 = (b * b - a * a) / (L[1] - L[0])
            mass2 = a * a - v2 * L[0]
            v = np.sqrt(v2)
            ready = v > lower and mass2 >= 0
            if n == 0 or ready:
                row = data["branches"][f"{name}_{n}"] = dict(
                    turns=n, laplace=L.tolist(), speed=v, mass2=mass2
                )
                if mass2 >= 0:
                    phases = np.sqrt(mass2 + v2 * L)
                    residual = phases - turns
                    if not (residual.min() > 0 and residual.max() < np.pi):
                        raise ValueError("outside orientation-preserving band")
                    gains = 2 * np.sin(residual / 2) / kg.H
                    error = max(check(x, y) for x, y in zip(phases, gains, strict=True))
                    if max(error, max(abs(gains[:2] - k))) > 1.0e-9:
                        raise ArithmeticError("incorrect rotation")
                    row.update(gain=gains.tolist(), phase=phases.tolist(), error=error)
                if ready:
                    row["checks"] = {}
                    for key, (mesh, arc, limit) in panel.items():
                        off = (
                            np.zeros(mesh.n)
                            if synchronous
                            else np.array(limit["epochs"]) / v
                        )
                        delay = (1 - lower / v) / (2 * len(mesh.visits))
                        slack = placement.schedule(mesh, arc, off, 1 / v, delay)
                        if min(delay, slack) <= 0:
                            raise ArithmeticError("no slack")
                        row["checks"][key] = dict(delay=delay, slack=slack)
                    break
        else:
            raise ValueError("no acceptable winding")
    return data


def scores(inst, source, y, models):
    out = {}
    for degree in (1, 2, 3):
        b = kg.band(degree)
        args = {key: value[..., b] for key, value in source.items()}
        truth = kg.propagate(**args, k=inst["k"][b])
        gains = (
            {"low": inst["model"]["kg"][degree - 1]}
            if degree < 3
            else {key: m["gain"][2] for key, m in models.items() if "gain" in m}
        )
        for key, gain in gains.items():
            k = np.full_like(inst["k"][b], gain)
            guess = kg.propagate(**args, k=k)
            for suffix, action in [("", kg.ACTION), ("_classical", 0.0)]:
                test = kg.score(truth, y[:, b], guess, k, inst["alpha"][b], action)
                label = key + suffix
                out[label] = out.get(label, 0) + test
    return out


def summarize(rows):
    return {key: kg.summary(sum(r[key] for r in rows)) for key in rows[0]}


def run():
    data = dict(
        manifest=radius.PIN, action=kg.ACTION, step=kg.H, cut=0.01 / 8, cases={}
    )
    rows = []
    panel = layouts()
    data["arc"] = {k: item[2] for k, item in panel.items()}
    budget = 0.0
    for key, info, tape, *_ in radius.receipts():
        inst, source, errors = transfer.prepare(info, tape["lo"][0] - tape["hi"][0])
        if not rows:
            data["layout"] = branches(inst, panel)
            data["synchronous"] = branches(inst, panel, True)
            for row in ["layout", "synchronous"]:
                print(
                    row, data[row]["required"], list(data[row]["branches"]), flush=True
                )
        np.testing.assert_allclose(
            [inst["k"][kg.band(d)].mean() for d in (1, 2)],
            data["layout"]["calibration"],
            rtol=1.0e-11,
        )
        rows.append(
            scores(
                inst, source, transfer.projected(tape, inst), data["layout"]["branches"]
            )
        )
        count = info["passes"]
        budget += sum(
            quantum.norm2(quantum.budget(count, k, a), kg.ACTION)
            for k, a in zip(inst["k"][:8], inst["alpha"][:8], strict=True)
        )
        data["cases"][key] = dict(
            writes=count, numerical=errors, scores=summarize(rows[-1:])
        )
        print(key, count, flush=True)
    data["pool"] = summarize(rows)
    data["low_tv_covariance"] = np.sqrt(budget / 8)
    return data


if __name__ == "__main__":
    panel = run()
    (HERE / "sampling.json").write_text(
        json.dumps(panel, allow_nan=False, indent=2) + "\n"
    )
    print(panel["pool"])
