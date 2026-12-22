"""Freeze both predictions from the delivered records strictly before the new read."""

import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr

from .. import front, packet
from . import ordinary

HERE = Path(__file__).parent
TARGET = HERE / "response.json"
BOOK = HERE / "forecast.json"


def mean(info, initial_contrast, gains, edges, corners):
    field = front.field
    mesh = field.layout(info)
    links = field.pulses(front.ports.H[mesh.port], initial_contrast / np.sqrt(12))
    electric = np.zeros_like(links)
    for row in gains:
        _, force = field.loops_and_gradient(mesh, links)
        electric += row[:, None, None] * field.Y - field.H * force
        links = links @ field.drift(electric)
    loops, force = field.loops_and_gradient(mesh, links)
    adjusted = electric - field.H * force
    center = adjusted[:, :3, :3].trace(axis1=1, axis2=2).imag
    return np.r_[center[edges], loops[corners].ravel()]


def targets():
    return {
        k: r["remote"]
        for k, r in json.loads(TARGET.read_text())["cases"].items()
        if r.get("remote")
    }


def report():
    selected = targets()
    rows = {}
    for job, original, other in ordinary.load():
        name = ordinary.name(job)
        if name not in selected:
            continue
        r = selected[name]
        k = r["write"] - 1

        def predict(arm):
            i, t, _ = arm
            chart = {key: i[key] for key in ("faces", "partners", "level")}
            mesh = front.field.layout(chart)
            gains = front._gains(mesh, front._words(i)[:k], t["lab"][:k])
            return mean(chart, t["lo"][0] - t["hi"][0], gains, r["edges"], r["corners"])

        a, b = predict(original), predict(other)
        np.testing.assert_allclose(b - a, r["contrast"], atol=1e-8, rtol=0)
        norm = np.linalg.norm(b - a)
        rows[name] = dict(
            write=k + 1,
            home=r["site"],
            a=a.tolist(),
            b=b.tolist(),
            single=float(ndtr(norm / (2 * np.sqrt(3)))),
            paired=float(ndtr(norm / np.sqrt(6))),
        )
    if set(rows) != set(selected):
        raise ValueError("missing shot")
    return dict(
        source=packet.digest(TARGET),
        design=packet.digest(HERE / "FRESH.md"),
        cases=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
