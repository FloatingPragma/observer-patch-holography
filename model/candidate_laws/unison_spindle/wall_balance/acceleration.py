"""Check acceleration ambiguity of the inferred area at every station on every run."""

import json
import numpy as np

from ...unison_loom import moment_map, relativity as kg
from .. import field_transfer as transfer
from ..dipole_clock import bulk
from . import areas, examples, power

FREQUENCIES = 2 ** np.arange(9)


def changes(speed):
    return (2 * np.pi * FREQUENCIES / speed) ** 2 / 60


def compare(info, tape, model):
    inst, src, _ = transfer.prepare(info, tape["lo"][0] - tape["hi"][0])
    args = {k: v[..., :8] for k, v in src.items()}
    prediction, B = bulk.evolve(model, **args)
    P = prediction[2:-1:3]
    X = args["x0"] + kg.H * np.cumsum(P, axis=0)
    speed = model["speed"]
    velocity = B * (kg.H * P / 2 - X) * kg.H / speed
    # Direct evaluation at the named stations, including kinetic energy.
    grid = (
        np.stack([examples.chart(n) for n in moment_map.bearings(info)])
        @ areas.trace_map(info, inst, model)
        * B
    )
    f2 = np.mean(((P / B) @ grid.T) ** 2, axis=0)
    kinetic = np.mean((velocity @ grid.T) ** 2, axis=0) / 2
    W = areas.instruments(info, inst, model)
    static = np.einsum("nij,ij->n", W, P.T @ P / len(P))
    energy = kinetic + static
    if np.min(f2) <= 0:
        raise ValueError("zero trace")
    cuts = energy / f2
    return dict(
        labels=len(P),
        mean_square=f2.tolist(),
        kinetic=kinetic.tolist(),
        energy=energy.tolist(),
        crossover=cuts.tolist(),
        negative=[int(np.sum(energy - a * f2 < 0)) for a in changes(speed)],
        positive=[int(np.sum(energy + a * f2 > 0)) for a in changes(speed)],
    )


def run():
    model = json.loads((power.HERE / "power.json").read_bytes())["calibration"]["model"]
    result = dict(
        pins=power.PINS,
        cycles=FREQUENCIES.tolist(),
        energy_shift_per_power=changes(model["speed"]).tolist(),
        cases={},
    )
    for group in power.PINS:
        for key, info, tape, *_ in power.receipts(group):
            r = result["cases"][key] = compare(info, tape, model)
            print(
                key, min(r["crossover"]), max(r["crossover"]), r["negative"], flush=True
            )
    return result


if __name__ == "__main__":
    (power.HERE / "acceleration.json").write_text(
        json.dumps(run(), indent=1, allow_nan=False) + "\n"
    )
