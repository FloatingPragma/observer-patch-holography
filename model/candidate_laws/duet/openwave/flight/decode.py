"""Recover orientation at one home. Predict held records with the price perturbation."""

import json
from pathlib import Path
import sys

import numpy as np

from ...receipts import same
from . import funded, race

OUT = Path(__file__).with_suffix(".json")


def infer(inputs, reference):
    """No terminal tags or turn matrices in this decoder."""
    midpoint = (reference["upper3"] + reference["upper4"]) / 2
    response = np.column_stack(
        [reference[k] - midpoint for k in ("upper3", "plus", "left")]
    )
    return np.linalg.solve(response, inputs - midpoint), response


def collect(preparation, data):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    events = data["probabilities"]
    tick = events["tick"]["None"]
    eventual = events["winner"]["8"]
    question = events["first"]["4"]
    q = {k: np.array(row) for k, row in preparation["tag4"].items()}
    q["mixed"] = (q["upper3"] + q["upper4"]) / 2

    def record(kind, p):
        return p * kind["upper"] + (1 - p) * kind["tag03"]

    panel = {k: record(tick, p) for k, p in q.items()}
    reference = {k: panel[k][:3] for k in ("upper3", "upper4", "plus", "left")}
    results = {}
    for name in ("minus", "right", "oblique", "tilted", "mixed"):
        inputs = panel[name][:3]
        v, axes = infer(inputs, reference)
        if name == "mixed":
            vector = [0, 0, 0]
        else:
            a, b = funded.HANDS[name][3:]
            vector = [
                abs(a) ** 2 - abs(b) ** 2,
                2 * (a.conjugate() * b).real,
                2 * (a.conjugate() * b).imag,
            ]
        np.testing.assert_allclose(v, vector, atol=2e-11, rtol=0)
        held = {}
        for label, kind in (
            ("tick", tick),
            ("first_with_4", question),
            ("winner_with_8", eventual),
        ):
            # Independent calibrations at the test instrument on the held panel.
            ref = {k: record(kind, q[k][3]) for k in reference}
            center = (ref["upper3"] + ref["upper4"]) / 2
            row = np.array([ref[k] - center for k in ("upper3", "plus", "left")])
            forecast = center + row @ v
            observed = record(kind, q[name][3])
            assert abs(forecast - observed) < 2e-13
            held[label] = dict(
                prediction=float(forecast),
                calculation=float(observed),
                amplification=float(abs(row @ np.linalg.inv(axes)).sum()),
            )
        results[name] = dict(inputs=inputs.tolist(), vector=v.tolist(), held=held)
    singular = np.linalg.svd(axes, compute_uv=False)
    assert singular[-1] > 0.000270
    # A second phase reference at the same populations changes the rates.
    contrast = panel["plus"] - panel["minus"]
    assert max(abs(contrast)) > 0.0004
    return dict(
        reference={k: v.tolist() for k, v in reference.items()},
        singular=singular.tolist(),
        plus_minus=contrast.tolist(),
        results=results,
    )


def verify(preparation=None, data=None):
    result = collect(
        funded.verify() if preparation is None else preparation,
        race.verify() if data is None else data,
    )
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Decoded polarization changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(
            json.dumps(collect(funded.verify(), race.verify()), indent=2) + "\n"
        )
    else:
        print(json.dumps(verify(), indent=2))
