"""Conditional fixed-volume area comparisons in 320 separate rest frames."""

import json
import numpy as np

from ...unison_loom import moment_map, relativity as kg
from ..dipole_clock import bulk
from . import power, history, examples

TAIL = 0.01 / (20 * 320 * 4)


def trace_map(info, inst, model):
    # No field samples enter the angular map or its gains.
    points = np.vstack(
        [np.eye(3), -np.eye(3), (np.ones((3, 3)) - np.eye(3)) / np.sqrt(2)]
    )
    basis = np.stack([bulk.trace(info, inst, model, n) for n in points])
    rotation = np.linalg.lstsq(
        np.stack([examples.chart(n) for n in points]), basis, rcond=None
    )[0]
    root = np.repeat(model["roots"][:2], [3, 5])
    phase = model["speed"] * root
    B = inst["k"][:8] * np.sqrt(phase / np.sin(phase))
    return rotation / B


def instruments(info, inst, model):
    to_field = trace_map(info, inst, model)
    root = np.repeat(model["roots"][:2], [3, 5])
    forms = []
    for n in moment_map.bearings(info):
        value = examples.chart(n) @ to_field
        acc = value * root**2
        # Exact derivative of the degree-two chart using a centred difference.
        derivative = (
            np.stack([examples.chart(n + e) - examples.chart(n - e) for e in np.eye(3)])
            / 2
        )
        gradient = (np.eye(3) - np.outer(n, n)) @ derivative @ to_field
        forms.append(
            (
                gradient.T @ gradient
                + model["beta"] ** 2 * np.outer(value, value)
                + np.outer(value, acc)
                + np.outer(acc, value)
            )
            / 6
        )
    return np.array(forms)


def components(forms):
    lam, axes = np.linalg.eigh(forms)
    np.testing.assert_allclose(lam, np.broadcast_to(lam[:1], lam.shape), atol=2.0e-12)
    np.testing.assert_allclose(lam[:, 1:5], 0.0, atol=2.0e-12)
    np.testing.assert_allclose(lam[:, 5], lam[:, 6], atol=2.0e-12)
    if lam[0, 0] >= 0 or lam[0, 5] <= 0 or lam[0, 7] <= lam[0, 6]:
        raise ArithmeticError("different spectrum")
    return lam[0, [0, 5, 7]], axes[:, :, [0, 5, 6, 7]]


def evaluate(lam, axes, samples):
    projected = np.einsum("ti,nij->ntj", samples, axes, optimize=True)
    all_squares = np.sum(projected**2, axis=1) / 1.5
    # Combine both orthogonal gradients, so choice of tangent axes has no effect.
    scores = all_squares[:, [0, 1, 3]]
    scores[:, 1] += all_squares[:, 2]
    count = len(samples)
    lower = []
    for i, deg in enumerate([1, 2, 1]):
        df = np.full(len(axes), deg * count)
        bound = history.endpoint(scores[:, i], df, TAIL, lam[i] < 0)
        lower.append(bound)
    return 1.5 * (np.stack(lower, axis=1) @ lam) / count, scores


def averaged(bands, model):
    return sum(
        ((ell * (ell + 1) + model["beta"] ** 2) / 6 + model["roots"][ell - 1] ** 2 / 3)
        * bands[str(ell)]["power"][0]
        for ell in (1, 2)
    )


def run():
    stored = json.loads((power.HERE / "power.json").read_bytes())
    station = json.loads((power.HERE / "stations.json").read_bytes())
    w = np.array(station["quadrature"]["weights"])
    result = dict(pins=power.PINS, tail=TAIL, panels={})
    chart = None
    for name in power.PINS:
        rows = {}
        data = stored["panels"][name]
        for key, info, tape, *_ in power.receipts(name):
            if chart is None:
                chart = info["faces"]
            if info["faces"] != chart:
                raise ValueError("chart changed")
            inst = kg.instrument(info)
            model = power.calibration(inst)["model"]
            forms = instruments(info, inst, model)
            lam, axes = components(forms)
            T = tape["close"][:-1] / 2 + (tape["lo"][1:] + tape["hi"][1:]) / 4
            limit, scores = evaluate(lam, axes, T @ inst["P"][:, :8])
            bands = data["cases"][key]["bands"]
            # Independently contract the 320 different quadratic forms.
            avg = np.einsum("n,nij->ij", w, forms)
            for ell in (1, 2):
                b = kg.band(ell)
                c = stored["calibration"]["mean_square"][ell - 1]
                gain = c * (
                    (ell * (ell + 1) + model["beta"] ** 2) / 6
                    + model["roots"][ell - 1] ** 2 / 3
                )
                np.testing.assert_allclose(avg[b], gain * np.eye(8)[b], atol=1.0e-11)
            row = rows[key] = dict(
                positive=int((limit > 0).sum()),
                station_lower=limit.tolist(),
                mean_lower=averaged(bands, model),
                eigenvalues=lam.tolist(),
                scores=scores.tolist(),
            )
            print(
                key,
                row["positive"],
                round(limit.min(), 4),
                round(row["mean_lower"], 5),
                flush=True,
            )
        result["panels"][name] = dict(
            cases=rows, mean_lower=averaged(data["pool"], model)
        )
    return result


if __name__ == "__main__":
    report = run()
    (power.HERE / "areas.json").write_text(
        json.dumps(report, indent=1, allow_nan=False) + "\n"
    )
