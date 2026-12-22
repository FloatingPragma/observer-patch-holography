"""Fresh shots on the same three gateways, with a choice to read the link on reuse."""

import numpy as np

from ..sector import Law
from .coincidence import Readings
from .ordered import Visit, align, amplitudes, counts
from .panel import PENTAGON, STAR, Panel
from .return_map import calibrate, distinguish, response
from .route_clock import Reference, predict


def journey(block, law=Law(), *, pulses=(0.68, 0.56, 0.70, 0.44, 0.63), error=1e-5,
            reference_law=None):
    """Train on 16 and 0. Withhold the readings at 12 on the face."""
    data, _ = coincidences(block, reference_law or law)
    local = Reference(data.empty_once, data.empty_twice, data.first)
    panel = Panel(PENTAGON, block, law)
    ends = ((0, 16), (0, 4), (16, 12), (4, 8), (8, 12))
    visits = [Visit(x, y, s) for (x, y), s in zip(ends, pulses, strict=True)]
    links, empty = [], []
    for v in visits:
        x, y = (PENTAGON.homes.index(home) for home in (v.left, v.right))
        together = (panel.z[:, x] == 0) & (panel.z[:, y] == 0)
        columns = amplitudes(panel, [v], v.left, 0)
        links.append((v.left, v.right, float(np.sum(abs(columns[together, 1])**2))))
        z = (panel.z[:, x] + panel.z[:, y]) / 2
        empty.append(float(-z @ (abs(columns[:, 0])**2)))
    expected = predict(local, links, 0, 12, error)
    observed = counts(panel, visits, 0, 12, (0.0,))
    return {"reference": local, "links": links, "empty": empty, "prediction": expected,
            "withheld": float(observed[0, 0])}


def long_visit(extra=1, *, error=1e-5, limit=8):
    """Interrogate the same five reproducible visits with both port blocks."""
    pulses = (0.68, 0.56, 0.70 + extra * np.pi, 0.44, 0.63)
    reports = {b: journey(b, pulses=pulses, error=error) for b in ("colour", "weak")}
    for own, other in (("weak", "colour"), ("colour", "weak")):
        row, partner = reports[own], reports[other]
        # Preserve the prediction under the short-visit assumption as a control.
        row["short_assumption"] = row.pop("prediction")
        row["joint"] = predict(
            row["reference"], row["links"], 0, 12, error,
            empty_means=row["empty"], limit=limit,
            other_clock=(partner["reference"], partner["empty"]),
        )
    return reports


def coincidences(block, law=Law(), *, pulse=0.22, record=False, pad=True):
    """The first five readings train the second reader. Withhold the sixth."""
    panel = Panel(STAR, block, law)
    xy = (Visit(16, 0, pulse),)
    thirds = (Visit(0, 3, pulse), Visit(0, 4, pulse))
    x, y = (STAR.homes.index(home) for home in (16, 0))
    mean = -(panel.z[:, x] + panel.z[:, y]) / 2
    pair = (panel.z[:, x] == 0) & (panel.z[:, y] == 0)
    clock, reports = [], []
    for sequence in (xy, 2 * xy, xy + thirds[:1] + xy, xy + thirds + xy):
        word = tuple(align(STAR.homes, sequence)) if pad else sequence
        columns = amplitudes(panel, word, 16, 0, record=record)
        probabilities = (abs(columns)**2).reshape(panel.size, -1, 2).sum(axis=1)
        if np.max(abs(probabilities.sum(axis=0) - 1)) > 1e-10:
            raise ArithmeticError("Loss of probability")
        if len(sequence) <= 2:
            clock.append(float(mean @ probabilities[:, 0]))
        reports.append(float(pair @ probabilities[:, 1]))
        if len(sequence) == 2:
            reports.append(float(panel.z[:, y] @ probabilities[:, 1]))
    return Readings(*clock, *reports[:4]), reports[4]


def records(block, law=Law(), *, pulse=0.22, spacing=0.21, record=False):
    """16 launches, 0 receives, 3 and 4 provide unused links on separate trials."""
    panel = Panel(STAR, block, law)
    contact = (Visit(16, 0, pulse),)
    settings = (0, spacing, 2 * spacing)
    data = {"zero": counts(panel, (), 16, 16, settings)}
    for label, sequence in (
        ("once", contact), ("twice", 2 * contact),
        ("one_side", contact + (Visit(0, 3, pulse),) + contact),
        ("both_sides", contact + (Visit(0, 3, pulse), Visit(0, 4, pulse)) + contact),
        ("seven", 7 * contact),
    ):
        if record and label == "seven":
            continue
        word = tuple(align(STAR.homes, sequence))
        data[label] = counts(panel, word, 16, 0, settings, record=record)
        # Withhold the probability of one occupation at 0 for a full launch.
        columns = amplitudes(panel, word, 16, 0, record=record)
        singles = panel.z[:, STAR.homes.index(0)] == 0
        data[label + "_single"] = float(np.sum(abs(columns[singles, 1::2])**2))
    return data


def evaluate(data, error=0.0):
    zero = data["zero"]
    cal = calibrate(zero, data["once"], data["twice"], error)
    side = response(zero, data["one_side"], error)
    costs = distinguish(cal, side)
    return {
        "one_visit": cal,
        "cost_per_radian": cal.cost,
        "split_costs": costs,
        "both_sides_read": response(zero, data["both_sides"], error).amplitude,
        "seven_single_prediction": cal.predict(7).singles(),
        "seven_single_read": data["seven_single"],
    }
