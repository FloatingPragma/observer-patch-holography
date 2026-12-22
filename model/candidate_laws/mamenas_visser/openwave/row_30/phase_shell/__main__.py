"""Infer the finite kinetic coefficient while allowing every common rest intercept."""

import hashlib
from itertools import product
import json
import math
from pathlib import Path

from ...clock_readout import angle_read, run_cli
from ..__main__ import COMPARISONS, absolute, cosine_bands

SOURCE = Path(__file__).resolve().parents[1] / "results.json"
PAD = 1e-11


def squared_phase(band, *, sine=True):
    """Bounds on a squared phase for the measured principal branch."""
    low, high = absolute(band)
    if high >= math.pi / 2:
        raise ValueError("squared-phase band is outside the monotone branch")
    if sine:
        low, high = math.sin(low), math.sin(high)
    return max(0.0, low * low - PAD), high * high + PAD


def temporal_phase(row):
    bands = cosine_bands({int(n): bank for n, bank in row["time_banks"].items()})
    if len(bands) != 1:
        raise ValueError("held temporal data do not resolve a unique band")
    return bands[0]


def slope_enclosure(boxes):
    """Project the count boxes onto all nonnegative slopes with a free common intercept.

    For slope s, the intercepts for box i range from y_i.low-s*x_i.high
    to y_i.high-s*x_i.low. Their intersection is nonempty exactly when every
    lower end is at most every upper end, including boxes at equal winding.
    """
    low, high = 0.0, math.inf
    for (xi, yi), (xj, yj) in product(boxes, repeat=2):
        dx, dy = xi[1] - xj[0], yi[0] - yj[1]
        if dx > 0:
            low = max(low, dy / dx - PAD)
        elif dx < 0:
            high = min(high, dy / dx + PAD)
        elif dy > 0:
            return None
    return (low, high) if 0 <= low <= high < math.inf else None


def overlaps(a, b):
    return a is not None and max(a[0], b[0]) <= min(a[1], b[1])


def run():
    """Reduce the two law-local raw phase tapes to independently calibrated slope bounds."""
    contents = SOURCE.read_bytes()
    source = json.loads(contents)
    rows = []
    for lab in source["labs"]:
        for ring in lab["rings"]:
            windings = ring["windings"]
            g = temporal_phase(windings["0"]["guide"])
            coefficient = [math.cos(2 * g[1]) - PAD, math.cos(2 * g[0]) + PAD]
            sets = {}
            for medium in ("guide", "onsite"):
                sine_boxes, plain_boxes = [], []
                bands = {}
                for winding, record in windings.items():
                    if winding == "0":  # Independent standing calibration stays outside the fit.
                        continue
                    spatial = angle_read(record["space"]["banks"], COMPARISONS)
                    energy = temporal_phase(record[medium])
                    sine_boxes.append((squared_phase(spatial), squared_phase(energy)))
                    plain_boxes.append(
                        (squared_phase(spatial, sine=False), squared_phase(energy, sine=False))
                    )
                    bands[winding] = {"q": spatial, "E": energy}
                sine_slopes = slope_enclosure(sine_boxes)
                plain_slopes = slope_enclosure(plain_boxes)
                if sine_slopes is None or (medium == "guide") != overlaps(sine_slopes, coefficient):
                    raise ArithmeticError(
                        "standing and independently held moving coefficient do not discriminate"
                    )
                if medium == "onsite" and not overlaps(sine_slopes, (0, 0)):
                    raise ArithmeticError("flat native temporal response inconsistent with counts")
                sets[medium] = {
                    "held_q_E_99": bands,
                    "sine_squared_slope_99": sine_slopes,
                    "ordinary_squared_slope_99": plain_slopes,
                }
            rows.append(
                {
                    "lab": lab["seed"],
                    "sites": ring["sites"],
                    "standing_phase_g_99": g,
                    "standing_cos_2g_99": coefficient,
                    **sets,
                }
            )
    return {
        "schema": "mv.openwave.30.phase_shell.v1",
        "source_sha256": hashlib.sha256(contents).hexdigest(),
        "held_windings_per_arm": 5,
        "summary": rows,
    }


if __name__ == "__main__":
    run_cli(__file__, run)
