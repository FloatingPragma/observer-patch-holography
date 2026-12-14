"""Can one recorded history scalar supply the common volume adjustment?"""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import (
    boundary_signals as pulse,
    cost_history,
    local_variations,
    volume_direction,
)

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
ERR = F(".0000042")


def mixed():
    states, gates = local_variations.src.inputs()
    a, b = gates
    ref = states["reference"]

    def trial(count):
        post, _ = local_variations.prepare(ref, a, b, count)
        return local_variations.mix(post, b @ a)

    return trial(1), trial(2)


def short(panel, index):
    bank = panel["differences"]
    u, h, y = [
        F(v, panel["unit"])
        for v in (
            bank["weak"][index],
            bank["second"][index],
            bank["plus"][index] - bank["minus"][index],
        )
    ]
    x = h - F(3, 20) * u
    assert x > ERR * F(23, 20) and y < -ERR
    return dict(X=str(x), Y=str(y))


def check_gap(x, z):
    """Separate Z from the interval between 6.7 X and 9.5 X, allowing raw error."""
    dx = ERR * F(23, 20)
    dz = ERR * F(329, 200)
    ends = [s * (x + d) for s in (F("6.7"), F("9.5")) for d in (-dx, dx)]
    gap = max(z - dz - max(ends), min(ends) - z - dz)
    assert gap > 0
    return gap


def read():
    check = volume_direction.read()
    paths = [pulse.OUT, cost_history.OUT, cost_history.ns.OUT, local_variations.OUT]
    panel, bank, nested, _ = (json.loads(f.read_bytes()) for f in paths)
    pins = {p.name: sha256(p.read_bytes()).hexdigest() for p in paths}
    assert bank["source"] == pins[paths[2].name]
    assert check["inputs"].items() <= pins.items()
    assert F(check["X_over_Y_above"]) > 1
    low, high = map(F, check["Z_over_X_bounds"])
    assert F("6.7") < low < high < F("9.5")
    # Exact signed formula at 481 from the joint sign columns.
    coeff = [-2, 0, -3, 6, -10, 0, 16, 0, 0, 0]
    contrast = cost_history.selected(cost_history.ns.direction(2))
    assert np.dot(coeff, contrast) == 0
    assert panel["scale"] == UNIT
    a, b = [pulse.packed(pulse.responses(x, True)) for x in mixed()]
    rows = []
    for i in range(1, 12):

        def rate(k, i=i):
            return panel["readings"][k]["signed_even"][i]

        base = rate("reference")
        u = F(rate("weak") - base, UNIT)
        h = F(rate("second_harmonic") - base, 100 * UNIT)
        y = F(rate("price_plus") - rate("price_minus"), UNIT)
        x = h - F(3, 20) * u
        z = F(a[i] - base, UNIT) - F(129, 200) * F(b[i] - base, UNIT)
        gap = check_gap(x, z)
        rows.append(
            dict(
                stop=2 * (i + 1),
                A=a[i],
                B=b[i],
                X=str(x),
                Y=str(y),
                Z=str(z),
                remaining_gap=str(gap),
            )
        )
    assert F(rows[7]["X"]) < -ERR * F(23, 20) and F(rows[7]["Y"]) > ERR
    return dict(
        inputs=pins,
        unit=UNIT,
        per_direction_error=str(ERR),
        inner_signed_3_Y=0,
        odd_then_odd=short(nested, 6),
        match_4=short(nested, 5),
        end_signals=rows,
        measured_volume=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
