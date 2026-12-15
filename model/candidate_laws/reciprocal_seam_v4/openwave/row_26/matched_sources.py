"""Can two end groups see equal, reversed or independently vanishing sources?"""

import json
from pathlib import Path

import sympy as sp

from . import price_noise as price

n = price.n
OUT = Path(__file__).with_suffix(".json")
TARGETS = {"both": (1, 1), "opposite": (1, -1), "GHI_only": (1, 0), "BFA_only": (0, 1)}


def cycle_slopes(k):
    """Exact trace of the whole cycle, including its imaginary component."""
    unit = n.EYE.astype(object)
    a, b = (42 * x - x.trace() * unit for x in (v[2 * k - 1] for v in n.powers()))
    den = 42**2 * n.DEN
    visits = []
    for layer in ((), *price.LAYERS):
        for edge in layer:
            s = n.swap(edge)
            a, b = a + s @ a @ s + b @ s - s @ b, b + s @ b @ s + s @ a - a @ s
            den *= 2
        real = []
        for x, y, z in n.REGIONS:
            cycle = n.swap(x + y) @ n.swap(y + z)
            u, v = n.read((a, b), cycle)
            assert v == 0
            real.append(sp.Rational(u, den))
        visits.append(real)
    assert all(x == visits[0] for x in visits)
    return sp.Matrix(visits[0])


def report():
    # price.matrices() rechecks all 36 same-stop swap means on each direction.
    rates = price.matrices()[1][1:, [0, 2]]
    assert rates.det() and rates * -2 == sp.Matrix.hstack(
        cycle_slopes(1), cycle_slopes(3)
    )
    arms = {}
    for name, target in TARGETS.items():
        drive = rates.inv() * sp.Matrix(target)
        drive /= sum(map(abs, drive))
        switch = rates * drive
        # The high and low endpoints are +/- 1/16 on the same line.
        delta = switch / 8
        arms[name] = dict(
            Y1_Y3=list(drive),
            switch_slopes=list(switch),
            high_minus_low=dict(
                switch=list(delta),
                all_equal=list(-delta / 5),
                remote_flip_pass=list(-3 * delta / 10),
            ),
        )
    return dict(
        release=n.reg.RELEASE,
        manifest_sha256=n.reg.DIGEST,
        triple_order=n.REGIONS,
        columns=[1, 3],
        max_abs_dial="1/16",
        switch_matrix=rates.tolist(),
        determinant=rates.det(),
        trials=arms,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), default=str, indent=2) + "\n")
