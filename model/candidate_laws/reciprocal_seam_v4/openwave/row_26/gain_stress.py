"""Compare reciprocal signal gains to independently measured sign channels."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import stress_balance as sb
from . import three_gains as g

OUT = Path(__file__).with_suffix(".json")
UNIT = g.f.UNIT


def inspect(rho, layers):
    # No remote tags in the material measurement. At B read in reflected order.
    after = layers[0] @ rho @ layers[0].conj().T
    oba = np.array(
        [
            sb.r.channels(state)[:, -3:].sum(axis=1)
            for state in [rho, after[np.ix_(sb.MIRROR, sb.MIRROR)]]
        ]
    )
    local = oba[:, sb.PICK].copy()
    local[:, -1] = 0
    energy = local + 2 * oba[:, sb.CROSS]
    energy[:, 0] = 2 * local[:, 0]
    pressure = energy - 2 * local
    for x in [energy, pressure]:
        x[1] = x[1, ::-1]
    assert np.max(abs(energy[0] - energy[1])) < 1e-12
    # Separate copies for the three gains. Differentiate at unit gains.
    table = g.f.probes(rho, layers, ages=2)
    return dict(
        signs=oba,
        energy=energy.mean(axis=0),
        pressure=pressure.mean(axis=0),
        gains=6 * (table[:, :, 1] - table[:, :, 0]),
    )


def contrast(trial, base):
    values = {k: trial[k] - v for k, v in base.items()}
    forward, reverse = values["gains"]
    area = -sum(forward[:2])
    volume = -sum(reverse)
    sigma = 2 * volume / 3 - area
    e = values["energy"]
    rest = np.arange(1, 4) * (sb.r.TICKETS @ e)
    return dict(
        **values,
        area=area,
        volume=volume,
        shape=sigma,
        rest=rest,
        shell_means=2 * np.diff(rest) / [3, 5],
    )


def read():
    arms, layers = g.prepare()
    controls, _ = sb.trials()
    cases = {
        name: inspect(rho, layers)
        for name, rho in {**arms, "X": controls["X"], "Y": controls["Y"]}.items()
        if "/" not in name
    }
    ref = cases["reference"]
    psi, same = [contrast(cases[key], ref) for key in ("coherent", "same")]
    comparisons = {
        "fixed_tangent": {k: 12 * psi[k] + 4 * same[k] for k in psi},
        "psi": psi,
        "high": contrast(cases["high"], ref),
        "X_minus_high": contrast(cases["X"], cases["high"]),
        "Y_minus_high": contrast(cases["Y"], cases["high"]),
        "X_minus_Y": contrast(cases["X"], cases["Y"]),
    }
    return dict(
        chart=json.loads(g.OUT.read_bytes())["chart"],
        inputs={
            p.name: sha256(p.read_bytes()).hexdigest() for p in (g.OUT, sb.OUT, g.s.OUT)
        },
        unit=UNIT,
        comparisons={
            case: {k: g.PACK(v) for k, v in row.items()}
            for case, row in comparisons.items()
        },
        spatial_curvature=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
