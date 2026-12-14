"""Calibrate a weighted exterior bound on two stationary releases and a blind mix."""

from hashlib import sha256
import json
from math import log, pi, sqrt
from pathlib import Path
import numpy as np

from . import shell_signs as s


OUT = Path(__file__).with_suffix(".json")
UNIT = s.UNIT
t = s.t


def observe():
    ref, _, layers, _ = t.j.prepare()
    psi, erased = s.st.launch()
    trials = dict(
        uniform=s.mono("00000"),
        ref=ref,
        psi=psi,
        blind=(ref + psi) / 2,
        erased=erased,
        shifted=s.mono("01111"),
    )
    meters = t.c.effects(), t.pulses(), t.survey.meter()
    base = t.reports(ref, layers, meters)[0]
    uniform = t.reports(trials["uniform"], layers, meters)[0]
    readings = {}
    for name, rho in trials.items():
        # Nine tag settings. Infer the total without a regional response.
        table = t.sb.r.f.probes(rho, layers, ages=3)
        q, pooled = t.sb.r.f.decode(table)
        assert abs(q.sum() - pooled) < 1e-11
        # Independently combine the local terminal entropy slopes.
        local = t.reports(rho, layers, meters)[0]
        change = t.combine(local, base) - t.combine(uniform, base)
        d = 4 * np.arange(1, 4) * (t.sb.tickets(0) @ change) / log(2)
        readings[name] = dict(
            blank_tag=s.pack(table),
            total=s.pack(pooled),
            local_slope=s.pack(change),
            moments=s.pack(d),
            outer_mean=s.pack(2 * (d[2] - d[1]) / 5),
        )
    return readings


def optics(a=9 / 4, c=3, epsilon=0.001, total_error=0.001):
    """Error budget in normalized moment and mass units before metric errors."""
    b = a / 2
    slack = 2 * epsilon + 2.5 * total_error
    mass_error = 4 * slack * max(1, (9 - a * a) / (a * a - 4)) / 5
    pressure_error = 4 * slack / (a * (a * a - 4))
    clock = 1 / a - 1 / c
    bend = 2 / b * (sqrt(1 - (b / c) ** 2) - sqrt(1 - (b / a) ** 2))
    return dict(
        stations=[a, c],
        launch_sine=0.5,
        errors=[epsilon, total_error],
        normalized=s.pack(
            np.array(
                [
                    slack,
                    mass_error,
                    pressure_error,
                    16 * clock,
                    16 * bend,
                    clock * mass_error + pressure_error,
                    bend * mass_error + pressure_error / sqrt(3),
                ]
            )
        ),
        order=[
            "slack",
            "mass_error",
            "integrated_pressure_error",
            "clock",
            "bend",
            "clock_error",
            "bend_error",
        ],
    )


def read():
    return dict(
        chart=json.loads(t.j.OUT.read_bytes())["chart"],
        reference_sha256=sha256(t.j.WITNESS.read_bytes()).hexdigest(),
        unit=UNIT,
        calibration_z_times_action=s.pack(log(2) / (400 * pi)),
        trials=observe(),
        propagation=optics(),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
