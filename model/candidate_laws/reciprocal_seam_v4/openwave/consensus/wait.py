"""Compare coherent cycle signs at two launches, then remove the control."""

from math import atan, hypot, pi, tan

import numpy as np
from scipy.optimize import brentq
from scipy.linalg import expm

from ...dynamics import RATE, Sector
from ...research.free_records.box import cli
from ...source import check_chart


def trial(edges, label, rest=0.0, active=0.0, control=0.0, field_idle=False):
    # rest applies equally on waits. active is a diagnostic variation on
    # contacts involving the single. Both are zero in the registered run.
    s = Sector(edges, {0: label, 16: 0, 12: 0}, (0, 0))
    assert s.layers == ((0,), (1,))
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    signs = []
    recovered = []
    for owner in (0, 16):
        index = next(i for i, w in enumerate(s.words) if w[s.owners.index(owner)])
        launch = np.eye(3)[index]
        free, idle = launch.copy(), launch.copy()
        for count in range(1, 5):
            edge = (count - 1) % 2
            on_pair = s.swaps[edge] != np.arange(3)
            phase = np.exp(-1j * (rest + active * on_pair))
            # Number on the active pair commutes with that visit.
            free = phase * (gates[edge] @ free)
            idle = idle * np.exp(-1j * (rest + field_idle * s.electric))
            if count == 2:
                overlap = np.vdot(idle, free) * np.exp(1j * control)
                x, y = (1 + overlap.real) / 2, (1 + overlap.imag) / 2
                signs.append([float(x), float(y)])
                recovered.append(complex(2 * x - 1, 2 * y - 1))
            if count == 4 and owner == 0:
                held = float(abs(free[index]) ** 2)
                if not active:
                    assert abs(held - abs(s.evolve(4)[0]) ** 2) < 1e-14
    ratio = recovered[1] / recovered[0]
    stay = abs(recovered[0]) ** 2
    prediction = abs(stay - (1 - stay) * ratio) ** 2
    return dict(
        plus_probabilities=signs,
        ratio=[ratio.real, ratio.imag],
        ratio_angle=float(np.angle(ratio)),
        predicted_return=prediction,
        actual_return=held,
    )


def lag(d):
    w = hypot(RATE, d / 2)
    return 1.5 * d + atan(d * tan(w) / (2 * w))


def read(mounted=False):
    chart = check_chart(mounted)
    edges = tuple(tuple(r["edge"]) for r in chart["contacts"])
    assert edges == ((16, 12), (0, 16))
    upper, lower = [trial(edges, label) for label in (4, 5)]
    shift = upper["ratio_angle"] - lower["ratio_angle"]
    d = brentq(lambda x: lag(x) - shift, 0, 0.2)
    return dict(
        source=chart,
        counts=[2, 4],
        launches=[0, 16],
        upper=upper,
        lower=lower,
        electric_phase_per_count=d,
        chi=d / 9,
        rest_1=trial(edges, 4, rest=1),
        active_pi_over_2=trial(edges, 4, active=pi / 2),
        lower_field_idle=trial(edges, 5, field_idle=True),
    )


if __name__ == "__main__":
    cli(read, __file__)
