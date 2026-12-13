"""Read both waiting phases from the charged return probabilities at a single owner."""

import cmath
from math import cos, hypot, sin, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector, PHASE_DENOMINATOR
from ...source import check_chart
from ..common_source.price import calibrate
from ..free_records.box import cli
from ..repair_geometry.probe import SETTINGS, costs

EDGES = ((16, 12), (0, 16))
OWNERS = (16, 12, 0)
COUNTS = (3, 4, 5, 8, 16, 37)
ERROR = 0.0001


def records(fields, advance=(True, True)):
    # Full six-word release. In controls remove only the indicated idle term.
    s = Sector(EDGES, {0: 0, 16: 5, 12: 4}, fields)
    assert s.layers == ((0,), (1,))
    other = s.words.index(tuple({0: 4, 16: 5, 12: 0}[i] for i in s.owners))
    v = np.column_stack([s.launch()] * 2)
    v[other] = (1, -1)
    v /= sqrt(2)
    where = np.array([[w[s.owners.index(i)] == 5 for w in s.words] for i in OWNERS])
    gates = []
    for j in range(2):
        h = s._generator((j,))
        if not advance[1 - j]:
            h = h - np.diag(np.array(s.fluxes)[:, 1 - j] ** 2 / PHASE_DENOMINATOR)
        gates.append(expm(-1j * h))
    out = []
    for k in range(max(COUNTS)):
        v = gates[k % 2] @ v
        if k + 1 in COUNTS:
            out.append((where @ abs(v) ** 2).T)
    return np.array(out)


def active(g, gap):
    d = gap / 2
    w = hypot(g, d)
    f = cmath.exp(-1j * (g + d))
    return (
        f * (cos(w) + 1j * d * sin(w) / w),
        f * 1j * g * sin(w) / w,
        f * (cos(w) - 1j * d * sin(w) / w),
    )


def infer(g, gap, centre, error=ERROR):
    """centre[n,p] is a probability at 16. Only counts 3,4 enter."""
    a, b, _ = active(g, gap)
    rotor = b * b * np.array([1, cmath.exp(-2j * g)])

    def invert(offset, data, radius):
        z = np.conj(offset) * rotor
        m = 2 * np.column_stack((z.real, -z.imag))
        low = float(np.linalg.svd(m, compute_uv=False)[-1])
        assert low > 0.15
        rhs = data - abs(offset) ** 2 - abs(rotor) ** 2
        v = complex(*np.linalg.solve(m, rhs))
        return v, low, sqrt(2) * radius / low

    x, s, ex = invert(a**3, centre[0], error)
    # Predict the two fourth-count intensities divided by |a|^2. A perturbation
    # to x changes the offset by at most |b|^2 ex, at either parity.
    scale = abs(a) ** 2
    r = abs(b) ** 2 * ex
    ey_input = error / scale + r * (2 * (abs(a) ** 3 + 2 * abs(b) ** 2) + r)
    y, t, ey = invert(a**3 + rotor * x, centre[1] / scale, ey_input)
    return (x, y), [s, t], [ex, ey]


def forecast(g, gap, phases):
    a, b, d = active(g, gap)
    v = np.array([[1, 0, 0], [1, 0, 0]], complex)
    eta = np.array([1, cmath.exp(-2j * g)])
    out = []
    for k in range(max(COUNTS)):
        j = k % 2
        v[:, [0, 1 + j]] = v[:, [0, 1 + j]] @ np.array([[a, b], [b, d]])
        v[:, 2 - j] *= phases[1 - j] * eta
        if k + 1 in COUNTS:
            out.append(abs(v) ** 2)
    return np.array(out)


def read(mounted=False):
    c = check_chart(mounted)
    meter = calibrate()
    g = meter["g"]
    trials = {}
    for name, (_, pair, fields) in SETTINGS.items():
        gap, other = costs(pair, fields, meter["unit"])
        assert gap == other
        cases = {}
        for run, advance in (
            ("registered", (True, True)),
            ("omit_left", (True, False)),
            ("omit_right", (False, True)),
            ("omit_both", (False, False)),
        ):
            seen = records(fields, advance)
            phases, singular, errors = infer(g, gap, seen[:2, :, 0])
            expected = [cmath.exp(-1j * gap * x) for x in advance]
            np.testing.assert_allclose(phases, expected, atol=1e-13, rtol=0)
            pred = forecast(g, gap, phases)
            np.testing.assert_allclose(pred, seen, atol=2e-12, rtol=0)
            cases[run] = dict(
                centre_at_three_four=seen[:2, :, 0].tolist(),
                inferred_idle_angles=[-cmath.phase(z) for z in phases],
                smallest_singular_values=singular,
                phasor_error_bounds=errors,
                held_max_abs_error=float(abs(pred[2:] - seen[2:]).max()),
            )
            if run == "registered":
                cases[run]["held_reports"] = seen[2:].tolist()
        trials[name] = dict(fields=list(fields), active_gap=gap, cases=cases)
    return dict(
        level1=c,
        active_meter=meter,
        owners=list(OWNERS),
        arms=["even", "odd"],
        held_counts=list(COUNTS[2:]),
        probability_tolerance=ERROR,
        trials=trials,
    )


if __name__ == "__main__":
    cli(read, __file__)
