"""Independent checks of a first-arrival null and the second-visit interference."""

from math import log

import numpy as np
from mpmath.ctx_iv import MPIntervalContext

from . import stress as s

iv = MPIntervalContext()
iv.dps = 35
g = iv.pi / 4


def paths(extra, sign):
    """Four possible positions at the intervening list boundary. Energies in twelfths."""
    w = iv.sqrt(g**2 + 1 / iv.mpf(576))
    h = (g * iv.sin(w) / w) ** 2

    def stay(x, y):
        d = iv.mpf(y - x) / 24
        return iv.exp(-1j * (g + iv.mpf(x + y) / 24)) * (
            iv.cos(w) + 1j * d * iv.sin(w) / w
        )

    a = stay(0, 1) ** 3
    b = stay(1, 0) ** 2 * iv.exp(-0.25j) * stay(1, 2) ** extra
    c = stay(0, 1) * stay(0, sign)
    d = stay(sign, 0) * iv.exp(-1j * iv.mpf((4 + extra) * sign) / 12)
    return [
        h**3,
        h**3 * abs(a + b + c + d) ** 2,
        h**3 * sum(abs(z) ** 2 for z in (a, b, c, d)),
    ]


def leaf_rate(probe):
    """Independent interval evolution of the late control, including idle phases."""
    energy = [iv.mpf(sum(v * v for v in f)) / 108 for f in probe.fluxes]
    steps = []
    for layer in probe.layers:
        terms = []
        for i, a in enumerate(energy):
            j = next((t[i] for t in probe.swaps[list(layer)] if t[i] != i), i)
            d = (energy[j] - a) / 2
            w = iv.sqrt(g**2 + d**2)
            phase = iv.exp(-1j * (a + d + g))
            terms.append(
                (
                    j,
                    phase * (iv.cos(w) + 1j * d * iv.sin(w) / w),
                    phase * 1j * g * iv.sin(w) / w,
                )
            )
        steps.append(terms)
    v = [1] + [0] * (len(energy) - 1)
    for step in steps * 14:
        v = [stay * v[i] + hop * v[j] for i, (j, stay, hop) in enumerate(step)]
    return abs(v[0]) ** 2


def test_selected_launch_and_matched_work():
    reg = s.panel()
    cells = s.selected(reg[2], reg[1])
    assert [(-f[11], -f[15]) for f in cells] == [(0, 0), (0, 4), (3, 0), (3, 4)]
    guards = [(1, 2, 2), (2, 1, 2), (2, 2, 1)]
    assert [sorted(gs) for gs in cells.values()] == [guards + [(2, 2, 2)]] * 2 + [
        guards
    ] * 2
    r = [leaf_rate(s.probe(reg, f, s.LEAF)) for f in cells]
    assert -0.142 < r[0] - r[1] - r[2] + r[3] < -0.141
    out = s.report()
    x = np.array(out["direction"])
    assert abs(sum(v * y for v, y in zip(r, x, strict=True))) < 1e-11
    assert abs(x @ [19, 35, 28, 44]) < 1e-11
    assert abs(x.sum()) < 1e-12 and abs(x[2:].sum() - 1) < 1e-12
    assert abs(-np.log(out["reference"]) @ x - log(4 / 3)) < 1e-12
    assert abs(out["leaf"] - 0.33668834285) < 1e-10


def test_second_visit_and_marked_control():
    reg = s.panel()
    cells = s.selected(reg[2], reg[1])
    detector = reg[0].index(796)
    for extra, omit in enumerate((s.CHECK, s.MAIN)):
        kernels = []
        for field in cells:
            sec = s.probe(reg, field, omit)
            expected = paths(extra, 1 if field[11] == 0 else -1)
            readings = s.row(sec, detector)
            assert all(
                abs(p - q) < 1e-12 for p, q in zip(expected, readings, strict=True)
            )
            # Stop on the detector's second active visit, before completing the list.
            assert len(sec.layers) == 5 + extra
            probs = sec.distribution(8 + 2 * extra)
            assert (
                abs(sum(p for w, p in probs.items() if w[detector] == 5) - readings[1])
                < 1e-12
            )
            cost = [sum(v * v for v in f) for f in sec.fluxes]
            kernels.append(
                [
                    [abs(cost[k] - cost[t]) for k, t in enumerate(perm)]
                    for perm in sec.swaps
                ]
            )
        # Energy differences, hence hop rates, have equal magnitudes for every input.
        assert kernels[0] == kernels[2] and kernels[1] == kernels[3]
        assert (kernels[0] == kernels[1]) == bool(extra)
        delta = (paths(extra, -1)[1] - paths(extra, 1)[1]) / 32
        assert abs(delta + (0.00544961131985 if extra else 0.00537500843916)) < 1e-13
