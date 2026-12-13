"""Independent checks of the measured signal, held charge returns and calibrated action."""

from fractions import Fraction
import json
from math import pi
from pathlib import Path

import numpy as np

from ...runner import check
from ...research.observer_clock.action import source
from ..joint_field import histories
from . import meter, predict

HERE = Path(__file__).parent
R = json.loads((HERE / "meter.json").read_bytes())


def test_pulse_orientation_and_independent_bank():
    g = meter.decode(R["blank"], R["pairs"])
    gram, base = histories.kernel(5)
    np.testing.assert_allclose(g, gram[:-1, :-1] / 18**2, atol=1e-12, rtol=0)
    np.testing.assert_allclose(
        np.array(R["baseline"])[:-1, :2].ravel(), base, atol=1e-12, rtol=0
    )
    assert np.max(g.diagonal().real) * 16 < 0.3 < pi
    assert np.min(np.linalg.eigvalsh(g)) > -1e-13
    assert abs(g[6, 8].imag - 35 / 3132) < 1e-14
    for i, key in enumerate(["...A.", "...B."]):
        delta = R["checks"][key]["terminal"][i]
        assert abs(g[6 + i, 8 + i].imag + 3 * delta / 108) < 1e-13
    assert np.allclose(g.imag.T, -g.imag, atol=1e-13, rtol=0)


def test_phase_and_gain_controls():
    single = R["blank"]
    pairs = R["pairs"]
    g = meter.decode(single, pairs)

    def shift(row, t):
        return meter.banks(meter.fringe(row) * np.exp(1j * t))

    phases = np.arange(10) ** 2 * 1.7
    altered = [shift(a, t) for a, t in zip(single, phases, strict=True)]
    other = [[i, j, shift(a, phases[j] - phases[i])] for i, j, a in pairs]
    np.testing.assert_allclose(meter.decode(altered, other), g, atol=1e-13, rtol=0)
    pair = [(i, j, shift(a, 0.01 if (i, j) == (6, 8) else 0)) for i, j, a in pairs]
    wrong = meter.decode(single, pair)
    assert abs(wrong[6, 8].imag - g[6, 8].imag - 0.01) < 1e-13
    early, late, between = map(meter.fringe, R["triangle"])
    observed = between / (early.conjugate() * late)
    w = R["checks"][R["control"]]["work"]
    assert abs(np.angle(observed) - w) < 1e-13
    assert abs(np.angle(observed.conjugate()) + w) < 1e-13


def test_exact_signal_work():
    # Different implementation. Use the deposited chart and exact rational updates.
    c = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    law = source.face_step(c)

    def experiment(w, background=False):
        e = [Fraction(0)] * len(c.seams)
        b = [Fraction(0)] * c.faces
        if background:
            for edge, j in [((10, 36), -3), ((36, 39), -1), ((36, 74), -1)]:
                e[c.index[edge]] = Fraction(j)
        previous = list(e)
        work = 0
        # Sum the return and the next departure before taking the local
        # centred reading. Two jumps at one instant use the same magnetic flux.
        for old, new in zip("." + w, w + ".", strict=True):
            for leg, edge in zip("AB", [(10, 11), (10, 13)], strict=True):
                j = 3 * (int(new == leg) - int(old == leg))
                i = c.index[edge]
                work += j * (e[i] + previous[i]) + j * j
                e[i] += j
            previous = list(e)
            e, b = source.advance(law, e, b)
        return work / 108

    assert len(R["checks"]) == 81
    for w, row in R["checks"].items():
        assert abs(float(experiment(w)) - row["phase"]) < 2e-13
        assert abs(float(experiment(w, True)) - row["total"]) < 2e-13
    assert experiment("....B") == experiment("B....")
    s = c.index[(0, 16)]
    assert c.bridge(s)
    e = [Fraction(int(i == s)) for i in range(len(c.seams))]
    assert source.advance(law, e, [Fraction(0)] * c.faces) == (e, [0] * c.faces)


def test_prediction():
    rec = predict.read()
    check(rec, json.loads((HERE / "predict.json").read_bytes()))
    assert rec["angle_error"] < 0.000884 and rec["chi_error"] < 0.00076
    assert rec["omit_interference"] - rec["price"] > 0.022
    assert rec["heating"]["lower"] > 0.0003507
    assert abs(rec["heating"]["mean"] - 0.000485193431345) < 1e-13
    assert rec["comparison_max"] < 2e-10
    assert rec["real_part_only"]["uniform"][0] - rec["visits"][-1]["uniform"][0] > 0.009


def test_inferred_areas_and_third_charge():
    from .geometry import area, forecasts

    rec = json.loads((HERE / "geometry.json").read_bytes())
    g, chi = predict.infer(
        R["blank"], R["pairs"], R["baseline"], R["calibration"]["active"]
    )
    w = area(g, chi)
    np.testing.assert_allclose(w, [2 / 87, 1 / 9, 2 / 15], atol=1e-13, rtol=0)
    e, p = forecasts(w, chi)
    np.testing.assert_allclose(e, rec["changes"], atol=1e-13, rtol=0)
    np.testing.assert_allclose(
        e[:, 2], [4 / 9, 8 / 15, -44 / 45, 0], atol=1e-13, rtol=0
    )
    assert abs(p - 44 / 1215) < 1e-13 and abs(p - rec["measured_price"]) < 1e-13
    assert abs(p - rec["rival_price"]) > 0.0029
    # Rescaling the supplied field time step does not determine proper area.
    for scale in (1 / 2, 3):
        h = scale / 3
        kappa = 18 * scale
        trial = forecasts(h * h / (scale**2 * np.array(rec["held"])), h / (2 * kappa))
        np.testing.assert_allclose(trial[0], e, atol=1e-13, rtol=0)
        assert abs(p - trial[1]) < 1e-13
