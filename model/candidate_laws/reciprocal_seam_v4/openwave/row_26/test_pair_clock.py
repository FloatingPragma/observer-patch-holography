import json
from math import pi

import numpy as np

from . import pair_clock as m


def test_all_columns_and_reference():
    data = json.loads(m.OUT.read_bytes())
    assert data == m.read()
    assert data["phase_probabilities"] == [m.UNIT // 2, m.UNIT]
    assert len(set(data["odd_at_visit"])) == 1
    assert 0.5500725326 <= data["gap"] / m.UNIT <= 0.5500725327
    assert abs(data["gap"] * data["advance_magnitude"] / m.UNIT**2 - pi / 2) < 3e-10
    assert m.src.shared_relays.check_actions(data["chart"], 0, 5) == 243
    assert data["proper_seconds"] is None


def test_direct_signed_records():
    states, (a, b) = m.src.inputs()
    data = json.loads(m.OUT.read_bytes())
    odd = m.src.o.patch.a.ODD
    # An active pair can be calibrated from a direct repeat instead of parity.
    for right in (True, False):
        repeat = m.src.repeat_effect(right)
        assert np.max(abs(3 * np.eye(9) - 4 * repeat - odd)) < 1e-13
    projector = m.odd_operators()[2]
    f = b @ a
    for k, rho in states.items():
        signed = np.empty((2, 2, 2))
        for i, x in enumerate([projector, np.eye(243) - projector]):
            first = x @ rho @ x
            total = np.trace(first).real
            for j in range(2):
                first = f @ first @ f.conj().T
                hit = np.vdot(projector, first).real
                signed[j, i] = [hit, total - hit]
        assert np.allclose(signed.sum((1, 2)), 1)
        expected = np.array(data["sign_products"][k]) / m.UNIT
        assert max(abs(2 * np.trace(signed, axis1=1, axis2=2) - 1 - expected)) < 1e-9
    c = data["sign_products"]["reference"][0]
    assert (
        min(abs(c - data[key]) for key in ("simultaneous_product", "conjugate_product"))
        > 0.02 * m.UNIT
    )


def test_fixed_reference_versus_refitting():
    states, layers = m.src.inputs()
    p = m.pair_odds(states["reference"], layers)
    blank = np.eye(243) / 243
    g = m.gap(m.pair_odds(blank, layers))
    assert max(abs(g)) < 1e-13
    r = states["second_harmonic"]
    s = m.gap(m.pair_odds(r, layers))
    assert abs(s[0] - s[1]) > 0.3
    step = pi / (2 * m.gap(p[0]))
    ar, br = m.layers_from_rates(m.pair_odds(r, layers), step)
    a, b = layers
    assert np.max(abs(br @ ar - b @ a)) > 0.01
