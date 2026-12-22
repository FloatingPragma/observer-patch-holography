from itertools import product

import numpy as np

from model.candidate_laws.mamenas_visser import candidate
from ...observer_metrology.electron_spin.__main__ import source
from .instrument import branches, spin_vector, template, unit


def test_retained_steps_against_six_level_channel_with_entangled_environment():
    rng = np.random.default_rng(20405)
    marked = unit(rng.normal(size=3) + 1j * rng.normal(size=3))
    host = unit(rng.normal(size=(3, 4)) + 1j * rng.normal(size=(3, 4)))
    psi = np.zeros((6, 6, 4), complex)
    psi[:3, 3:] = np.einsum("i,jt->ijt", marked, host)
    for edge, sigma, moved in product(candidate.LABELLING, (1, -1), (0, 1)):
        first, second = candidate.seam_kraus(edge, np.sqrt(2) if sigma < 0 else 0.)
        joint = (psi + sigma * psi.swapaxes(0, 1)) / 2
        pair = (second, first) if moved else (first, second)
        output = np.einsum("ia,jb,abt->ijt", *pair, joint)
        expected = np.einsum("i,jt->ijt", first[:3, :3] @ marked, second[3:, 3:] @ host) / 2
        if moved:
            np.testing.assert_allclose(output[3:, :3], sigma * expected.swapaxes(0, 1), atol=1e-13)
        else:
            np.testing.assert_allclose(output[:3, 3:], expected, atol=1e-13)
        np.testing.assert_allclose(np.vdot(output, output), .25, atol=1e-13)


def test_readers_distinguish_core_wake_and_stationary_standard():
    _, _, standard, _ = source()
    path = (0, 10, 6)
    for arm in ("native", "contact_writer", "dipole_standard"):
        trees = [branches(path, True, arm, sign, standard) for sign in (1, -1)]
        mass = dict.fromkeys(("home_stayed", "home_returned", "in_transit", "remote"), 0.)
        for a, b in zip(*trees, strict=True):
            assert a[:4] == b[:4]
            _, _, where, weight, meter = a
            mass[where] += weight
            signed = (meter - b[4])[:, 0] - (meter - b[4])[:, 2]
            if where == "remote":
                np.testing.assert_allclose(signed[3], 2, atol=1e-12)
            if where in ("home_returned", "home_stayed"):
                if arm == "dipole_standard":
                    np.testing.assert_allclose(signed[:3], 2 * template(path, spin_vector(standard)), atol=1e-12)
                elif where == "home_returned" and arm == "contact_writer":
                    np.testing.assert_allclose(signed[:3], [0, 0, 2], atol=1e-12)
                else:
                    np.testing.assert_allclose(meter, b[4], atol=1e-12)
        assert mass["home_stayed"] == .5
        assert mass["home_returned"] == 1 / 16
        assert mass["remote"] == 1 / 8
