"""Countercontrol for assigning a stationary duration gap from integer visits."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import energy_index, switch_action as t


def test_two_stop_and_neutral_turn():
    receipt = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())
    catalogue = energy_index.Catalogue()
    assert sum(map(len, catalogue.releases.values())) == 164592
    joined = {k: v for group in catalogue.two_link.values() for k, v in group.items()}
    assert receipt["panels"].keys() == joined.keys() and len(joined) == 12
    delay = np.ones(1)
    for _ in range(10):
        delay = np.convolve(delay, np.ones(8) / 8)
    for key, panel in receipt["panels"].items():
        s, mirror = t.c.launch_floor.setup(panel["setting"])
        h, u, _ = t.c.lapse.visits(s)
        z, y = np.linalg.eig(u)
        assert np.linalg.norm(y.conj().T @ y - np.eye(6)) < 1e-11
        lower = np.array(s.words) == 5
        initial = y.copy()
        extra = np.zeros(6)
        for gen, (_, leaf), swap in zip(h, s.edges, s.swaps, strict=True):
            odd = np.diag(lower[:, 3 - leaf]) @ (np.eye(6) - np.eye(6)[swap]) / 2
            assert np.linalg.matrix_rank(odd) == 1
            assert np.linalg.norm(gen @ odd - odd @ gen) < 1e-12
            assert (
                np.linalg.norm(expm(-1j * gen) - expm(-1j * (gen + 2 * np.pi * odd)))
                < 1e-12
            )
            extra += 2 * np.pi * np.diag(y.conj().T @ odd @ y).real
            y = expm(-1j * gen) @ y
        assert np.linalg.norm(y - initial * z) < 1e-11
        parity = abs(initial[0] - initial[mirror]) > 1e-8
        assert parity.sum() == 3
        pa = lower[:, 0] @ abs(initial) ** 2
        assert np.max(abs(extra - 2 * np.pi * (1 - pa) * parity)) < 1e-11
        theta = (-np.angle(z)) % (2 * np.pi)
        for odd, name in enumerate(("even", "odd")):
            i = np.argmin(np.where(parity == odd, theta, np.inf))
            a = initial[:, i]
            b = expm(-1j * h[0]) @ a
            loop = np.vdot(a, b) * np.vdot(b, a)
            assert loop.real > 0.56 and abs(loop.imag) < 1e-13
            assert abs(theta[i] - panel[name]["phase"]) < 1e-11
            if odd:
                assert (
                    abs(
                        extra[i]
                        - 2 * np.pi * (1 - panel[name]["visits"][0]["start"][0])
                    )
                    < 1e-11
                )
                assert 2.433 < extra[i] < 2.683
        # Odd control weights twice those carried by the sharp launch.
        state = (np.eye(6)[0] - np.eye(6)[mirror]) / np.sqrt(2)
        readings = []
        for _ in delay:
            readings.append(abs(state[lower[:, 0]]) @ abs(state[lower[:, 0]]))
            state = u @ state
        shift = abs(initial[0]) ** 2 @ extra
        assert abs(np.pi * (1 - delay @ readings) - shift) < 1e-6
        assert 1.649 < shift < 2.318
        assert joined[key]["charge_lift"]["absolute_rest_energy"] is None
        if key == "panel_00":
            assert abs(shift - 1.7298183453) < 1e-9


def test_half_load():
    odd = np.array([[1, -1], [-1, 1]]) / 2
    rates = [abs(expm(-1j * (t.G + n * np.pi) * odd)[0, 1]) ** 2 for n in (0, 1)]
    assert np.max(abs(np.array(rates) - [0.14644661, 0.85355339])) < 1e-8
