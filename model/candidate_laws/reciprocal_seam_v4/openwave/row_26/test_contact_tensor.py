"""Check the sign, both receiver instruments and the independent first-reply tensor."""

import json
import numpy as np

from . import contact_tensor as m
from .charged_gain import ports
from .history_check import compare


def test_negative_pulse_and_native_control():
    eye = np.eye(9)
    swap = eye[np.arange(9).reshape(3, 3).T.ravel()]
    odd = (eye - swap) / 2

    def effect(axis):
        # Expand T† X T on the right-hand pulse, keeping the interference sign.
        x, y = np.kron(axis, np.eye(3)), np.kron(np.eye(3), axis)
        return (x + y + (1j * np.sqrt(3) * (x - y) + (x - y) @ (x - y)) @ swap / 2) / 2

    hits = m.pulses()
    assert abs(hits.sum(axis=1) - eye).max() < 1e-14
    for x, (hit, _) in zip(m.c.m.settings(), hits, strict=True):
        assert abs(hit - effect(x)).max() < 1e-14
        assert abs(hit @ hit - hit).max() < 1e-14
    assert abs(hits[:, 0].mean(axis=0) - (5 * eye / 12 - odd / 4)).max() < 1e-14
    assert (
        abs(m.survey.meter()[:, 0].mean(axis=0) - (5 * eye / 12 + odd / 4)).max()
        < 1e-14
    )
    changed = m.c.effects()[0, :, 0, :, 1].sum(axis=1).mean(axis=0)
    assert abs(changed - (eye + odd) / 4).max() < 1e-14
    # All twelve unrotated helicities miss the second moment on this even input.
    omega = np.eye(3).ravel() / np.sqrt(3)
    assert not (odd @ omega).any()
    assert abs(omega @ hits[:, 0].mean(axis=0) @ omega - 5 / 12) < 1e-14
    for x in ports():
        assert abs(omega @ effect(x) @ omega - 1 / 2) < 1e-14


def test_live_routes_and_directional_stress():
    ref, _, layers, _ = m.j.prepare()
    operators = m.c.effects(), m.pulses(), m.survey.meter()
    rng = np.random.default_rng(526)
    v = rng.normal(size=243) + 1j * rng.normal(size=243)
    v /= np.linalg.norm(v)
    rho = np.outer(v, v.conj())
    local, remote = m.reports(rho, layers, operators)
    a, b = layers

    def on_site(u, i):
        return np.kron(np.eye(3**i), np.kron(u, np.eye(3 ** (4 - i))))

    # Directly replace the sender on the complete register, carrying all three
    # erased labels as separate columns. Read the receiver after both visits.
    for sender, receiver, slot in [(3, 1, 2), (0, 2, 4), (2, 4, 7)]:
        index = np.moveaxis(np.arange(243).reshape((3,) * 5), sender, 0).ravel()
        environment = v[index].reshape(3, 81)
        for k, basis in enumerate(m.survey.BASES):
            for j, tag in enumerate(basis):
                axis = np.linalg.eigh(tag)[1][:, -1]
                start = np.empty((243, 3), complex)
                start[index] = np.kron(axis[:, None], environment.T)
                end = b @ (a @ start)
                for letter in range(3):
                    test = on_site(basis[(j + letter) % 3], receiver)
                    probability = np.vdot(end, test @ end)
                    assert abs(remote[slot][3 * k + j, letter] - probability) < 1e-13
    for left, slots in [(0, (0, 1)), (2, (3, 5)), (3, (6,))]:
        for j, axis in enumerate(m.c.m.settings()):
            kicked = v + np.expm1(-1j * np.pi / 6) * (on_site(axis, left + 1) @ v)
            end = a @ kicked
            if left == 3:
                end = b @ end
            probability = np.vdot(end, on_site(axis, left) @ end)
            for slot in slots:
                assert abs(remote[slot][j, 0] - probability) < 1e-13

    def stress(sample):
        # A separate instrument using first replies and actual repeats.
        _, _, q, mom, k = m.sb.run(sample, layers)
        energy, flux = q[:2].mean(axis=0), mom[:2].mean(axis=0)
        pressure = (k[0, 1:] + k[0, :-1]) / 2
        return np.array(
            [(energy - 2 * x * flux + x**2 * pressure) / (1 - x**2) for x in m.sb.SPEED]
        )

    base, blank = m.reports(ref, layers, operators)
    gain, loss = m.combine(local, base), m.combine(remote, blank)
    assert abs(gain + loss).max() < 1e-13
    weights = np.array([m.sb.tickets(x) for x in m.sb.SPEED])
    delta = (stress(rho) - stress(ref)) @ m.reg.TICKETS.T
    assert abs(weights @ gain - np.log(2) / 4 * delta).max() < 1e-12


def test_receipt():
    saved = json.loads(m.OUT.read_bytes())
    compare(m.read(), saved, ("odd", "receiver", "entropy", "remote", "gap"))
    assert saved["geometric_area"] is saved["proper_volume"] is None
    for case in saved["trials"].values():
        assert abs(np.add(case["entropy"], case["remote"])).max() <= 1
        assert np.min(case["gap"]) >= 0
    assert np.min(saved["trials"]["odd_pair"]["gap"]) > 0
    # Only the pulse read after the first matching detects this reversal.
    plus, minus, unread = (saved["trials"][k] for k in ("plus", "minus", "unread"))
    unit = saved["scale"]
    assert np.array_equal(
        np.subtract(plus["receiver"], minus["receiver"]), [0] * 6 + [unit // 8, 0]
    )
    for key in ("odd", "receiver", "entropy"):
        assert (
            abs(np.add(plus[key], minus[key]) - 2 * np.asarray(unread[key])).max() <= 2
        )
    # Signed settings distinguish the current with no change of the first active costs.
    contrast = np.subtract(minus["entropy"], plus["entropy"])[:, -1]
    assert 0 < contrast[1] < contrast[0] < contrast[2]
    assert abs(contrast[2] - 16 * contrast[1]) <= 17
