"""Independent checks of what the exchange-sign and material-hand records measure."""
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import unitary_group

from model.candidate_laws.mamenas_visser import candidate as law
from ..row_02.acquisition import mode_frame, projector
from .colour_clock import OTHER, SHOTS, TRACE, booked, order_laws
from .path_hands import sign_law


def test_co_booked_local_rotations_preserve_the_complete_joint_sign_table():
    rng = np.random.default_rng(23061)
    a, b = (unitary_group.rvs(3, random_state=rng) for _ in range(2))
    # (test A, ref A) followed by (test B, ref B) makes each local
    # SWAP an ordinary independent 9-dimensional projective instrument.
    identity = np.eye(9)
    swap = identity.reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    effects = [(identity + s*swap)/2 for s in (1, -1)]
    e, f = np.kron(TRACE, OTHER), np.kron(OTHER, TRACE)
    laws = order_laws(a, b)
    baseline = order_laws(np.eye(3), np.eye(3))
    for setting, phase, sign in (("X", 1, 1), ("Y", -1j, 0)):
        input_ray = (e + phase*f) / math.sqrt(2)
        local_order = input_ray.reshape(3, 3, 3, 3).transpose(0, 2, 1, 3).ravel()
        ray = np.kron(np.kron(a, a), np.kron(b, b)) @ local_order
        joint = np.array([[np.vdot(ray, np.kron(l, r) @ ray).real for r in effects] for l in effects])
        np.testing.assert_allclose(laws[setting][:2, :2], joint, atol=2e-14)
        np.testing.assert_allclose(laws[setting], baseline[setting], atol=2e-14)
        assert abs(np.array([1, -1]) @ joint @ np.array([1, -1]) - sign) < 2e-14


def test_complete_fresh_booking_law_and_changed_colour_receiver():
    weights = []
    for word in range(8):
        pluses = word.bit_count()
        weight = (2/3)**pluses * (1/3)**(3-pluses)
        signs = [2*(word >> j & 1)-1 for j in (2, 1, 0)]
        contrast = np.clip(signs[0] + signs[1] - 2*signs[2], 0, 2)
        assert booked(word) == (contrast > 0)
        if booked(word):
            weights.append(weight)
    p = sum(weights)
    assert math.isclose(p, 8/27)
    phase = 0.42
    pulse = np.eye(9) + np.expm1(-1j*phase)*projector(TRACE)
    active = order_laws(np.eye(3), np.eye(3), contact=pulse)
    held = order_laws(np.eye(3), np.eye(3))
    erased = order_laws(np.eye(3), np.eye(3), coherent=False)
    s = np.array([1, -1, 0])
    fringe = complex(*(s @ ((1-p)*held[k] + p*active[k]) @ s for k in ("X", "Y")))
    np.testing.assert_allclose(fringe, 1-p + p*np.exp(1j*phase), atol=1e-14)
    assert all(abs(s @ e @ s) < 1e-14 for e in erased.values())


def test_two_local_hand_signs_match_a_direct_quantum_circuit():
    route, contrast = [0, 1, 2], 0.78
    systems = []
    from model.executable_model import cell
    for p in route[1:]:
        edge = (p, cell().neighbours[p][0])
        axial, circular = mode_frame(edge, 1, contrast)
        systems.append((axial, circular, law.seam_kraus(edge, contrast)[1]))
    (v, c, u), (w, d, t) = systems
    initial = (np.kron(v, w) + np.kron(c, d)) / math.sqrt(2)
    for k, y in (("X", 1), ("Y", 1j)):
        first = [(v+s*c)/math.sqrt(2) for s in (1, -1)]
        last = [(w+s*y*d)/math.sqrt(2) for s in (1, -1)]
        meters = np.array([np.kron(a, b) for a, b in itertools.product(first, last)])
        for fair in (False, True):
            turns = itertools.product((u, u.conj().T), (t, t.conj().T)) if fair else [(u, t)]
            weights = np.mean([abs(meters.conj() @ np.kron(a, b) @ initial)**2 for a, b in turns], axis=0)
            observed, _ = sign_law(route, contrast, k, fair)
            np.testing.assert_allclose(observed, [*weights, 0.0], atol=2e-14)


def test_every_held_endpoint_and_same_endpoint_detour_are_readable():
    record = json.loads(Path(__file__).with_name("results.json").read_text())
    for lab in record["labs"]:
        for b in lab["released_pairs"]:
            for row in b["records"]:
                assert all(np.asarray(bank).sum() == SHOTS for bank in row["joint_swap_counts"].values())
                assert row["phase_99"][0] <= 0 <= row["phase_99"][1]
        shorter = lab["prepared_path"]["length_5"]
        longer = lab["prepared_path"]["same_endpoints_detour"]
        assert (shorter["path"][0], shorter["path"][-1]) == (longer["path"][0], longer["path"][-1])
        assert len(longer["path"]) == len(shorter["path"]) + 1
        assert shorter["directed"]["phase_99"][1] < longer["directed"]["phase_99"][0]
        assert longer["fair_turn"]["phase_99"][0] <= 0 <= longer["fair_turn"]["phase_99"][1]
