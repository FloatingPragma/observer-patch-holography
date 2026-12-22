"""Direct joint-gate, history and finite-calibration checks for OW-04."""
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as law
from .channel import (BELL_SHOTS, D, EDGES, INPUT, SCAN_SHOTS, SET_COUNT, SWAP,
                      local_operators, pace, process_inputs, process_table, upper_error)
from .flight import THRESHOLD, address, assess, is_active, step


def test_complete_two_port_channel_against_independent_full_choi_trace():
    e = EDGES[0]
    u = local_operators(e, True)[0]
    target = np.kron(u[:, :3], u[:, :3])
    rng = np.random.default_rng(6771)
    h = rng.normal(size=(36, 36)) + 1j*rng.normal(size=(36, 36))
    leaked = expm(.014j*(h+h.conj().T)) @ target
    for ops in ([leaked], *(process_inputs(e, True, k) for k in ("native", "quarter_exchange", "coherent_half_exchange", "sector_erasure"))):
        p = process_table(ops, u, u)
        f = sum(abs(np.trace(target.conj().T @ x))**2 for x in ops)/D**2
        assert abs(p[0, 0] - f) < 1e-12
        assert abs(p.sum()-1) < 1e-13
    assert process_table([leaked], u, u)[2, :].sum() > 1e-5
    result = [process_table(process_inputs(e, True, arm), u, u)[0, 0]
              for arm in ("quarter_exchange", "coherent_half_exchange", "sector_erasure")]
    np.testing.assert_allclose(result, [7/9, 5/9, 1/81], atol=1e-13)


def test_trace_distance_bound_on_a_hidden_coherent_change():
    e = EDGES[0]
    u = local_operators(e, True)[0]
    target = np.kron(u[:, :3], u[:, :3])
    angle = .02
    actual = (math.cos(angle)*np.eye(36) + 1j*math.sin(angle)*SWAP) @ target
    f = process_table([actual], u, u)[0, 0]
    rng = np.random.default_rng(6331)
    for _ in range(15):
        psi = rng.normal(size=(9, 9)) + 1j*rng.normal(size=(9, 9))
        psi /= np.linalg.norm(psi)
        v, w = target @ psi, actual @ psi
        # Exact trace distance for the two normalized purified outputs.
        delta = math.sqrt(max(0., 1-abs(np.vdot(v, w))**2))
        assert 0 < delta <= pace(1-f)


def test_local_pure_marginals_force_the_joint_map_on_a_spanning_menu():
    e = EDGES[0]
    one = local_operators(e, True)[0][:, :3]
    ops = process_inputs(e, True, "native")
    basis = np.eye(3)
    rays = [*basis, *((basis[i]+z*basis[j])/math.sqrt(2)
                      for i, j in itertools.combinations(range(3), 2) for z in (1, 1j))]
    projectors = [np.outer(z, z.conj()) for z in rays]
    full = [np.kron(x, y) for x, y in itertools.product(projectors, repeat=2)]
    assert np.linalg.matrix_rank(np.stack([x.ravel() for x in full])) == 81
    for x, y in itertools.product(projectors, repeat=2):
        outputs = sum(k @ np.kron(x, y) @ k.conj().T for k in ops)
        u, v = law.marginals(outputs)
        np.testing.assert_allclose(u, one @ x @ one.conj().T, atol=3e-15)
        np.testing.assert_allclose(v, one @ y @ one.conj().T, atol=3e-15)
        assert math.isclose(np.trace(u @ u).real, 1.) and math.isclose(np.trace(v @ v).real, 1.)
        np.testing.assert_allclose(outputs, np.kron(u, v), atol=3e-15)


def test_restricted_flight_step_equals_full_two_site_release_on_entangled_inputs():
    e = EDGES[0]
    rng = np.random.default_rng(7971)
    state = rng.normal(size=D)+1j*rng.normal(size=D)
    state /= np.linalg.norm(state)
    x = np.outer(state, state.conj())
    for arm in ("native", "quarter_exchange", "sector_erasure"):
        ops = process_inputs(e, True, arm)
        full = sum(k @ x @ k.conj().T for k in ops)
        a, b = law.marginals(full)
        raw = np.zeros((36, 36), dtype=complex)
        raw[np.ix_(INPUT, INPUT)] = x
        left, right = law.marginals(raw)
        sites = np.zeros((12, 3, 3), dtype=complex)
        sites[e[0]], sites[e[1]] = left[:3,:3], right[:3,:3]
        step(sites, e, True, arm)
        np.testing.assert_allclose(sites[list(e)], [a[:3,:3], b[:3,:3]], atol=2e-15)


def test_calibration_and_held_address_failures_are_counted():
    from pytest import raises
    level = .005/SET_COUNT
    for misses in (0, 1, BELL_SHOTS):
        hi = upper_error(misses, BELL_SHOTS, level)
        assert misses/BELL_SHOTS <= hi <= 1
    assert math.isclose(BELL_SHOTS * math.log1p(-upper_error(0, BELL_SHOTS, level)), math.log(level))
    with raises(ValueError):
        upper_error(-1, BELL_SHOTS, level)
    for aa, bb, ab in itertools.product((0,1), repeat=3):
        exact = max(0, min(2, (2*aa-1)+(2*bb-1)-2*(2*ab-1)))
        assert exact == 2*is_active(4*aa+2*bb+ab)
    record = json.loads(Path(__file__).with_name("records.json").read_text())
    for lab in record["labs"]:
        assert len(lab["flights"]) == 60
        assert {tuple(f["unsealed_source_edge"]) for f in lab["flights"]} == set(EDGES)
        assert len(lab["calibration"]["settings"]) == 120
        assert all(np.array(x["draws"]).sum() == BELL_SHOTS for x in lab["calibration"]["settings"])
        final = lab["summary"]["150"]
        assert final["highest_forecast_host_plus_upper"] < THRESHOLD < final["weakest_forecast_home_plus_lower"]
        assert final["unblinded_home_agreements"] == {"native": 60, "quarter_exchange": 0, "sector_erasure": 0}
        corrupted = lab["flights"][0]
        corrupted["panels"][-1]["readers"]["native"]["swap_plus"] = [SCAN_SHOTS//2]*12
        assert address(corrupted["panels"][-1]["readers"]["native"]["swap_plus"]) is None
        with raises(ArithmeticError, match="held read misses"):
            assess([corrupted], lab["calibration"]["one_contact_distance_upper"])
