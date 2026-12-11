"""Independent order-interference and single-line controls."""

from itertools import permutations
import json

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import identity, release, spectrum


def test_receipt_and_source():
    result = identity.run()
    assert result == json.loads(identity.SAVED.read_bytes())
    menu = result["menu"]
    assert (menu["settings_per_arm"], menu["preserving_raw"], menu["preserving_corrected"]) == (
        18840, 52, 1560
    )
    tests = result["computed_order_probabilities"]
    assert tests["fixed_charge"]["plus_charged"] == 1
    assert tests["one_flip"]["minus_neutral"] == 1
    for label, leak in (("both_flip", 1), ("planted_second_charged_level", 0)):
        assert tests[label]["minus_charged"] == 1
        assert tests[label]["leak_a"] == tests[label]["leak_b"] == leak
    for label, t in (("ports_1_4", np.pi / 6), ("sixfold_response", np.pi)):
        leak = np.sin(t / 2)**2
        np.testing.assert_allclose(
            [tests[label][k] for k in ("leak_a", "leak_b", "minus_charged", "plus_neutral")],
            [leak, leak, 4*leak**2/5, (5+np.sqrt(5))*np.sin(t)**2/10],
            atol=1e-12, rtol=0,
        )


def test_different_trial_rule_fails_table_comparison():
    charts, trials = identity.operator_state_tables()
    # Sixfold generator strength on every trial pulse, with the same ports and routing.
    trials[1:25] = np.linalg.matrix_power(trials[1:25], 6)
    for k, (p, q) in enumerate(permutations(range(12), 2), 25):
        trials[k] = trials[2*q+1] @ trials[2*p+1]
    with pytest.raises(AssertionError):
        identity.menu_check(np.array(charts)[:, 3:, 3:], trials[:, 3:, 3:])


def test_order_switch_with_extra_neutral_levels():
    # Build the two branches with a retained path bit and both beam splitters.
    rng = np.random.default_rng(2026120113)
    for n in (2, 3, 7):
        pair = rng.normal(size=(2, n, n)) + 1j*rng.normal(size=(2, n, n))
        a, b = np.linalg.qr(pair)[0]
        rot = np.kron(np.array([[1, 1], [1, -1]]) / np.sqrt(2), np.eye(n))
        switch = np.block([[a @ b, np.zeros_like(a)], [np.zeros_like(a), b @ a]])
        p = abs((rot @ switch @ rot)[:, 1].reshape(2, n))**2
        read = identity.order_reader(a, b)
        for k, port in enumerate(("plus", "minus")):
            assert read[port + "_charged"] == pytest.approx(p[k, 1], abs=1e-12)
            assert read[port + "_neutral"] == pytest.approx(p[k].sum()-p[k, 1], abs=1e-12)
        assert read["minus_charged"] <= read["leak_a"]*read["leak_b"] + 2e-12


def test_both_bounds_are_sharp():
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])
    for angle in (0., np.pi / 12, np.pi / 6, np.pi / 4):
        c, s = np.cos(angle), np.sin(angle)
        read = identity.order_reader(c*np.eye(2)-1j*s*x, c*np.eye(2)-1j*s*y)
        assert read["minus_charged"] == pytest.approx(s**4, abs=1e-12)
        # One excited level, gap g. The initial charged level is the unique ground.
        a, b = c*z+s*x, c*z-s*x
        g = 3.5
        h = np.diag([g, 0.])
        excess = sum((u.T @ h @ u)[1, 1] for u in (a, b))
        read = identity.order_reader(a, b)
        plus = read["plus_charged"] + read["plus_neutral"]
        assert plus == pytest.approx((1-excess/g)**2, abs=1e-12)
        assert identity.energy_minus_ceiling(1, g, excess/2, excess/2) == pytest.approx(1-plus, abs=1e-12)


def test_imperfect_herald():
    # Opposite orders cancel on the ground level and anticommute on the excited pair.
    a = np.array([[1., 0, 0], [0, 0, 1], [0, 1, 0]])
    b = np.diag([1., 1, -1])
    for w in (0.0007098, 1-1.47e-8, 1.):
        psi = np.sqrt([w, 1-w, 0])
        plus = np.linalg.norm((a @ b + b @ a) @ psi / 2)**2
        assert plus == pytest.approx(w)
        for r in (0.6, 1.):
            report = identity.sign_limits(w, efficiency=r)
            n = report["heralds_for_zero_plus_test"]
            assert (1-r*w)**n <= 0.01 < (1-r*w)**(n-1)
        assert identity.energy_minus_ceiling(w, 1, 1-w, 1-w) >= 1-w
    with pytest.raises(ValueError):
        identity.sign_limits(0)
    with pytest.raises(ValueError):
        identity.energy_minus_ceiling(1, 0, 0, 0)


def test_base_detector_estimates():
    base = json.loads((identity.HERE / "weigh.json").read_bytes())["base"]
    levels, filt = base["full_field"], base["filter"]
    assert levels["input_weight"][0] >= 0.0007098
    assert levels["first"][0] - levels["ground"][1] >= 0.00981
    assert filt["conditional_excited_weight_bound"] <= 1.47e-8
    assert filt["herald_probability"][0] >= 0.0006656
    assert (filt["durations"], filt["repetitions"]) == (16384, 4)
    assert identity.sign_limits(0.0007098)["heralds_for_zero_plus_test"] == 6486
    assert (1-0.0006656)**6917 < 0.01
    assert identity.energy_minus_ceiling(1-1.47e-8, 0.00981, 1e-5, 1e-5) < 0.00412


def test_excitation_bound_on_coherent_and_mixed_inputs():
    rng = np.random.default_rng(2026120113)
    h = np.diag([0., 2., 3.])
    for weight in (0.98, 0.999):
        psi = np.sqrt([weight, 1-weight, 0])
        for rho in (np.outer(psi, psi), np.diag(psi**2)):
            for _ in range(10):
                ops = np.eye(3) + 0.1 * (rng.normal(size=(2, 3, 3)) + 1j*rng.normal(size=(2, 3, 3)))
                a, b = np.linalg.qr(ops)[0]
                d = (a @ b - b @ a)/2
                p = np.trace(d @ rho @ d.conj().T).real
                energies = [np.trace(h @ u @ rho @ u.conj().T).real for u in (a, b)]
                assert p <= identity.energy_minus_ceiling(weight, 2, *energies) + 1e-12


def test_hopping_sign_matters_on_a_cycle():
    # Zero displacement makes the vacuum sector exact. The next field line costs 3.
    links = [(j, (j+1) % 3, np.zeros(1)) for j in range(3)]
    h, loss = release.compression(np.zeros(3), np.array([3.]), links, gain=1., order=0)
    np.testing.assert_array_equal(loss.toarray(), np.zeros((3, 3)))
    np.testing.assert_allclose(np.linalg.eigvalsh(h.toarray()), [0., 1.5, 1.5], atol=1e-14)
    reversed_hop = 2*np.eye(3) - h.toarray()
    np.testing.assert_allclose(np.linalg.eigvalsh(reversed_hop), [0.5, 0.5, 2.], atol=1e-14)


def test_ground_loop_separates_sign_and_attenuation():
    c = np.cos(np.pi / 8)
    for signed, contrast in ((False, c**6), (True, -c**8)):
        result = identity.loop_control(signed)
        assert result["plus"] - result["minus"] == pytest.approx(contrast, abs=1e-12)
        assert sum(result[k] for k in ("plus", "minus", "rejected")) == pytest.approx(1, abs=2e-12)


def test_alias_discriminator_and_unfiltered_arrivals():
    # Propagate the original vacuum on a separate one-mode dimer with all 32
    # occupation levels in each arm. No midpoint transformation or two-line fit.
    n = 32
    a = np.diag(np.sqrt(np.arange(1, n)), 1)
    d = expm(.15*(a.T-a))
    for nu in (1.71, 1.71+6*np.pi):
        diag = np.diag(nu*np.arange(n)+.5)
        h = np.block([[diag, -d.T/2], [-d/2, diag+.08*np.eye(n)]])
        values, states = np.linalg.eigh(h)
        rows, _ = spectrum.spectrum(np.array([nu]), np.array([.15]), .08, degree=6)
        for records in (0, 768, 797):
            arrival = states[n:] @ (np.exp(-1j*values*(records/3))*states[0])
            lo, hi = spectrum.arrival(rows, records)["probability_at_13"]
            assert lo <= np.linalg.norm(arrival)**2 <= hi
    panel = json.loads((identity.HERE / "weigh.json").read_bytes())["dimer"]
    assert panel["heralds_per_duration"] == 64 and panel["joint_99_radius"] < .217
    for name in ("principal", "turn_plus_one"):
        arm = panel[name]
        for entry in arm["arrivals"]:
            assert spectrum.arrival(arm["lines"], entry["records"])["probability_at_13"] == pytest.approx(
                entry["probability_at_13"], abs=1e-11
            )
    a, b = [panel[name]["arrivals"] for name in ("principal", "turn_plus_one")]
    assert [r["records"] for r in a] == [r["records"] for r in b] == [768, 797]
    assert a[0]["probability_at_13"][0] > .6401 and a[1]["probability_at_13"][1] < .128
    assert b[0]["probability_at_13"][1] < .00339 and b[1]["probability_at_13"][0] > .8831
