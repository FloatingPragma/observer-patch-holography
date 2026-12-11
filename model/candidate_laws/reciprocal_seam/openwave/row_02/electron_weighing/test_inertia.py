import json
from fractions import Fraction

import numpy as np
from scipy.linalg import eigh

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing import inertia


def covered_generator(radius, hopping=1, field_denominator=18):
    """Build the winding potential by following the actual negative-stock flux updates."""
    electric = np.zeros(2*radius+1)
    for direction in (1, -1):
        field = [0]*10
        for n in range(0, direction*radius, direction):
            gate = (n if direction == 1 else n-1) % 10
            left, right = (5, 0) if direction == 1 else (0, 5)
            field[gate] = swap_term(left, right, field[gate]).flux
            electric[radius+n+direction] = sum(x*x for x in field)/field_denominator
    eye = np.eye(len(electric), k=1)
    return np.diag(electric) - hopping*(eye+eye.T)/2


def test_complete_dipole_sum_and_tail_in_independent_basis():
    for radius in (25, 34):
        h = covered_generator(radius)
        n = np.arange(-radius, radius+1)
        vals, vec = eigh(h)
        g = vec[:,0]
        dip = vec.T @ (n*g)
        freq = vals-vals[0]
        uniform = float(g[:-1] @ g[1:])
        assert abs(2*(freq @ (dip*dip))-uniform) < 1e-12
        assert abs(1/uniform-1.2551235608) < 1e-10
        assert (2*freq[1]*dip[1]**2)/uniform > .9965
        assert 2*freq[1]*dip[1]**2 < uniform < 2*(freq**2 @ (dip*dip))/freq[1]
        assert abs(freq**2 @ (dip*dip) - (1 - g[2:] @ g[:-2])/2) < 1e-12


def test_impulse_and_static_twist_give_different_readings():
    h = covered_generator(24)
    n = np.arange(-24,25)
    g = eigh(h)[1][:,0]
    x = np.diag(n)
    v = 1j*(h@x-x@h)
    for q in (2*np.pi/5, -2*np.pi/5):
        phase = np.exp(1j*n*q)
        kicked = phase*g
        assert abs(np.vdot(kicked, v@kicked) - np.sin(q)*(g[:-1]@g[1:])) < 1e-13
        twisted = phase[:,None]*h*phase.conj()
        v_twisted = 1j*(twisted@x-x@twisted)
        assert abs(np.vdot(kicked, v_twisted@kicked)) < 1e-13
        np.testing.assert_allclose(eigh(twisted,eigvals_only=True),eigh(h,eigvals_only=True),atol=2e-13)
    # A material-only circle would produce a different twist comparison.
    ring = np.eye(10) - (np.roll(np.eye(10),1,0) + np.roll(np.eye(10),-1,0))/2
    q = np.pi/10
    twisted_ring = np.eye(10) - (np.exp(1j*q)*np.roll(np.eye(10),1,0)
                                +np.exp(-1j*q)*np.roll(np.eye(10),-1,0))/2
    assert min(eigh(twisted_ring,eigvals_only=True)) - min(eigh(ring,eigvals_only=True)) > .048


def test_replay_and_spectral_inference_without_fixed_rest_zero():
    data = inertia.run()
    assert data == json.loads((inertia.HERE / "inertia.json").read_bytes())
    lower, upper = data["inferred_impulse_mass"]
    assert (lower > 0 and upper >= lower) == (data["inference_status"] == "positive finite response")
    for panel, gamma in ((data, 1), (data["c4_equal_exposure"], .5)):
        upper_gain = panel["field_parked_charge_hop_calibration"]["gain"][1]
        assert panel["calibrated_gap_ceiling"] == upper_gain + gamma/2
        h = covered_generator(24, hopping=upper_gain, field_denominator=18/gamma)
        eig = eigh(h, eigvals_only=True)
        assert eig[1] - eig[0] <= panel["calibrated_gap_ceiling"]
    assert data["measured_first_line_fraction_lower"] > .97
    assert data["controls"]["half_exchange_inverse_impulse_mass"] < .33
    assert len(data["held_signed_current"]) == 2
    h = covered_generator(20)
    n = np.arange(-20,21)
    # A calibrated energy difference and its entire dipole spectrum survive
    # a load-dependent offset common to this one-tag sector.
    for offset in (0, 7):
        vals, vec = eigh(h + offset*np.eye(len(n)))
        dip = vec.T @ (n*vec[:,0])
        assert abs(2*(vals-vals[0]) @ (dip*dip) - data["exact_law_inverse_mass"]) < 1e-9


def test_c4_field_gain_reconstructs_both_kicks_and_the_complete_spectrum():
    record = json.loads((inertia.HERE / "inertia.json").read_bytes())
    c4 = record["c4_equal_exposure"]
    assert c4["field_energy_coefficient_in_thirds"] == "1/36"
    assert record["field_energy_coefficient_in_thirds"] == "1/18"
    assert c4["seed"] != record["seed"]
    assert c4["ground_preparation"] != record["ground_preparation"]
    assert c4["inferred_impulse_mass"][1] < record["inferred_impulse_mass"][0]
    for radius in (25, 38):
        h = covered_generator(radius, field_denominator=36)
        n = np.arange(-radius, radius+1)
        vals, vec = eigh(h)
        g = vec[:,0]
        lines = 2 * (vals-vals[0]) * (vec.T@(n*g))**2
        assert abs(lines.sum()-c4["exact_law_inverse_mass"]) < 1e-10
        assert abs(1/lines.sum()-c4["exact_law_mass"]) < 1e-10
        assert abs(vals[0]-c4["shifted_stationary_ground"]) < 1e-10
        assert abs(lines[1]/lines.sum()-c4["first_odd_fraction"]) < 1e-10
        velocity = 1j*(h@np.diag(n)-np.diag(n)@h)
        for reading in c4["held_signed_current"]:
            sign = reading["sign"]
            state = np.exp(2j*np.pi*n*sign/5)*g
            speed = sign*np.vdot(state, velocity@state).real
            assert reading["work_prediction_comparison"] == inertia.compare_held(
                c4["predicted_held_velocity_magnitude"], reading["signed_velocity_magnitude"])
            assert abs(speed-lines.sum()*np.sin(2*np.pi/5)) < 1e-12


def test_three_kick_work_uses_the_same_charged_ground_at_each_field_gain():
    # Assemble the two input-conditioned grating phases, then project the
    # neutral pointer; any leftover turn phase would change the charged word.
    for denominator, turns in ((18, Fraction(1,5)), (36, Fraction(2,5))):
        radius = 37
        h = covered_generator(radius, field_denominator=denominator)
        flux_energy = np.diag(h)
        ref = sum(flux_energy[radius:radius+10])
        grating_time = float(turns)*2*np.pi
        collision = np.exp(16j*grating_time)
        for winding in (-3, -1, 0, 1, 2):
            start = radius+10*winding
            phase = np.exp(-1j*grating_time*(sum(flux_energy[start:start+10])-ref))
            for k in (1, 2, 3, 4):
                for position in range(10):
                    neutral = np.ones(10, dtype=complex)
                    neutral[position] = collision
                    projection = phase*(neutral @ np.exp(2j*np.pi*k*np.arange(10)/10))/10
                    expected = (collision-1)*np.exp(2j*np.pi*k*(10*winding+position)/10)/10
                    assert abs(projection-expected) < 1e-13
        if denominator == 36:
            wrong_turns = np.exp(-2j*np.pi/5*(sum(flux_energy[radius-10:radius])-ref))
            assert abs(wrong_turns+1) < 1e-14
    record = json.loads((inertia.HERE / "inertia.json").read_bytes())
    n = np.arange(-38, 39)
    for denominator, panel in ((18, record), (36, record["c4_equal_exposure"])):
        h = covered_generator(38, field_denominator=denominator)
        eig, vec = eigh(h)
        g = vec[:, 0]
        released = panel["three_kick_work"]
        work = []
        for k in released["neutral_recoil_bins"]:
            kicked = np.exp(2j*np.pi*k*n/10) * g
            work.append(np.vdot(kicked, h @ kicked).real - eig[0])
        np.testing.assert_allclose(work, released["calculated_work"], atol=6e-11, rtol=0)
        second = np.diff(work, n=2).item()
        lo, hi = released["inferred_second_difference"]
        assert lo <= hi and (hi < 0) == released["excludes_nonnegative_second_difference"]
        assert abs(second - released["calculated_second_difference"]) < 6e-11
        assert abs(second / (g[:-1]@g[1:]) - (1 - np.sqrt(5)/2)) < 1e-12


def test_near_beat_gate_is_local_in_holder_and_its_forward_field():
    rim = inertia.rims.TARGET
    for direction in (1, -1):
        labels = [5] + [0]*9
        # A nonzero common loading reference exercises the differential reader.
        original = [Fraction(j - 5, 3) for j in range(10)]
        fields = original.copy()
        for n in range(0, direction*61, direction):
            i = labels.index(5)
            actual = inertia.near_score(rim[i], fields[i]-original[i])
            assert actual == (1 if n == 1 else -1 if n == -1 else 0)
            if n in (-11, 11, -9, 9):
                assert i in (1, 9) and actual == 0
            j = (i if direction == 1 else i-1) % 10
            k = (j+1) % 10
            term = swap_term(labels[j], labels[k], fields[j])
            labels[j], labels[k], fields[j] = term.left, term.right, term.flux


def test_unresolved_incompatible_and_wrong_sign_banks_are_reportable():
    assert inertia.signed_interval(0, 0) == (-1.0, 1.0)
    assert inertia.beat_interval([(-0.2,0.2), (0.1,0.2)], (1,1.1), 1.5) == (0,1.5)
    assert inertia.beat_interval([(.1,.2), (.9,1)], (1,1.1), 1.5) is None
    assert inertia.beat_interval([(.1,.2), (.1,.2)], (1.1,1), 1.5) is None
    assert inertia.product_interval((.9,1.1), (-.8,-.4)) == (-.8*1.1,-.4*.9)
    assert inertia.compare_held((.7,.8), (-.76,-.75)) == "disjoint"
    assert inertia.compare_held((.7,.8), (.78,.85)) == "overlap"
    assert inertia.compare_held(None, (.78,.85)) == "unresolved"
