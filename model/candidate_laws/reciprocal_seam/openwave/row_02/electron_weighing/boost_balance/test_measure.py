import copy
import json

import numpy as np
import pytest
from scipy.linalg import eigh

from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing import companion
from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.boost_balance import measure
from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.test_inertia import covered_generator


def test_velocity_laws_cost_split_and_identical_probe_on_both_branches():
    h = covered_generator(24, field_denominator=36)
    _, vectors = eigh(h)
    g = vectors[:,0]
    n = np.arange(-24,25)
    x = np.diag(n)
    v = 1j*(h@x-x@h)
    _, detector = eigh(v)
    # This open compression preserves real on-site terms and alternating links.
    parity = np.diag((-1.)**n)
    np.testing.assert_array_equal(parity@v.conj()@parity, v)
    small = np.exp(1j*np.pi*n/5)*g
    large = np.exp(4j*np.pi*n/5)*g
    np.testing.assert_allclose(parity@small.conj(), large, atol=1e-14)
    np.testing.assert_allclose(abs(detector.conj().T@small)**2, abs(detector.conj().T@large)**2, atol=1e-13)
    # Position and potential have identical laws as well. Coherent exchange distinguishes them.
    np.testing.assert_allclose(abs(small)**2,abs(large)**2,atol=1e-14)
    cost = np.vdot(large,h@large) - np.vdot(small,h@small)
    assert 1.425 < cost.real < 1.428
    assert abs(cost.imag) < 1e-14
    def push(wave):
        after = [np.exp(1j*s*np.pi*n/5)*wave for s in (1,-1)]
        return np.diff([np.vdot(p, v@p).real for p in after])[0]/-2
    assert .418 < push(small) < .420
    np.testing.assert_allclose(push(small), -push(large), atol=1e-13)
    for k in (0,1,-1,2,-2,4,-4):
        prepared = np.exp(2j*np.pi*k*n/10)*g
        work = np.vdot(prepared,h@prepared).real - np.vdot(g,h@g).real
        velocity = np.vdot(prepared,v@prepared).real
        np.testing.assert_allclose(velocity**2+work**2, 2*(g[1:]@g[:-1])*work, atol=2e-14)


def test_analyzers_include_crossing_and_preserve_every_address_result():
    n, _, g, _ = measure.inertia.modes(field_gain=.5)
    for k in (0,1,-1,2,-2,4,-4):
        expected_y = companion.bond_tickets("charged", n, g, k)
        np.testing.assert_array_equal(measure.meter_tickets(n,g,k,"y"), expected_y)
    for axis in ("x","y"):
        one, four = [measure.meter_tickets(n,g,k,axis).reshape(10,2) for k in (1,4)]
        expected = four if axis=="y" else four[:,::-1]
        np.testing.assert_allclose(one, expected, rtol=0, atol=5)
        for k in (0,1,2,4):
            mixed = measure.meter_tickets(n,g,k,axis,True).reshape(10,2)
            np.testing.assert_allclose(mixed[:,0],mixed[:,1],rtol=0,atol=5)


def test_blinded_reduction_boundaries_and_discriminating_holdout():
    receipt = json.loads((measure.HERE/"balance.json").read_text())
    panel = receipt["panels"]["coherent"]["counters"]
    clocks = receipt["matched_dimer_clocks"]
    scale = measure.reduce_banks(panel,clocks)
    assert scale == receipt["panels"]["coherent"]["scale"]
    assert .999 < scale["exchange_gain"][0] < 1 < scale["exchange_gain"][1] < 1.001
    assert 1.12 < scale["impulse_mass"][0] < 1.135 < scale["impulse_mass"][1] < 1.15
    assert all(row["comparison"] == "overlap" for row in scale["held"])
    assert all(row["compatible_held_orientations"]==["forward positive"] for row in scale["held"])
    assert scale["held"][1]["work_above_training"][0] > 1.42
    pushed = measure.probe_changes(receipt["probe_current_counters"],clocks)
    assert pushed == receipt["probe_half_current_difference"]
    assert pushed[0][0] > .41 and pushed[1][1] < -.41
    changed = copy.deepcopy(panel)
    changed["held"][0][1]["y"] = changed["held"][0][0]["y"]
    rejected = measure.reduce_banks(changed,clocks)
    assert rejected["held"][0]["comparison"] == "disjoint"
    assert rejected["status"] == "held forecast rejected"
    assert rejected["impulse_mass"] is None and rejected["inverse_impulse_mass"] is None
    # A common offset can hide in a squared, antisymmetric current. It cannot
    # fit either orientation assignment to the two separately retained banks.
    offset = copy.deepcopy(panel)
    for row in offset["held"][0]:
        pairs = np.asarray(row["y"]["bond_plus_minus"])
        needed = round(int(pairs.sum())*.045)
        for pair in pairs:
            take = min(needed,int(pair[1]))
            pair[0] += take
            pair[1] -= take
            needed -= take
        assert needed==0
        row["y"]["bond_plus_minus"] = pairs.tolist()
    rejected = measure.reduce_banks(offset,clocks)
    held_offset = rejected["held"][0]
    assert held_offset["comparison"]=="overlap" and held_offset["compatible_held_orientations"]==[]
    assert rejected["status"] == "held forecast rejected" and rejected["impulse_mass"] is None
    incomplete = dict(panel, held=panel["held"][:1])
    with pytest.raises(ValueError, match="commissioned count"):
        measure.reduce_banks(incomplete,clocks)
    moving = dict(panel, idle=dict(panel["idle"], y=panel["train"][0]["y"]))
    rejected = measure.reduce_banks(moving,clocks)
    assert rejected["status"] == "idle current incompatible with a stationary preparation"
    assert rejected["impulse_mass"] is None and rejected["inverse_impulse_mass"] is None
    changed["train"] = [panel["idle"],panel["idle"]]
    assert measure.reduce_banks(changed,clocks)["impulse_mass"] is None
    changed = copy.deepcopy(panel)
    changed["idle"]["x"], changed["train"][0]["x"] = changed["train"][0]["x"], changed["idle"]["x"]
    assert measure.reduce_banks(changed,clocks)["status"].startswith("incompatible")
    blind_gain = copy.deepcopy(clocks)
    blind_gain["neutral"]["transfers"] = 0
    assert measure.reduce_banks(panel,blind_gain)["impulse_mass"] is None
    doubled_time = copy.deepcopy(clocks)
    total = doubled_time["charged"]["attempts"]
    doubled_time["charged"]["transfers"] = round(total*np.sin(.35)**2)
    assert measure.reduce_banks(panel,doubled_time)["impulse_mass"][0] > 2.25
    assert receipt["panels"]["random_stagger"]["scale"]["status"] == "unresolved"
    changed_law = receipt["changed_law"]
    mass = measure.reduce_banks(
        changed_law["counters"], changed_law["matched_dimer_clocks"], expected_holdouts=0
    )["impulse_mass"]
    assert 2.25 < mass[0] < 2*1.134165204 < mass[1] < 2.29
    half_release = covered_generator(24, hopping=.5, field_denominator=72)
    np.testing.assert_array_equal(half_release, covered_generator(24,field_denominator=36)/2)


def test_birth_and_filter_losses_and_numeric_receipt():
    receipt = measure.run()
    assert receipt == json.loads((measure.HERE/"balance.json").read_text())
    observations = []
    for arm in (*receipt["panels"].values(), receipt["changed_law"]):
        panel = arm["counters"]
        settings = [panel["idle"], *panel["train"], *(row for pair in panel["held"] for row in pair)]
        observations.extend(obs for row in settings for obs in row.values())
    observations.extend(row for pair in receipt["probe_current_counters"] for row in pair)
    assert len(observations)+len(receipt["matched_dimer_clocks"])+len(receipt["changed_law"]["matched_dimer_clocks"]) == measure.MEANS
    for obs in observations:
        assert obs["other_birth"] > 0 and obs["filter_refused"] > 0
        assert obs["other_birth"] + obs["filter_refused"] + np.sum(obs["bond_plus_minus"]) == measure.ATTEMPTS
    assert measure.mean_interval({"bond_plus_minus":[[0,0]]*10}) == (-1.,1.)
