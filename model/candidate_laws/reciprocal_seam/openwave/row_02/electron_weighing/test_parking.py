"""Recover the parking ports from complete electric words and a separate propagator."""

from fractions import Fraction
import json
from math import asin, cos, pi, sin, sqrt

import numpy as np
import pytest
from scipy.linalg import eigh_tridiagonal

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing import parking


def load_record(name):
    return json.loads((parking.HERE / name).read_bytes())


@pytest.fixture(scope="module")
def chamber():
    receipt = load_record("native.json")
    sites = receipt["sites"]
    edges = list(map(tuple, receipt["edges"]))
    positions = {a: i for i, a in enumerate(sites)}
    channels = {e: i for i, e in enumerate(edges)}
    ring = receipt["target_ring"]
    home, reserve = receipt["connector"]["owners"]
    def word(name):
        record = receipt["connector"][name]
        return tuple(record["stocks"]), tuple(map(Fraction, record["field"]))
    def move(initial, a, b):
        stocks, field = map(list, initial)
        ia, ib = positions[a], positions[b]
        edge = channels[tuple(sorted((a, b)))]
        orientation = 1 if a < b else -1
        t = swap_term(stocks[ia], stocks[ib], orientation*field[edge])
        assert t.amplitude == 1 and t.collar is None
        stocks[ia], stocks[ib], field[edge] = t.left, t.right, orientation*t.flux
        return tuple(stocks), tuple(field)
    base, parked = word("home"), word("reserve")
    assert move(base, home, reserve) == parked and move(parked, reserve, home) == base
    radius = 44
    words = {0: base}
    for direction in (-1, 1):
        for n in range(0, direction*radius, direction):
            a, b = ring[n % 10], ring[(n+direction) % 10]
            words[n+direction] = move(words[n], a, b)
            assert move(words[n+direction], a, b) == words[n]
    # All return words, including distinct complete flux configurations at the
    # same ten local stocks, are orthogonal. Exactly one closes the bypass.
    assert len(set(words.values())) == 2*radius+1
    closure = {n:move(w, home, reserve) for n, w in words.items() if w[0][positions[home]] == 5}
    assert sorted(closure) == list(range(-40, 41, 10))
    assert [n for n, w in closure.items() if w == parked] == [0]
    def electric(w):
        return sum(f*f for f in w[1])/18
    assert electric(base)-electric(parked) == Fraction(1, 2)
    order = range(-radius, radius+1)
    diagonal = []
    for n in order:
        w = words[n]
        changes = [move(w, a, ring[(j+1) % 10]) for j, a in enumerate(ring)]
        active = [other for other in changes if other != w]
        assert len(active) == 2
        if abs(n) != radius:
            assert set(active) == {words[n-1], words[n+1]}
        # Each active bond exchanges a vacancy and the only lower, adding a
        # half-odd-projector diagonal plus one unit of squared load difference.
        loads = [int(w[0][positions[a]] != 0) for a in ring]
        load_contrast = sum((x-y)**2 for x, y in zip(loads, loads[1:]+loads[:1], strict=True))
        assert load_contrast == 2
        diagonal.append(float(electric(w)-electric(parked)+Fraction(len(active),2)))
    identity = np.eye(len(order))
    launchers = {1:identity}
    # Two oriented rotations on the physical home-left and home-right gates.
    # They act in every winding sector sharing those two native addresses.
    left, right = identity.copy(), identity.copy()
    for winding in closure:
        j = order.index(winding)
        for operation, other, c, s in (
            (left, j-1, sqrt(65)/9, 4/9),
            (right, j+1, 7/sqrt(65), 4/sqrt(65)),
        ):
            operation[j,j] = operation[other,other] = c
            operation[other,j], operation[j,other] = s, -s
    launchers[.5] = right @ left
    np.testing.assert_allclose(launchers[.5].T @ launchers[.5], identity, atol=3e-16)
    spectra = {}
    for field_gain in (1, .5):
        diag = 1 + field_gain*(np.array(diagonal)-1)  # only the electric diagonal changes gain
        spectra[field_gain] = eigh_tridiagonal(diag, np.full(2*radius, -.5))
    return order, spectra, launchers, closure, parked


def port_probabilities(chamber, dwell, gain, field_gain=1):
    n, spectra, launchers, closure, parked = chamber
    values, basis = spectra[field_gain]
    launcher = launchers[field_gain]
    prepared = launcher[:,n.index(0)]
    initial = np.einsum("ij,i->j", basis, prepared)
    spectral = np.exp(-1j*float(dwell)*(values+2*gain))*initial
    released = np.einsum("ij,j->i", basis, spectral)
    amplitude = np.einsum("ij,i->j", launcher, released)
    # Map each returned target path to the reserve input word of its own
    # connector. These are the only paths combined by the terminal splitter.
    amplitude_by_word = {w:amplitude[n.index(j)] for j, w in closure.items()}
    far = sum(abs(v)**2 for j, v in zip(n, amplitude, strict=True) if j not in closure)/2
    result = {}
    for axis, bra in [("x", 1), ("y", -1j)]:
        result[axis] = [
            sum(abs(int(w==parked)+sign*bra*v)**2 for w,v in amplitude_by_word.items())/4
            for sign in (1, -1)
        ] + [far]
        assert abs(sum(result[axis])-1) < 1e-13
    return result, amplitude[n.index(0)]


def test_all_outcomes_and_held_signs_on_complete_field_words(chamber):
    receipt = load_record("parking.json")
    outcomes = receipt["denominator"]
    for label, gain, field_gain in (("4",4,1), ("8",8,1), ("c4",8,.5), ("c4_no_load_cost",0,.5)):
        panel = receipt["processed"][label]
        assert Fraction(panel["held"]["dwell"]) == Fraction(2,5)
        for row in [*panel["local_hands"], panel["held"]]:
            exact, winding_zero = port_probabilities(chamber, Fraction(row["dwell"]), gain, field_gain)
            for axis, numbers in exact.items():
                bins = row[axis]
                expected = [round(outcomes*p) for p in numbers[:2]]
                assert bins == [*expected, outcomes-sum(expected)]
            if label=="8" and Fraction(row["dwell"])==512:
                # The wound return survives the ternary readout but carries no
                # reference amplitude. Dropping it changes this rounded bin.
                only_unwound = abs(1-winding_zero)**2/4
                assert round(outcomes*only_unwound) != row["x"][1]
        lower, upper = panel["held_sign_forecasts"][0]
        if label == "8":
            assert lower > receipt["per_quadrature_total_error"]
        elif label == "4":
            assert upper < -receipt["per_quadrature_total_error"]
        observed = (panel["held"]["x"][0]-panel["held"]["x"][1])/outcomes
        assert lower <= observed <= upper


def test_blind_line_against_calibrated_dimer_and_perturbed_ports(chamber):
    receipt = load_record("parking.json")
    order, spectra, launchers, _, _ = chamber
    scale = receipt["denominator"]
    dimer = receipt["clock_transfer_numerator"]/scale
    clock = [2*asin(sqrt(dimer+sign*receipt["clock_probability_total_error"])) for sign in (-1,1)]
    assert clock[0] < 1 < clock[1]
    for label, gain, field_gain in (("4",4,1), ("8",8,1), ("c4",8,.5), ("c4_no_load_cost",0,.5)):
        panel = receipt["processed"][label]
        vals, vec = spectra[field_gain]
        launch = launchers[field_gain][:,order.index(0)]
        p0 = float(launch @ vec[:,0])**2
        assert p0 > .58
        if label == "c4":
            # At the printed gain the sharp-home launcher lacks the required
            # overlap. The certified real three-site opening fixes that.
            assert vec[len(vec)//2,0]**2 < .58
            np.testing.assert_allclose(launch[order.index(-1):order.index(1)+1], [4/9,7/9,4/9])
        true_line = vals[0]+2*gain
        raw_lo, raw_hi = panel["raw_clock_calibrated_gap"]
        assert raw_lo < true_line < raw_hi
        loc_lo, loc_hi = panel["target_minus_empty"]
        connector = .5*field_gain
        assert float(Fraction(panel["connector_work"])) == connector
        assert loc_lo < true_line-connector < loc_hi
        certified = panel["certified_target_in_1e_minus_8"]
        assert certified[0]*1e-8 < true_line-connector < certified[1]*1e-8
        if label == "c4":
            wrong_target = spectra[1][0][0]+2*gain-.5
            assert not loc_lo <= wrong_target <= loc_hi
        observed = panel["observed_phase_rate"]
        assert observed[0] < true_line < observed[1]
        # Both signed ports may be wrong by the full stipulated rectangle on
        # each independent copy. Neither the Ritz frequency nor its sign is
        # passed to infer_line.
        for orient in (-1, 1):
            rows = []
            for j, row in enumerate(panel["local_hands"]):
                altered = {"dwell":row["dwell"]}
                for axis, flip in (("x", 1), ("y", -1)):
                    p, m, o = row[axis]
                    change = orient*flip*(-1)**j*int(.00245*scale)
                    change = min(m,max(-p,change))
                    altered[axis] = [p+change, m-change, o]
                rows.append(altered)
            lo,hi = parking.infer_line(rows)
            assert lo < true_line < hi
        # A twofold rate error does not pass as the neutral-dimer calibration.
        wrong = sin(2*.5)**2
        assert abs(wrong-dimer) > receipt["clock_probability_total_error"]


def test_alias_and_visibility_controls():
    receipt = load_record("parking.json")
    panel = receipt["processed"]["8"]
    with pytest.raises(ValueError):
        parking.infer_line(panel["local_hands"][4:])
    # Two dyadic histories are identical if both lie outside/inside different
    # alias bands. Extra clock action or a physical band assumption is needed.
    for row in panel["local_hands"]:
        assert (32*Fraction(row["dwell"])).denominator == 1
        assert (32*Fraction(row["dwell"])).numerator % 2 == 0
    assert abs(cos(32*pi*.4)-1) > 1
    scale = receipt["denominator"]
    failed = dict(panel["local_hands"][0], x=[scale//2, scale//2, 0],
                  y=[scale//2, scale//2, 0])
    with pytest.raises(ValueError):
        parking.infer_line([failed])


def test_field_only_reference_and_release_of_confinement():
    receipt = load_record("parking.json")
    clock = receipt["time_per_sixteen_bookings"]
    for label, e in (("row02", .5), ("c4", .25)):
        rows = receipt["sharp_field_calibration"][label]
        lo, hi = parking.field_only_interval(rows, clock)
        assert lo < e < hi
        wrong = [dict(rows[0]), dict(rows[1], y_plus=receipt["denominator"]-rows[1]["y_plus"])]
        with pytest.raises(ValueError):
            parking.field_only_interval(wrong, clock)
    for panel in receipt["weakening_field_controls"]:
        L = panel["half_width"]
        width = 2*L+1
        # Count wraps edge by edge in the flat trial packet. Every complete
        # charge turn deposits three more thirds on each of ten ring links.
        mean = Fraction(0)
        for n in range(-L, L+1):
            windings = [sum(k % 10 == j for k in range(min(n, 0), max(n, 0))) for j in range(10)]
            mean += Fraction(sum(w*w for w in windings), 2*width)
        bound = Fraction(1, width) + mean*Fraction(panel["field_gain"])
        assert bound == Fraction(panel["ground_residual_upper"]) < Fraction(2, width)


def test_c4_inverse_on_wound_returns_changes_outside_probability(chamber):
    order, spectra, launchers, closure, _ = chamber
    data = load_record("parking.json")
    row = data["processed"]["c4"]["local_hands"][-1]
    dwell = int(row["dwell"])
    assert dwell == 1024
    vals, vec = spectra[.5]
    launcher = launchers[.5]
    start = launcher[:,order.index(0)]
    spectral = np.exp(-1j*dwell*vals)*np.einsum("ij,i->j", vec, start)
    released = np.einsum("ij,j->i", vec, spectral)
    recombined = np.einsum("ij,i->j", launcher, released)
    # A hypothetical resolver can limit the inverse to the zero-winding
    # word. A blind local gate on the physical home address cannot do this.
    wound = [order.index(j) for j in closure if j]
    omitted_change = (sum(abs(recombined[wound])**2)-sum(abs(released[wound])**2))/2
    assert abs(omitted_change) > .0006
    outside = sum(abs(a)**2 for n, a in zip(order, recombined, strict=True) if n not in closure)/2
    assert abs(row["x"][2]/data["denominator"]-outside) <= 1/data["denominator"]
