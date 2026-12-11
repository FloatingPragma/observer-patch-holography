from copy import deepcopy
from fractions import Fraction
import json
from math import asin, cos, exp, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

from . import tilt


def projectors():
    """Each native forward/backward complete-word pair makes one odd projector."""
    words = json.loads((tilt.HERE/"words.json").read_text())
    assert tilt.flight.instruments(words)["balanced"] == [Fraction(0)]*6
    out=[]
    for i,edge in enumerate(words["balanced"]["crossings"]):
        assert edge["forward"]["owners"] == list(tilt.display.PATH[i:i+2])
        assert edge["backward"]["owners"] == edge["forward"]["owners"][::-1]
        swap = np.eye(6)
        swap[i,i] = swap[i+1,i+1] = 0
        swap[i,i+1] = edge["backward"]["amplitude_halves"]/2
        swap[i+1,i] = edge["forward"]["amplitude_halves"]/2
        out.append((np.eye(6)-swap)/2)
    return out


def test_preparation_true_local_projector_phase_and_continuous_bands():
    edges = projectors()
    uniform = np.eye(6,dtype=complex)[tilt.display.LAUNCH]
    # The five gates are ordered. Untouched addresses keep their phases.
    for source,target,num,den in tilt.SPLITS:
        theta = 2*asin(sqrt(num/den))
        uniform = expm(-1j*theta*edges[min(source,target)])@uniform
        uniform[[source,target]] *= np.exp(.5j*theta)
        uniform[target] *= -1j
    np.testing.assert_allclose(uniform,np.ones(6)/sqrt(6),atol=2e-15)
    np.testing.assert_allclose(uniform,tilt.uniform_launch(),atol=2e-15)
    x = np.diag(np.arange(6))
    for j in (1.,.5):
        h = sum(edges)*j
        np.testing.assert_allclose(h@uniform,0.,atol=4e-16)
        velocity = 1j*(h@x-x@h)
        for q in (0.,1e-3,-.153,.71,1.36,-1.36,pi,2.7):
            after = np.exp(1j*q*np.arange(6))*uniform
            work = np.vdot(after,h@after).real-np.vdot(uniform,h@uniform).real
            current = np.vdot(after,velocity@after).real
            assert abs(work-5*j*(1-cos(q))/6) < 2e-15
            assert abs(current-5*j*sin(q)/6) < 2e-15


def test_counted_timed_rotations_and_unpaired_endpoints():
    edges = projectors()
    # Complex, nonuniform launch stresses signs, the unmatched addresses
    # and the initial imbalance term of the Y/Z rotation.
    trial = np.array([.3,.51j,-.19+.23j,.1,-.35j,.65])
    trial /= np.linalg.norm(trial)
    for parity in (0,1):
        for j in (1.,.5):
            h = j*sum(edges[parity::2])
            for t in (0.,.6,2.1):
                propagated = expm(-1j*t*h)@trial
                z = tilt.address_law(trial,"z",np.exp(1j*t*j))[parity]
                np.testing.assert_allclose(z,abs(propagated)**2/2,atol=1e-15)
                y = tilt.address_law(trial,"y",np.exp(1j*t*j))[parity]
                expected_y = tilt.address_law(propagated,"y",1.)[parity]
                np.testing.assert_allclose(y,expected_y,atol=1e-15)
            wave = (1-np.exp((-1+1j*j)*tilt.CAP))/(1-1j*j)
            for phase_fn,component in ((sin,wave.imag),(cos,wave.real)):
                integral,_ = quad(lambda t: exp(-t)*phase_fn(j*t),0.,tilt.CAP)
                assert abs(integral-component) < 5e-14


def test_full_tape_calibrations_and_discriminating_tilt_controls():
    receipt = json.loads((tilt.HERE/"tilt.json").read_text())
    clock = receipt["neutral_duration"]
    for law,exact_slope in (("printed",5/6),("changed_charged_exchange",5/12)):
        plate = receipt["plates"][law]
        assert tilt.calibrated_pulses(plate["pulse_calibrations"]) and plate["pulses_agree"]
        wrong_area = deepcopy(plate["pulse_calibrations"])
        wrong_area[0]["transfers"][0] = 0
        assert not tilt.calibrated_pulses(wrong_area)
        # Re-reading the counts uses only the reciprocal clock and port tapes.
        scale = tilt.measure(plate["counters"],clock,tilt.SHOTS)
        for key in ("training","held"):
            assert scale[key]["susceptibility"][0] < exact_slope < scale[key]["susceptibility"][1]
            assert scale[key]["inverse_susceptibility"][0] < 1/exact_slope < scale[key]["inverse_susceptibility"][1]
            assert scale[key]["comparison"] == "overlap"
        assert scale["held"]["work_comparison"] == scale["held"]["velocity_comparison"] == "overlap"
        for rows in plate["counters"]["pairs"]:
            for row in rows:
                for bank in row.values():
                    all_counts = sum(np.array(v) for v in bank.values())
                    assert all_counts.shape == (4,2,6) and all_counts.sum()==tilt.SHOTS
                    assert np.all(all_counts.sum(axis=(1,2))>0)
                    assert all_counts[:,1,0].sum()>0 and all_counts[:,1,-1].sum()>0
        # Identical orientations cancel; the scale should retain an unresolved reading.
        null = deepcopy(plate["counters"])
        null["pairs"][0][1] = null["pairs"][0][0]
        assert tilt.measure(null,clock,tilt.SHOTS)["status"]=="unresolved bond rotation"
