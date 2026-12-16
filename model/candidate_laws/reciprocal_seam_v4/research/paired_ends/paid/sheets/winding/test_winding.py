"""Check individual tap weights, full matrices and the separate bank fits."""

from copy import deepcopy
import json

import numpy as np
import pytest
from scipy.optimize import brentq

from .... import guide
from ... import spatial
from ...read import Unresolved, intersects
from .. import Q, T, bench
from . import PHASES, TRIALS, read, source
from .__main__ import run


@pytest.fixture(scope="module")
def panels():
    return json.loads(json.dumps(run(raw=True), default=np.ndarray.tolist, allow_nan=False))


@pytest.mark.parametrize("index,word,phase,w,change", (
    (0, (0, 0), 0, -.125, "common"),
    (37, (1, 0), 0, 0., "slow"),
    (68, (0, 1), 0, 0., "flip"),
    (23, (0, 0), -1j, .0625, "common"),
))
def test_switch_costs_and_log_from_all_seats(index, word, phase, w, change):
    a = bench.Array()
    twist = PHASES[index]+Q*np.dot(a.shift, word)
    p = (twist+2*np.pi*np.arange(a.period))/a.period
    z = np.arcsin(np.sin(p)*{"slow": .9, "flip": -1, "common": 1}[change])
    kinetic = np.diag(np.repeat([1., -1], 16))
    vertex = np.kron(np.eye(16), guide.SPIN[2])
    blocks = []
    for u, t in zip(p, z, strict=True):
        base = spatial.spatial(8, [Q*word[0], Q*word[1], u], spatial.SLOPE)
        blocks.append(base+spatial.SLOPE*(np.sin(t)-np.sin(u))*kinetic @ vertex)
    eigen, modes = np.linalg.eigh(T*np.array(blocks))
    positions = np.ones(a.period)
    if phase:
        positions = abs(1+phase*np.exp(1j*a.separation*p))**2/2
    weights = positions[:, None, None]*abs(modes)**2/a.period
    np.testing.assert_allclose(weights.sum(axis=(0, 2)), 1, atol=1e-13, rtol=0)
    # Calculate on each seat before averaging signs and read the finite pointer
    # by quadrature independently of the moment expansion.
    debit, neutral, signed, log_sum = 0., 0., 0., 0.
    nodes, amounts = np.polynomial.legendre.leggauss(20)
    amounts *= np.cos(np.pi*nodes/2)**2
    logs = np.log(abs(eigen[:, :, None]+a.fee-w+bench.WIDTH*nodes)) @ amounts
    for side in (-1, 1):
        yes = weights*(side*eigen[:, None, :] > 0)
        no = weights-yes
        accepted = yes.sum(axis=(0, 2))
        addition = (yes*abs(eigen[:, None, :])).sum(axis=(0, 2))
        opposite = (no*abs(eigen[:, None, :])).sum(axis=(0, 2))
        neutral += np.mean((1-accepted)*addition+accepted*opposite)/2
        debit += np.mean(addition+accepted*side*a.fee)/2
        signed += accepted.mean()/2
        log_sum += (yes*logs[:, None, :]).sum(axis=(0, 2)).mean()/2
    score, work = source.score(a, source.spectra(a, word, change), w, phase)
    np.testing.assert_allclose([signed, log_sum/signed, debit, neutral],
                               [.5, score[index], work[index]/2, work[index]/2],
                               atol=4e-12, rtol=0)


@pytest.mark.parametrize("array,change,word,offset", (
    (bench.Array(), "common", (0, 0), 0.),
    (bench.Array(), "slow", (1, 0), 0.),
    (bench.Array(coupling=.75, fee=-.09), "common", (0, 0), .125),
))
def test_winding_against_imaginary_pitch(array, change, word, offset):
    v = spatial.SLOPE*(.9 if change == "slow" else 1)
    pitch = Q*np.array(word)
    def gap(k):
        d = 1+((1-np.cosh(k))**2+sum((1-np.cos(pitch))**2))/2
        block = d*np.eye(8)-2*np.eye(8, k=-1)
        low = min(abs(np.linalg.eigvalsh(block[:, ::-1])))
        return ((low*T*guide.RATE*array.coupling/4)**2
                +(spatial.SLOPE*T)**2*sum(np.sin(pitch)**2)
                -(v*T*np.sinh(k))**2-(offset-array.fee)**2)
    root = brentq(gap, .00053, .006, xtol=1e-16)
    values, _ = source.score(array, source.spectra(array, word, change), offset)
    for n in (1, 2, 3):
        length = n*array.period
        actual = np.mean(np.exp(-1j*n*np.array(PHASES))*values)
        phase = n*np.dot(pitch, array.shift)
        predicted = -np.exp(-length*root+1j*phase)/(16*length)
        assert abs(actual-predicted) < read.SYSTEMATIC


def test_independent_estimates_and_controls(panels):
    exact = T*float(guide.modes(8)[2][0][0])
    for name, scenario in panels.items():
        for bank, panel in scenario["report"].items():
            m = exact*(.75 if name == "weaker" else 1)
            mu = -.09 if name == "weaker" else .09
            v = spatial.SLOPE*(.9 if name == "slow" else 1)
            direct = m+mu*(1 if bank == "L" else -1)
            assert panel["multiplicity"] == 2
            for key, x in (("speed", v), ("rest", m), ("fee", mu), ("compton", T*v/m)):
                assert panel[key][0] <= x <= panel[key][1]
            assert panel["rest"][1]-panel["rest"][0] < .006
            check = panel["check"]
            assert check["geometry"] and check["debit"] and intersects(check["direct"], [direct]*2)
            assert check["speed"] == (name != "slow")
            assert panel["isotropic"] == [name != "slow"]*2
            assert all(panel["third"]) and panel["reserve"] and panel["farther"]
            assert panel["period"] == (132 if name == "other" else 124)
            assert panel["shift"] == ([-57, 33] if name == "other" else [51, -34])
            assert panel["separation"] == (92 if name == "other" else 47)
    assert panels["common"]["records"]["L"] != panels["common"]["records"]["R"]


def test_holdout_and_count_guards(panels):
    records = deepcopy(panels["common"]["records"]["L"])
    baseline = read.infer(records)
    records["check"] = records["fit"][0]
    records.pop("direct")
    records.pop("colour")
    altered = read.infer(records)
    assert not altered["reserve"]
    np.testing.assert_array_equal(altered["rest"], baseline["rest"])
    data = records["fit"][1]
    with pytest.raises(ValueError):
        read.decode(data[:-1])
    with pytest.raises(ValueError):
        read.decode(np.array(data, float))
    data[0][:3] = [TRIALS, 0, 0]
    with pytest.raises(Unresolved):
        read.decode(data)
    data[0][1] = 1
    with pytest.raises(ValueError):
        read.decode(data)
    data[0] = data[1].copy()
    data[0][3] = 0
    with pytest.raises(Unresolved):
        read.decode(data)


def test_period_ambiguity_and_meter_range():
    a = bench.Array()
    with pytest.raises(ValueError, match="gap"):
        source.score(a, source.spectra(a, (0, 0), "common"), 1.)
    with pytest.raises(ValueError, match="meter"):
        source.pointer(np.array([1/256]))
    with pytest.raises(Unresolved):
        read.registration((np.zeros(len(PHASES)), TRIALS))
    values = source.spectra(a, (1, 0), "common")
    flip = source.spectra(a, (1, 0), "flip")
    np.testing.assert_array_equal(values[1], flip[1])
