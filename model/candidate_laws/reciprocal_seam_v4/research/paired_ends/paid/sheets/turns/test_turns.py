"""Check individual pulse arms and the unpolarized two-sheet inference."""

from itertools import product
import json

import numpy as np
import pytest
from scipy.linalg import expm

from .... import guide
from ... import spatial
from ...packet.bank import profile
from ...read import Unresolved
from .. import Q, T, bench
from . import ATTEMPTS, XY, YZ, pair, read, source
from .__main__ import run


@pytest.fixture(scope="module")
def panels():
    return json.loads(json.dumps(run(raw=True), default=np.ndarray.tolist, allow_nan=False))


def test_drive_from_full_energies_and_control_spectra():
    for axis in range(3):
        q = Q*np.eye(3)[axis]
        ordinary = T*spatial.spatial(8, q, spatial.SLOPE)
        for change in ("common", "scalar", "flip"):
            actual = source.applied(axis, 1, change)
            np.testing.assert_allclose(np.linalg.eigvalsh(ordinary), np.linalg.eigvalsh(actual),
                                       rtol=0, atol=1e-12)
    # The same energy control supports simultaneous components as well.
    k = np.array([Q, -2*Q, 3*Q])
    vector = spatial.spatial(8, k, spatial.SLOPE)
    scalar = vector.copy()
    scalar[:16, :16] = spatial.SLOPE*np.linalg.norm(np.sin(k))*np.eye(16)
    scalar[16:, 16:] = -scalar[:16, :16]
    np.testing.assert_allclose(np.linalg.eigvalsh(vector), np.linalg.eigvalsh(scalar),
                               rtol=0, atol=1e-13)


def paths(i, j, matrices):
    paths = []
    for a, b in product((-1, 1), repeat=2):
        x, y = matrices[i, a], matrices[j, b]
        paths.extend(((a*b, y @ x), (-a*b, x @ y)))
    return paths


@pytest.mark.parametrize("side", (1, -1))
def test_128_paths_filled_reference_and_work(side):
    # Independent exponentials, direct arm sum and work on the zero pitch.
    matrices = {(i, a): expm(-3j*T*spatial.spatial(8, Q*a*np.eye(3)[i], spatial.SLOPE))
                for i, a in product(range(3), (-1, 1))}
    one, two = paths(*XY, matrices), paths(*YZ, matrices)
    rest = T*guide.matrix(8)
    values, states = np.linalg.eigh(rest)
    sea = states[:, values < 0] @ states[:, values < 0].conj().T
    pair = states[:, (side*values > 0) & (abs(values) < 1)]
    port = np.kron((np.r_[profile(8), side*profile(8)[::-1]]/np.sqrt(2))[:, None], np.eye(2))
    taps = []
    for first, last in ((one, two), (two, one)):
        taps.append([(a*b, y @ x) for (a, x), (b, y) in product(first, last)])
    assert [len(row) for row in taps] == [64, 64]
    base = 0.
    excess = 0.
    for sign, u in taps[0]+taps[1]:
        base += np.trace(port.conj().T @ u @ sea @ u.conj().T @ port).real/(2*128)
        h = u.conj().T @ rest @ u-rest
        excess += side*np.trace(pair.conj().T @ h @ pair).real/(2*128)
    # Collapse the unmeasured paths only at the terminal seat. The filled
    # zero-pitch term and the spectator pitches cancel in the sign difference.
    occupations = []
    for t in (1, -1):
        field = sum(sign*u @ pair for sign, u in taps[0])
        field += t*sum(sign*u @ pair for sign, u in taps[1])
        seats = port.conj().T @ (field/128)
        occupations.append(base+side*np.linalg.norm(seats)**2/(4*124))
    admission, scores, work = source.compare(bench.Array(), side)
    assert admission == pytest.approx(np.linalg.norm(port.conj().T @ pair)**2/(2*124))
    assert scores[-1] == pytest.approx(side*(occupations[0]-occupations[1]), abs=1e-14)
    assert work[-1] == pytest.approx(excess, abs=1e-11)
    assert scores[-1] < 0 and scores[-2] > 0


def test_exact_order_on_the_complete_zero_pitch_block():
    angles = source.turns(3, "common")
    odd = (angles[:, 1]-angles[:, 0])/2
    x, y, z = odd
    first = (y @ x-x @ y)/2
    second = (z @ y-y @ z)/2
    assert np.linalg.norm(first @ second) > .3
    assert np.linalg.norm(first @ second+second @ first) < 2e-12


def test_reads_energy_and_predicts_orders(panels):
    exact = T*float(guide.modes(8)[2][0][0])
    for name in ("common", "slow", "flip"):
        for bank in ("L", "R"):
            panel = panels[name][bank]["report"]
            assert panel["matches"] == dict(rest=True, speed=name != "slow")
            assert panel["rest"][0] <= exact <= panel["rest"][1]
            assert panel["rest"][1]-panel["rest"][0] < .001
            assert panel["speed"][0] <= spatial.SLOPE <= panel["speed"][1]
            assert panel["held"] == [True]+[name != "slow"]*3
            assert panel["order_change"] and panel["opposite"]
    for bank in ("L", "R"):
        assert panels["scalar"][bank]["report"]["unresolved"] == "No resolved odd motion"


def test_reversal_control_and_bad_records(panels):
    data = np.array(panels["common"]["R"]["data"]["counts"])
    base = read.infer(data)
    data[-1] = data[-2]
    control = read.infer(data)
    np.testing.assert_array_equal(control["rest"], base["rest"])
    assert not control["order_change"] and not control["held"][-1]
    with pytest.raises(ValueError):
        read.infer(data[:-1])
    data[2, 0] -= 1
    with pytest.raises(ValueError):
        read.infer(data)
    data[2] = [ATTEMPTS, 0, 0]
    with pytest.raises(Unresolved):
        read.infer(data)


@pytest.mark.parametrize("bank,thirds", (("L", -3), ("R", 3)))
def test_joint_charge_exchange_and_turns(panels, bank, thirds):
    observed = panels["pair"][bank]
    panel = observed["report"]
    assert panel["exchange"] and panel["same_order_signal"] and not panel["marked"]
    assert all(lo <= thirds <= hi and hi-lo < .001 for lo, hi in panel["charge"])
    assert all(hi < 0 for lo, hi in panel["reverse"])
    changed = np.array(observed["rows"])
    changed[0, 2:] = changed[0, 2:][[1, 0, 3, 2]]
    counts = panels["common"][bank]["data"]["counts"]
    check = pair.infer(changed, counts)
    assert check["exchange"] and not check["same_order_signal"]
    changed[0, 0] += 1
    with pytest.raises(ValueError):
        pair.infer(changed, counts)


def test_unresolved_labels_and_a_which_source_mark():
    # From the difference of the two singly occupied outcomes of a
    # balanced mixing, the coincidence is (1 + squared overlap)/2.
    for matched in (False, True):
        assert pair.splitter(matched) == pytest.approx((1+int(matched))/2)
    # Distinct unobserved marks occupy orthogonal slots even at equal spin.
    u = np.kron(np.array([[1., 1.], [1., -1.]])/np.sqrt(2), np.eye(4))
    probability = sum(abs(np.linalg.det(u[[i, j]][:, [0, 5]]))**2
                      for i in range(4) for j in range(4, 8))
    assert probability == pytest.approx(.5)
