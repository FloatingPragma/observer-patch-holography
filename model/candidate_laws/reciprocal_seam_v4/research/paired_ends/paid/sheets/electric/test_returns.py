"""Check the charged returns against full projectors and independent offers."""

from copy import deepcopy
import json

import numpy as np
import pytest

from ... import spatial
from ...packet.bank import profile
from ...read import Unresolved, intersects
from .. import ORIGIN, Q, T, bench
from . import recoil, returns as det


@pytest.mark.parametrize("word,change", ((ORIGIN, "common"), (det.XX, "common"), (det.Y, "slow")))
@pytest.mark.parametrize("side", (1, -1))
def test_full_spin_projectors_and_funded_offers(word, change, side):
    array = bench.Array(fee=-.055)
    h, tap, offers = det.port(array, word, change)
    pitch = Q*np.array(word[:2])
    p = (pitch @ array.shift+2*np.pi*np.arange(array.period))/array.period
    full = []
    for z in p:
        matrix = spatial.spatial(8, [*pitch, z], spatial.SLOPE)
        if change == "slow":
            matrix -= .1*spatial.SLOPE*np.sin(z)*np.diag(np.tile([1, -1], 16)
                                                       *np.repeat([1, -1], 16))
        full.append(T*matrix)
    prices, modes = np.linalg.eigh(full)
    seat = np.zeros(32)
    seat[0] = 1
    diagonal = abs(seat @ modes.conj())**2/len(p)
    # Compare the response to a complex waiting factor, without sorting
    # or choosing an eigenvector in a degenerate subspace.
    for sign in (-1, 1):
        a = np.sum(diagonal*(sign*prices > 0)*np.exp(1.7j*prices))
        b = np.sum(tap*(sign*h > 0)*np.exp(1.7j*h))
        assert abs(a-b) < 1e-12
    for spin in (0, 1):
        w = profile(8)
        source = np.kron(np.r_[w, side*w[::-1]]/np.sqrt(2), np.eye(2)[spin])
        participation = (modes.conj().transpose(0, 2, 1) @ source)/np.sqrt(len(p))
        weight = abs(participation)**2
        cost = side*(prices+array.fee)
        available = side*prices > 0
        gate = available & (cost > 0) & (cost < 1)
        accepted = np.sum(weight[gate])
        delivered = (modes @ (participation*gate)[..., None]).sum(axis=0).ravel()
        detected = abs(np.vdot(seat, delivered))**2/(len(p)*accepted)
        offer = offers[side, spin]
        assert accepted == pytest.approx(offer.admission, abs=1e-13)
        assert detected == pytest.approx(offer.overlap, abs=1e-13)
        assert np.sum((cost*weight)[gate])/accepted == pytest.approx(offer.debit, abs=1e-12)
        # Exchanging an occupied seat with an outside one replaces the
        # row and column of its covariance. Take the energy trace directly.
        before = np.sum(weight[prices < 0])
        value = np.sum((prices+array.fee)*weight)
        old = np.sum(((prices+array.fee)*weight)[prices < 0])
        total = ((side+1)/2+before)*value-2*old
        assert offer.total == pytest.approx(total, abs=2e-11)


def test_reflection_moves_to_the_occupied_destination_only_for_the_other_spin():
    a = bench.Array()
    ports = [det.port(a, w, "common") for w in (ORIGIN, det.X)]
    for s in (-1, 1):
        for spin in (0, 1):
            h, full, empty, _ = det.prepare(ports, [(1, s, 0), (0, s, spin)])
            gain, prob = det.outgoing(h, full, empty)
            moving, waiting = ports[1][2][s, 0], ports[0][2][s, 0]
            assert prob.sum() == pytest.approx(spin*waiting.overlap*moving.overlap, abs=1e-14)
            if prob.sum() > 0:
                assert gain[prob.argmax()] == pytest.approx(moving.debit-waiting.debit)
    with pytest.raises(ValueError):
        det.prepare(ports, [(1, 1, 0), (1, 1, 0)])


@pytest.fixture(scope="module")
def panels():
    return json.loads(json.dumps(recoil.run(raw=True), default=np.ndarray.tolist,
                                 allow_nan=False))


def test_same_sign_returns_and_reserved_annihilation(panels):
    for name, result in panels.items():
        h = spatial.spatial(8, [0, 0, 0], spatial.SLOPE)
        price = T*np.min(abs(np.linalg.eigvalsh(h)))*(.75 if name == "weaker" else 1)
        v = spatial.SLOPE*(.9 if name == "slow" else 1)
        for bank in ("L", "R"):
            panel = result[bank]["report"]
            assert panel["axes"] and panel["pair_pass"] and panel["moving_pass"]
            assert panel["control_pass"] and panel["dark"][1] < 2e-11
            assert panel["isotropic"] == (name != "slow")
            for key, x in (("normal", v), ("rest", price), ("lateral", spatial.SLOPE),
                           ("pair", 2*price), ("y", price)):
                assert intersects(panel[key], [x, x])
            assert panel["rest"][1]-panel["rest"][0] < .0006
    assert panels["common"]["L"]["data"] != panels["common"]["R"]["data"]
    assert panels["fee"]["L"]["report"]["rest"] == panels["common"]["L"]["report"]["rest"]


def test_fit_without_pair_and_reject_tampering(panels):
    bank = panels["common"]["R"]
    data = deepcopy(bank["data"])
    blind = {k: v for k, v in data.items() if k.startswith("x")}
    np.testing.assert_array_equal(recoil.fit(blind)["rest"], bank["report"]["rest"])
    for row in data["annihilation"]["returns"]:
        row[0] += 256
    assert not recoil.verify(data, bank["survey"])["pair_pass"]
    data["x_blocked"] = {**data["x_other"]}
    assert not recoil.verify(data, bank["survey"])["control_pass"]
    data["x"]["idle"] += 1
    with pytest.raises(ValueError):
        recoil.fit(data)
    with pytest.raises(Unresolved):
        recoil.doubled(np.array([1., 1.]), np.array([4., 4.]))
