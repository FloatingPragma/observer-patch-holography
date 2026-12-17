"""Check the transfer against larger propagators and adversarial encodings."""

from dataclasses import replace
from itertools import combinations_with_replacement

import numpy as np
import pytest
from scipy.linalg import expm

from ..joint_price import bath, ground, turns
from . import controls, flight, reading, records, rest


def test_residual_and_propagation_with_every_omission_visible():
    # Ignore one whole frequency and retain only two quanta in the first.
    b = bath.Booking(np.array([.5, .82]), np.array([[0], [1]]), np.array([.2, .22]),
                     np.array([[-.13, .13], [.02, -.02]]), np.array([[1, 0]]))
    tiny = ground.solve(b, 1, 2)
    q = np.array([[.8, .6], [.6, -.8]])
    reduced = flight.Contact(replace(tiny, frame=q[:, :1]))
    ops, _ = ground.lowering(2, 5)
    full = ground.matrix(b, bath.G, q, ops).toarray()
    words = [w for k in range(6) for w in combinations_with_replacement(range(2), k)]
    keep = [words.index((0,)*n) for n in range(3)]
    embed = np.kron(np.eye(2), np.eye(len(words))[:, keep])
    rng = np.random.default_rng(92)
    x = rng.normal(size=(2, 3))+1j*rng.normal(size=(2, 3))
    x /= np.linalg.norm(x)
    large = embed @ x.ravel()
    missing = full @ large-embed @ (reduced.matrix @ x.ravel())
    assert abs(np.linalg.norm(missing)-reduced.leak(x)) < 1e-14
    for degree in (2, 14):
        out = reduced.count(flight.Wave(x, 0.), degree=degree)
        direct = expm(-1j*full) @ large
        assert np.linalg.norm(direct-embed @ out.state.ravel()) <= out.error


def test_two_leg_work_and_correlations_with_full_matrices():
    rng = np.random.default_rng(611)
    link, _ = np.linalg.qr(rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)))
    chart, exchange, _ = turns.doublet(link)
    # Different field Hamiltonians at the two receivers, with no common eigenbasis.
    field = np.zeros((4, 4))
    field[:2, :2] = [[.1, .2], [.2, .4]]
    field[2:, 2:] = [[.4, -.1], [-.1, .3]]
    z = np.diag([-1, 1])

    def label_blind(x):
        # Reorder the local field blocks to (place, label, oscillator).
        matrix = np.kron(x, np.eye(2)).reshape((2,)*6)
        return matrix.transpose(0, 2, 1, 3, 5, 4).reshape(8, 8)

    op = label_blind(field)+bath.G*np.kron(np.eye(4)-exchange, np.eye(2))
    plain = label_blind(field+bath.G*np.kron(np.eye(2)-np.eye(2)[::-1], np.eye(2)))
    g = np.kron(chart, np.eye(2))
    np.testing.assert_allclose(op @ g, g @ plain, atol=1e-14)
    before = expm(-1j*op) @ np.eye(8)[:, 0]
    after = np.kron(z, np.eye(4)) @ before
    cost = np.vdot(after, op @ after)-np.vdot(before, op @ before)
    signed = np.kron(exchange, np.eye(2))
    np.testing.assert_allclose(cost, 2*bath.G*np.vdot(before, signed @ before), atol=1e-14)
    a = records.responses(link)
    np.testing.assert_allclose(a.T @ a, np.eye(3), atol=1e-14)
    np.testing.assert_allclose(records.frame(a), a, atol=1e-14)
    assert np.linalg.det(records.frame(-a)) > .99999


def test_copy_limit_and_complementarity_are_both_sharp():
    root, tip = controls.answers()
    np.testing.assert_allclose(root.T @ tip, .5*np.eye(2), atol=1e-15)
    clone = (root+tip)[:, 0]/np.sqrt(3)
    for slot in (root, tip):
        assert abs(np.linalg.norm(slot.T @ clone)**2-.75) < 1e-15
    np.testing.assert_allclose(controls.limits(), [1.5, np.sqrt(3)], atol=1e-14)
    # Arbitrary charge-dependent correlations with an additional spectator.
    rng = np.random.default_rng(511)
    q = np.kron(np.diag([1, 0]), root @ root.T)+np.kron(np.diag([0, 1]), tip @ tip.T)
    for _ in range(6):
        w = rng.normal(size=(4, 4))+1j*rng.normal(size=(4, 4))
        w /= np.linalg.norm(w, 2)
        off = np.kron([[0, 1], [0, 0]], np.kron(np.eye(8), w))
        witness = 2*np.kron(q, np.eye(4))-np.eye(64)+off+off.conj().T
        assert np.linalg.eigvalsh(witness)[-1] < np.sqrt(3)+1e-13


def test_two_local_memories_exchanged_with_the_charge_match_every_branch():
    rng = np.random.default_rng(719)
    for _ in range(5):
        link, _ = np.linalg.qr(rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)))
        flip, embed = controls.locked(link)
        exchange = turns.doublet(link)[1]
        np.testing.assert_allclose(flip @ flip, np.eye(8), atol=1e-14)
        np.testing.assert_allclose(flip @ embed, embed @ exchange, atol=1e-14)
        for i in range(2):
            proj = np.diag(np.eye(2)[i])
            for axis in records.PAULI:
                local = np.kron(axis, np.eye(2)) if i == 0 else np.kron(np.eye(2), axis)
                np.testing.assert_allclose(np.kron(proj, local) @ embed,
                                           embed @ np.kron(proj, axis), atol=1e-14)


def test_disjoint_counts_and_every_miss():
    raw = dict(end=[[32768, 32768, 32768, 32768, 32768], [32768, 32768, 32768, 32768, 0]],
               cut=[65536, 65536, 32768, 32768, 32768, 32768])
    assert records.scores(raw) == dict(home=.5, cut=2-records.LIMIT)
    raw["cut"] = [65536, 65536, 0, 0, 0, 0]
    assert records.scores(raw)["cut"] == -records.LIMIT
    raw["end"][1][0] -= 1
    with pytest.raises(ValueError):
        records.scores(raw)


def test_both_purchases_and_the_reserved_contact():
    result = reading.compare()
    parallel = result["separate"]
    np.testing.assert_allclose(parallel["requested"], [1., 1.], atol=1e-14)
    np.testing.assert_allclose([parallel["split"], parallel["launch"], parallel["phase_work"]],
                               [.5, bath.G, 0.], atol=1e-14)
    for case in result["contacts"]:
        row = case["standard"]
        lo, hi = row["mark"]
        t, r = row["arrivals"]
        assert row["purchase"]["success_floor"] > .989
        assert min(case["lower"]) > .405
        assert sum(case["lower"]) > 1.5*hi
        assert min(t, r)-row["radius"] > .99*hi
        assert row["radius"] < .000033 and row["first_radius"] < .000033
        assert row["mark_work"][0]-row["mark_work"][1] > .7836
        assert row["phase_work"][0]-row["phase_work"][1] > .0095
        assert .499 < row["dephased_tip"]/lo < .501
        slow = case["half_rate"]
        for setting in (row, slow):
            probe = setting["weak"]
            inference = probe["inference"]
            a, b = inference["cost"]
            assert inference["inferred_floor"] < probe["phase_work"]
            assert a < probe["phase_work"]-probe["work_error"]
            assert probe["phase_work"]+probe["work_error"] < b < setting["purchase"]["price"][0]
            assert probe["radius"] < .000095
        assert row["weak"]["inference"]["cut_floor"] > .12
        assert slow["weak"]["inference"]["cut_floor"] < 0
        assert slow["weak"]["contrast"]+.002 < np.sqrt(3)-1
        assert sum(slow["arrivals"])+2*slow["radius"] < 1.5*slow["mark"][0]
        # An independently routed neutral tag succeeds at the terminal but
        # only meets the charge half the time on the first stop.
        assert (t+r)*min(parallel["requested"]) > 1.5*hi
        assert 2*hi*.5-lo+t+r-lo < np.sqrt(3)*lo
        for key, width in zip(("home", "cut"), result["count_errors"], strict=True):
            assert case["signs"]["prediction"][key+"_floor"] > width
            assert case["signs"]["scores"][key] > width
        assert case["signs"]["access_floor"] > .8


def test_unmarked_derivative_and_price_with_many_excited_lines():
    rng = np.random.default_rng(128)
    for _ in range(12):
        x = rng.normal(size=(8, 8))
        h = x+x.T
        e, v = np.linalg.eigh(h)
        psi = v[:, 0]
        root = np.r_[np.ones(4), np.zeros(4)]
        first = flight.Wave((expm(-1j*h) @ (root*psi)).reshape(2, 4), 0.)
        p = (v.T @ (root*psi))**2
        gaps = e-e[0]
        signal = 4*p @ np.sin(gaps)
        for angle in (.0005, rest.ANGLE, .51):
            tip = []
            for phase in (-angle, angle):
                kicked = psi*np.exp(1j*phase*root)
                out = expm(-1j*h) @ kicked
                tip.append(np.linalg.norm(out[4:])**2)
                ideal = np.exp(-1j*e[0])*psi[4:]+np.expm1(1j*phase)*first.state[1]
                np.testing.assert_allclose(ideal, out[4:], atol=1e-14)
                work = np.vdot(kicked, h @ kicked).real-e[0]
                assert abs(work-4*np.sin(phase/2)**2*(p @ gaps)) < 3e-14
                assert work+1e-14 >= rest.price_floor(abs(signal), abs(np.sin(angle)))
            assert abs(tip[0]-tip[1]-np.sin(angle)*signal) < 1e-14
            assert abs(rest.calibration(-angle)-rest.calibration(angle)-np.sin(angle)) < 1e-14
