"""Directly sum physical delays and reconstruct the held terminal observations."""

import json

import numpy as np
from scipy.linalg import expm

from . import remote_work as lab

DATA = json.loads(lab.OUT.read_text())


def test_replay_and_stability():
    lab.verify(lab.read())
    z, predict, _, _, _, _, _ = lab.instrument()
    s = np.linalg.svd(z, compute_uv=False)
    assert min(s) > 0.0183
    decoder = np.array(DATA["decoder"]) / lab.UNIT
    assert max(np.sum(abs(decoder[:, 1:]), axis=1)) < 27
    assert np.max(abs(decoder @ z - predict)) < 1e-8
    for item in DATA["settings"]:
        raw = np.diff(np.array(item["receiver"]) / lab.UNIT, axis=1).ravel()
        result = decoder @ np.r_[1, raw[:-2]]
        assert (
            np.max(abs(result - item["work_switch_and_held"] / np.float64(lab.UNIT)))
            < 5e-8
        )
        assert np.max(abs(result[-2:] - raw[-2:])) < 5e-8


def test_each_stop_carries_information_about_the_mean():
    z, predict, *_ = lab.instrument()
    for i in range(6):
        retained = np.delete(z, [2 * i + 1, 2 * i + 2], axis=0)
        _, s, vh = np.linalg.svd(retained)
        assert min(s) > 0.0046
        v = vh[-1]
        p, q = np.maximum(v, 0), np.maximum(-v, 0)
        p, q = p / p.sum(), q / q.sum()
        assert max(abs(retained @ (p - q))) < 1e-12
        assert abs(predict[0] @ (p - q)) > 0.042


def chart():
    # A sharp colour at 919 gives no field. Moving it away changes the donor
    # link and, for either outer leaf, the link on which it exits the centre.
    words = DATA["words"]
    colour = [w.index(1) for w in words]
    square = np.array([1, 0, 2, 2])[colour]
    prices = []
    operators = []
    for j in [2, 3, 1]:
        swap = []
        for w in words:
            v = w.copy()
            v[0], v[j] = v[j], v[0]
            swap.append(words.index(v))
        h = np.diag(square / 108) + np.pi / 4 * (np.eye(12) - np.eye(12)[swap])
        prices.append(h)
        operators.append(expm(-1j * h))
    return np.array(words), np.array(prices), np.array(operators)


def stationary(inputs, turns):
    a, b, c = turns
    sweep = c @ b @ a
    factors = np.linalg.eigvals(sweep)
    delays = lab.delays(factors)
    assert len(delays) - 1 == 2614
    assert min(delays) >= 0 and abs(delays.sum() - 1) < 1e-12
    # Every item receives the same delay distribution on independent trials.
    rho = 0j * inputs
    v = inputs.copy()
    for prob in delays:
        rho += prob * v
        v = sweep @ v @ sweep.conj().T
    assert np.max(abs(sweep @ rho @ sweep.conj().T - rho)) < 1e-12
    return rho


def direct(words, turns, rho, phase):
    mark = np.diag(np.exp(1j * phase * (words[:, 2] == 4)))
    v = mark @ rho @ mark.conj().T
    ans = []
    for n in range(1, 21):
        gate = turns[(n - 1) % 3]
        v = gate @ v @ gate.conj().T
        if n in lab.TIMES:
            q = np.diagonal(v, axis1=1, axis2=2).real
            ans.append(q @ np.array([words[:, 3] == k for k in (1, 4)]).T)
    return np.array(ans).transpose(1, 0, 2)


def test_finite_sharp_launch_and_receiver():
    words, h, turns = chart()
    assert DATA["sites"] == [917, 919, 925, 950]
    launch = np.array([np.diag(row) for row in DATA["recipes"]]) / lab.DRAW
    rho = stationary(launch, turns)
    work = []
    v = rho
    for j in range(3):
        work.append(np.trace(h[j] @ v, axis1=1, axis2=2).real)
        p = np.diagonal(v, axis1=1, axis2=2).real
        for kind in (1, 4):
            local = p @ (words == kind)
            assert abs(local[1::2] - local[::2]).max() < 1e-10
        v = turns[j] @ v @ turns[j].conj().T
    work = np.array(work)
    assert np.ptp(work, axis=0).max() < 1e-10
    assert (work[:, 1] - work[:, 0]).min() > 0.005708
    assert abs(work[:, 3] - work[:, 2]).max() < 1e-10
    for s, sign in enumerate([-1, 1]):
        expected = (
            np.array([x["receiver"] for x in DATA["settings"]])[:, :, s, :] / lab.UNIT
        )
        measured = direct(words, turns, rho, sign * np.pi / 2)
        assert abs(measured - expected).max() < 1e-9
        # Test a changed law with a uniform price shift per count.
        bumped = direct(words, turns * np.exp(-0.237j), rho, sign * np.pi / 2)
        assert abs(measured - bumped).max() < 1e-12

    def response(v, angle):
        return direct(words, turns, v, angle) - direct(words, turns, v, -angle)

    full = response(rho, np.pi / 2)
    assert abs(response(rho, 0.2) / np.sin(0.2) - full).max() < 1e-12
    assert abs(response(rho, 0)).max() == 0
    assert full[3, 0, 1] - full[2, 0, 1] > 0.00264
    # With no wait the pulse is invisible, even at the withheld stop.
    assert abs(response(launch, np.pi / 2)).max() < 1e-14
    prepared = launch
    sharp = []
    for j in range(3):
        sharp.append(np.trace(h[j] @ prepared, axis1=1, axis2=2).real)
        prepared = turns[j] @ prepared @ turns[j].conj().T
    assert sharp[2][2] - sharp[0][2] < -0.157
    # A fixed one-sweep delay produces a false prediction for the held signal.
    early = response(prepared, np.pi / 2).reshape(4, -1)
    forecast = (
        np.c_[np.ones(4), early[:, :-2]] @ (np.array(DATA["decoder"]) / lab.UNIT).T
    )
    assert abs(forecast[:, 2:] - early[:, -2:]).max() > 0.23
