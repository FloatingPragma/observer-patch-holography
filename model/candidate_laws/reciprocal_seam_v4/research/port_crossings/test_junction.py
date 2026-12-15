"""All inputs including remote factors, the controller and the alternate junctions."""

from itertools import permutations

import numpy as np
import pytest

from ..port_motion import handover, ports
from . import experiment, forecast, junction, payment, transport

I = transport.IDENTITY


@pytest.mark.parametrize("q", [-3, -2, 0, 1, 3])
def test_two_histories_as_operators(q):
    gates = transport.turns(ports.links(q))
    for f in transport.frames():
        for a, b in permutations(f, 2):
            cross, back = experiment.alternatives(gates, (a, b))
            assert cross.moved and not back.moved
            for path, sign in ((back, 1), (cross, (-1)**q)):
                assert np.linalg.norm(path.first-sign*np.eye(24)) < 1e-10
                assert np.linalg.norm(path.second-np.eye(24)) < 1e-10
            # All legal one-step moves and their reverses, including spectator spokes.
            for bits in range(8):
                full = {s for j, s in enumerate("ABC") if bits >> j & 1}
                for s in "ABC":
                    axes = (I, a, b)
                    word = junction.booking(full, s, axes)
                    inv = junction.booking(full ^ {s}, s, axes)
                    expected = (-1)**q if s == "B" and "C" in full else 1
                    u = np.eye(24)
                    for turn in word:
                        u = gates[turn] @ u
                    assert np.linalg.norm(u-expected*np.eye(24)) < 1e-10
                    for turn in inv:
                        u = gates[turn] @ u
                    assert np.linalg.norm(u-np.eye(24)) < 1e-10


def test_independent_remote_references():
    rng = np.random.default_rng(1423)
    gates = transport.turns(ports.links(-3))
    paths = payment.wrap(experiment.alternatives(gates, transport.frames()[0][:2]))

    def prepare(n):
        x = rng.standard_normal((24, n))+1j*rng.standard_normal((24, n))
        return x/np.linalg.norm(x)

    x, y = prepare(3), prepare(5)
    stay = np.einsum("ia,jb->ijab", x, y)
    swap = stay.swapaxes(0, 1)
    result = junction.compare(paths, x, y)
    for r, v in zip(result, (stay-swap, stay+swap), strict=True):
        m = v.reshape(24, -1)/2
        assert np.linalg.norm(r-m @ m.conj().T) < 1e-11
        # A separate copy of the total never says which stock traversed the hub.
        index = payment.TIP[:, None]+payment.TIP
        copy = np.eye(3)[index]
        marked = (v[..., None]*copy[:, :, None, None, :]).reshape(24, -1)/2
        assert np.linalg.norm(payment.marked(r)-marked @ marked.conj().T) < 1e-11
    assert abs(np.trace(sum(result))-1) < 1e-11


def test_store_and_restore_every_meter_reading():
    assert payment.duration() == 2528
    t = payment.duration()
    e = payment.storage()
    tip = payment.TIP
    count = (tip[:, None]+tip).ravel()
    # Correlate a blank three-position meter, then recombine by the *output* count.
    i, j = np.indices((24, 24))
    switched = (24*j+i).ravel()
    assert np.array_equal(count[switched], count)
    for out in (np.arange(len(count)), switched):
        memory = np.eye(3)[(count-count[out]) % 3]
        assert np.all(memory[:, 0] == 1)
        phase = np.exp(-1j*t*e[count])*np.exp(-1j*t*e[2-count[out]])
        assert np.max(abs(phase-phase[0])) < 1e-12
        assert np.ptp(np.cos(t*e[count])) > 1
    assert np.array_equal(np.diag(handover.WAIT), e[tip])
    p = junction.Path(handover.SWAP, np.eye(24), False)
    with pytest.raises(ValueError):
        payment.wrap([p])


def test_reject_incomplete_or_blocked_histories():
    gates = transport.turns(ports.links(-3))
    axes = (I, *transport.frames()[0][:2])
    for h in ("A", "C", "AB", "AX"):
        with pytest.raises(ValueError):
            junction.follow(h, gates, axes)
    x = gates[I][:, :1]
    direct = junction.follow(forecast.RETURN, gates, axes)
    with pytest.raises(ValueError):
        junction.compare((direct, direct), x, x)
