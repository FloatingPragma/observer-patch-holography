"""Dense check of an occupied echo. Materialize all paths and count every switch."""

from collections import Counter

import numpy as np
from scipy.linalg import block_diag, expm

from .. import loop, supply, transport
from . import echo, pulse


def apparatus(ports, h, k, scale):
    """Two active paths and an idle path. Light up both tag columns equally."""
    s, t = pulse.ends(ports)
    x = np.tile(ports.positions @ k, 8)
    d = len(h)
    u = expm(-1j*h)
    kick = np.diag(np.exp(1j*np.r_[x, -x, 0*x]))
    free = block_diag(u, u, np.eye(d))
    source = np.kron(np.array([scale/np.sqrt(2), scale/np.sqrt(2),
                               np.sqrt(1-scale**2)])[:, None], s)
    target = np.kron(np.array([1., -1., 0.])[:, None]/np.sqrt(2), t)
    return source, target, kick, free


def compare():
    """Put the first rest mode on an external equal-cost pair, then return it."""
    ports = loop.three()
    q = ports.operator()
    prices = supply.price((-2, -1))
    h = transport.hamiltonian(q, prices).toarray()
    direction = np.array([1., 0., 0.])*pulse.PITCH
    test = pulse.matrix(ports, h, direction)
    s = np.linalg.norm(test)/np.sqrt(2)
    # Detune the attenuator to exercise the correction even without count noise.
    scale = echo.match(s*1.00001)
    start, end, kick, free = apparatus(ports, h, direction, scale)
    size = len(start)
    eye = np.eye(size)
    ps = start @ start.conj().T
    pt = end @ end.conj().T
    u = kick.conj().T @ free @ kick
    np.testing.assert_allclose(end.conj().T @ u @ start, scale*test, atol=1e-14)
    left, right = eye-2*ps, eye-2*pt
    # Compare direct powers with the transfer-angle formula.
    w = np.linalg.matrix_power(-u @ left @ u.conj().T @ right, echo.N//2) @ u
    d = echo.PHASE-1
    corrected = w @ (eye+d*ps) @ w.conj().T @ (eye+d*pt) @ w/echo.PHASE**2
    expected = echo.corrected(scale*s)*test/s
    np.testing.assert_allclose(end.conj().T @ corrected @ start, expected,
                               rtol=0, atol=3e-12)

    # Occupy every negative mode on all three paths. Add a single lower.
    values, vectors = np.linalg.eigh(h)
    sea = block_diag(*([vectors[:, values < 0]]*3))
    input_word = np.column_stack((sea, start[:, 0]))
    initial = np.vstack((input_word, np.zeros((2, input_word.shape[1]))))
    state = initial.copy()
    bare = block_diag(h, h, h, prices[1]*np.eye(2))
    credit = Counter()
    work = []

    def step(name, unitary):
        nonlocal state
        before = np.vdot(state, bare @ state).real
        if unitary.shape == bare.shape:
            state = unitary @ state
        else:
            state[:size] = unitary @ state[:size]
        change = float(np.vdot(state, bare @ state).real-before)
        credit[name] += change
        work.append(change)

    def advance(back):
        step("phase", kick)
        step("count", free.conj().T if back else free)
        step("phase", kick.conj().T)

    def power(back):
        advance(back)
        for _ in range(echo.N//2):
            step("reflection", left if back else right)
            advance(not back)
            step("reflection", -right if back else -left)
            advance(back)

    def execute(back):
        # Scalar phases apply also to the inactive path and exclude the store.
        phase = echo.PHASE.conjugate() if back else echo.PHASE
        power(back)
        step("trim", eye+(phase-1)*(ps if back else pt))
        power(not back)
        step("trim", eye+(phase-1)*(pt if back else ps))
        power(back)
        step("phase", eye/phase**2)

    delta = np.vstack((end, -np.eye(2)))
    swap = np.eye(size+2)-delta @ delta.conj().T
    execute(False)
    step("exchange", swap)
    execute(True)
    # The individual occupied columns give a stronger check than unchanged density.
    background = np.linalg.norm(state[:, :-1]-initial[:, :-1])
    delivered = np.linalg.norm(state[-2:, -1]-expected[:, 0])
    execute(False)
    step("exchange", swap)
    execute(True)
    return dict(delivered=delivered, background=background,
                returned=np.linalg.norm(state-initial), work=sum(work), bills=dict(credit),
                variation=sum(abs(x) for x in work), steps=len(work))
