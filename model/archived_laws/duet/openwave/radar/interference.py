"""Interference at 1 after permuting two measured internal rotations at 0."""

import json
from math import acos, pi, sqrt

import numpy as np

from ... import candidate as law
from ...quantum.instrument import event, pair_branches
from .. import current
from ..frames import forecast, survey

A = "01511551551555"
B = "111111"
UPPER = np.eye(5)[:, 3:]
IDENTITY = np.eye(5)


def check(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=2e-11)


def product(word, letters):
    v = np.eye(len(letters["1"]))
    for p in word:
        v = letters[p] @ v
    return v


def calibration(first=A, second=B, exponent=-1):
    """Predict the order sign using the three polarization tables at 0 only."""
    records = json.loads(survey.OUT.read_text())["1"]["records"]
    _, _, turns = forecast.calibration(records)
    h = {str(p): np.linalg.matrix_power(turns[p, 1], exponent) for p in current.PEER}
    a, b = product(first, h), product(second, h)
    check(b @ b, np.eye(3))
    check(np.trace(b), -1)
    projection = (np.eye(3) + b) / 2
    failure = (1 + np.trace(projection @ a)) / 2
    assert 0 < failure < 5e-7
    aa = (1 + np.trace(a)) / 4
    ab = (1 + np.trace(a @ b)) / 4
    check(aa + ab, failure)
    # tr of the relative SU(2) lift divided by two, invariant under
    # either primitive's undetectable common phase.
    lifts = [2 * failure - 1, 1 - 8 * ab * (1 - failure)]
    for n, value in enumerate(lifts, start=1):
        f = product((first + second) * n, h)
        g = product((second + first) * n, h)
        check((1 + np.trace(np.linalg.solve(g, f))) / 4, value**2)
    return float(failure), [float(x) for x in lifts]


def repeated(sim, op, strict=False):
    """Sum native instruments through approval with an arbitrary upper peer."""
    branches, rec = pair_branches(sim, op)
    assert rec["outcome"] == ("strict" if strict else "odd")
    if not strict:
        assert rec["before"] == rec["after"]
    embed = np.kron(IDENTITY, UPPER)
    rejected = np.zeros((25, 25), complex)
    approved = np.zeros((5, 25) if strict else (25, 25), complex)
    effects = np.zeros((5, 10, 10), complex)
    for key, k in branches.items():
        m = k @ embed
        if strict and key[:2] == (0, 0):
            effects[key[-1]] += m.conj().T @ m
            continue
        # The output peer remains upper and is traced out. Check that
        # the reduced map is the same for either input and their coherences.
        t = m.reshape(5, 5, 5, 2)
        check(t[:, :3], 0)
        reduced = np.einsum("ipjr,kpls->ikjlrs", t, t.conj()).reshape(25, 25, 2, 2)
        check(reduced, reduced[:, :, 0, 0, None, None] * np.eye(2))
        if key[:2] == (0, 0):
            approved += reduced[:, :, 0, 0]
        else:
            rejected += reduced[:, :, 0, 0]
    if strict:
        assert len(branches) == 228
        for j, e in enumerate(effects):
            local = e[::2, ::2]
            check(e, np.kron(local, np.eye(2)))
            approved[j] = local.T.ravel()

    # Sum through 24 attempts. The missing probability is bounded on
    # every input, so the finite sum checks the infinite waiting formula.
    trace = IDENTITY.ravel()
    assert np.max(np.linalg.eigvalsh((trace @ rejected).reshape(5, 5).T)) < 0.25
    summed = np.zeros_like(approved)
    for _ in range(24):
        summed = approved + summed @ rejected
    check(summed @ (np.eye(25) - rejected), approved)
    check((np.ones(5) if strict else trace) @ summed, trace)
    return summed


def instruments():
    sim = current.opening(survey.GRAPH)
    holds = {
        str(k): repeated(sim, event(sim, (0, peer), 0))
        for k, peer in current.PEER.items()
    }
    op = event(sim, (1, 2), 1)
    incoming = np.kron(IDENTITY, UPPER)
    for key, k in pair_branches(sim, op)[0].items():
        # The double from 2 stays upper regardless of the old single at 1.
        out = (k @ incoming).reshape(5, 5, 10)
        if key[:2] != (0, 0):
            check(out[:, :3], 0)
        else:
            check(out[:3], 0)
    assert sim.apply(op)["outcome"] == "odd"
    assert list(sim.load[:2]) == [0, 2] and list(sim.reserve2[:2]) == [7, 6]
    return holds, repeated(sim, event(sim, (0, 1), 0), strict=True)


def read(detector, upper):
    """Both quadratures are differences of unconditional tag probabilities."""
    diffs = []
    for phase in (1j, 1):
        v = (IDENTITY[:, 0] + phase * UPPER @ upper) / sqrt(2)
        x = np.outer(v, v.conj())
        p = detector @ x.ravel()
        check(p.sum(), 1)
        check(p.imag, 0)
        assert p.real.min() > -1e-13
        diffs.append(float((p[0] - p[3]).real))
        x[:3, 3:] = x[3:, :3] = 0
        check((detector[0] - detector[3]) @ x.ravel(), 0)
    return complex(*diffs)


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    failure, lifts = calibration()
    holds, terminal = instruments()
    d = {p: law.pulse(int(p), -pi / 6)[3:, 3:] for p in holds}
    u = (d["1"] - np.eye(2))[:, 0]
    u = u / np.linalg.norm(u) * np.conj(u[0]) / abs(u[0])
    check(product(B, d) @ u, -u)
    check(abs(u[0]), 1 / sqrt(2))
    check(abs(np.vdot(u, product(A, d) @ u)) ** 2, failure)
    results = []
    for n, lift in enumerate(lifts, start=1):
        readings, amplitudes, rotations = [], [], []
        for order in (A + B, B + A):
            w = order * n
            z = read(terminal @ product(w, holds), u)
            assert abs(z) > 0.14
            readings.append(z)
            r = product(w, d)
            amplitudes.append((d["1"] @ r @ u)[0])
            rotations.append(r)
        relative = rotations[1].conj().T @ rotations[0]
        check(np.trace(relative) / 2, lift)
        check(np.linalg.det(relative), 1)
        # Predict all of BA from AB with no fitted reference or phase.
        ratio = amplitudes[1] / amplitudes[0]
        check(readings[1], readings[0] * ratio)
        assert abs(ratio - (-1) ** n) < (0.0015 if n == 1 else 0.0005)
        results.append(
            dict(
                repeats=n,
                approved_holds=len(w),
                lift=lift,
                angle_error=2 * acos(abs(lift)),
                ab=[readings[0].real, readings[0].imag],
                ba=[readings[1].real, readings[1].imag],
                phase_error=abs(float(np.angle((-1) ** n * ratio))),
            )
        )
    # All holds about the same axis. Keep the word lengths and funding.
    control = read(terminal @ product("1" * (len(A) + len(B)), holds), u)
    assert abs(control) > 0.25
    return dict(failure=failure, panels=results, axial=[control.real, control.imag])


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
