"""Read a phase through funded retraces with all work, wait and spectator tags."""

import json
from math import acos, pi

import numpy as np

from ... import candidate as law
from ...quantum.instrument import event, pair_branches
from .. import current
from ..frames import survey
from . import interference as phase

A = "5505500005005055550000"
B = "111"
TRACE = np.eye(5).ravel()


def retry(branches):
    """Entrywise geometric series up to the last unsuccessful two-home offer."""
    failed = np.zeros((25, 25), complex)
    for key, k in branches.items():
        if key[:2] != (0, 0):
            diag = np.diag(k)
            phase.check(k, np.diag(diag))
            failed += np.outer(diag, diag.conj())
    assert np.max(abs(failed)) < 0.355
    return 1 / (1 - failed)


def leg(sim, j, outward, compensate):
    """Map each old single tag and moving hand to the next tag and hand."""
    pair = (0, j)
    old, new = pair if outward else pair[::-1]
    op = event(sim, pair, int(outward))
    branches, rec = pair_branches(sim, op)
    assert rec["outcome"] == "odd" and len(branches) == 18
    waits = retry(branches)
    if compensate:
        stay, hold = pair_branches(sim, event(sim, pair, int(not outward)))
        assert hold["before"] == hold["after"] and hold["outcome"] == "odd"
        unit, before = stay[0, 0], retry(stay)
    # Row effects on the input pair, indexed by new tag and two travelling
    # output indices. Sum the three work reports, keeping all five phase tags.
    effect = np.zeros((5, 5, 5, 25, 25), complex)
    for key, k in branches.items():
        if key[:2] == (0, 0):
            out = k.reshape(5, 5, 25)
            if not outward:
                out = out.transpose(1, 0, 2)
            # The measured single is left on its recorded ray.
            ray = law.basis(old)[:, key[-1]]
            r = np.einsum("a,aib->ib", ray.conj(), out)
            phase.check(out, ray[:, None, None] * r)
            effect[key[-1]] += np.einsum("ia,jb->ijab", r, r.conj())
    effect *= waits
    if compensate:
        effect = (unit.T @ effect @ unit.conj()) * before
    effect = effect.reshape(5, 25, 5, 5, 5, 5)
    if not outward:
        effect = effect.transpose(0, 1, 3, 2, 5, 4)
    # The extra initial column denotes the supplied e3 before first use.
    rays = np.column_stack([law.basis(new), np.eye(5)[:, 3]])
    channels = np.einsum("oiajbk,jt,kt->oitab", effect, rays, rays.conj())
    channels = channels.reshape(5, 25, 6, 25)
    phase.check(TRACE @ channels.sum(axis=0).reshape(25, -1), np.tile(TRACE, 6))
    assert sim.apply(op) == rec
    return channels


def round_trip(p, compensate):
    sim = current.opening(survey.GRAPH)
    price = sim.reserve2.copy()
    j = current.PEER[p]
    out = leg(sim, j, True, compensate)
    assert list(sim.reserve2[[0, j]]) == [6, 6] and sim.load[j] == 0
    back = leg(sim, j, False, compensate)
    phase.check(sim.reserve2, price)
    phase.check(sim.load, sim.initial)
    assert not sim.electric.any()
    combined = back[:, :, :5, :].reshape(125, 125) @ out.reshape(125, 150)
    return np.pad(combined, ((0, 25), (0, 0)))


def propagate(word, maps, inputs, start):
    """Advance the four input columns, keeping the three local tag registers."""
    v = np.zeros((6, 6, 6, 25, 4), complex)
    v[5, start, 5] = inputs
    for p in word:
        axis = "015".index(p)
        v = v.swapaxes(axis, 2)
        v = (maps[p] @ v.reshape(36, 150, 4)).reshape(v.shape)
        v = v.swapaxes(axis, 2)
    return v


def observe(word, maps, terminal, u, cyclic=False, tag=5):
    # Carry the ground and upper populations plus their two coherences.
    rays = np.array([np.eye(5)[:, 0], phase.UPPER @ u])
    inputs = np.einsum("ia,jb->abij", rays, rays.conj()).reshape(25, 4)
    result = np.zeros((5, 4), complex)
    for start in range(5) if cyclic else [tag]:
        v = propagate(word, maps, inputs, start)
        all_tags = terminal @ v.sum(axis=(0, 1, 2))
        phase.check(all_tags.sum(axis=0), [1, 0, 0, 1])
        # Uniform launch tag at 1. A different return tag scores zero.
        result += terminal @ v[:, start].sum(axis=(0, 1)) / 5 if cyclic else all_tags
    # Recover the two phase differences from those four columns.
    contrast = []
    for qu in (1j, 1):
        readings = result @ np.array([1, qu.conjugate(), qu, 1]) / 2
        phase.check(readings.imag, 0)
        assert min(readings.real) >= -1e-13
        contrast.append(float((readings[0] - readings[3]).real))
    phase.check(result[0, [0, 3]], result[3, [0, 3]])
    return complex(*contrast)


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    failure, lifts = phase.calibration(A, B, 2)
    _, end = phase.instruments()
    d = {str(p): law.pulse(p, pi / 3)[3:, 3:] for p in current.PEER}
    last = law.pulse(1, -pi / 6)[3:, 3:]
    u = (last - np.eye(2))[:, 0]
    u = u / np.linalg.norm(u) * np.conj(u[0]) / abs(u[0])
    phase.check(phase.product(B, d) @ u, -u)
    phase.check(abs(np.vdot(u, phase.product(A, d) @ u)) ** 2, failure)
    rows = []
    for compensate in (False, True):
        maps = {str(p): round_trip(p, compensate) for p in current.PEER}
        for n, lift in enumerate(lifts, start=1):
            ab, ba = words = [(a + b) * n for a, b in ((A, B), (B, A))]
            rotations = [phase.product(w, d) for w in words]
            phase.check(np.trace(rotations[1].conj().T @ rotations[0]) / 2, lift)
            z, y = [observe(w, maps, end, u) for w in (ab, ba)]
            x, t = [(last @ r @ u)[0] for r in rotations]
            ratio = 1 if compensate else t / x
            if n == 1:
                phase.check(y, z * ratio)
            else:
                assert 1e-6 < abs(y - z * ratio) < 3e-5
            closed = [observe(w, maps, end, u, cyclic=True) for w in words]
            phase.check(closed[1], closed[0] * ratio)
            fixed = [observe(w, maps, end, u, tag=1) for w in words]
            phase.check(fixed[1], fixed[0] * ratio)
            assert min(map(abs, [z, y, *closed, *fixed])) > 1e-4
            assert abs(ratio - (1 if compensate else (-1) ** n)) < 0.002
            rows.append(
                dict(
                    holds=compensate,
                    trips=len(ab),
                    lift=1 if compensate else lift,
                    angle_error=0 if compensate else 2 * acos(abs(lift)),
                    ab=[z.real, z.imag],
                    ba=[y.real, y.imag],
                    magnitude=abs(z),
                    cyclic=[[v.real, v.imag] for v in closed],
                    fixed=[[v.real, v.imag] for v in fixed],
                    residual=abs(y - z * ratio),
                    reference=[
                        float((y / (z * ratio)).real),
                        float((y / (z * ratio)).imag),
                    ],
                    quotient=[float(ratio.real), float(ratio.imag)],
                )
            )
    return dict(failure=failure, panels=rows)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
