"""A held-out phase prediction at fixed window counts and identical paid routes."""

import json
from math import comb, pi

import numpy as np

from ... import candidate as law
from ...quantum.instrument import event, pair_branches
from .. import current
from ..frames import survey
from . import interference as phase
from . import retraces

N, K, L = 96, 84, 48
LOW = K + L - N


def blocks():
    """Recover each one-step instrument on 0 for an upper peer at 1."""
    sim = current.opening(survey.GRAPH)
    sim.reserve2[1] = 27
    sim.energy2 = sim.total()
    sim.check()
    op = event(sim, (0, 1), 0)
    branches, rec = pair_branches(sim, op)
    assert rec["before"] == rec["after"] and rec["outcome"] == "odd"
    r, w = sim.readiness_amplitudes(sim.store_levels(0))[1]
    p = sim.readiness_amplitudes(sim.store_levels(1))[0][3]
    turn = law.pulse(1, -pi / 6)
    phase.check(turn @ np.diag(r), np.diag(r) @ turn)
    gates = {}
    for key, m in branches.items():
        x, y = key
        k = np.diag(w if x else r) * np.sqrt(1 - p if y else p)
        if not (x or y):
            k = turn @ k
        # Trace the peer at 1 on a full basis of upper inputs.
        t = (m @ np.kron(np.eye(5), phase.UPPER)).reshape(5, 5, 5, 2)
        phase.check(t[:, :3], 0)
        traced = np.einsum("ipjr,kpls->ikjlrs", t, t.conj()).reshape(25, 25, 2, 2)
        phase.check(traced, np.kron(k, k.conj())[:, :, None, None] * np.eye(2))
        gates[key] = k
    for a in gates.values():
        for b in gates.values():
            phase.check(a @ b, b @ a)
    # The incoming double still has price 3 after 2→1, and stays upper.
    assert sim.apply(event(sim, (1, 2), 1))["outcome"] == "odd"
    assert list(sim.reserve2[:2]) == [7, 6]

    def block(j, window):
        n, k, ell = window
        counts = {(0, 0): j, (0, 1): k - j, (1, 0): ell - j, (1, 1): n - k - ell + j}
        multiplicity = comb(n, k) * comb(k, j) * comb(n - k, ell - j)
        v = np.eye(5)
        for key, n in counts.items():
            v = np.linalg.matrix_power(gates[key], n) @ v
        weight = np.linalg.norm(v)
        # The conditional kernel does not depend on proposal multiplicity.
        return v / weight, float(weight**2 * multiplicity)

    return turn, block


def panel(maps, end, turn, block, word, window=(N, K, L)):
    u = (turn[3:, 3:] - np.eye(2))[:, 0]
    u = u / np.linalg.norm(u) * np.conj(u[0]) / abs(u[0])
    rays = np.array([np.eye(5)[:, 0], phase.UPPER @ u])
    inputs = np.einsum("ia,jb->abij", rays, rays.conj()).reshape(25, 4)
    # The two supplied rays are eigenvectors of the first window.
    travel = retraces.propagate(word, maps, inputs, 5).sum(axis=(0, 1, 2))
    phase.check(retraces.TRACE @ travel, [1, 0, 0, 1])
    scores, rates = [], []
    length, k, ell = window
    low = k + ell - length
    norm = []
    for j in range(low, ell + 1):
        m, a = block(j, window)
        n, b = block(low + ell - j, window)
        diag = np.diag(rays.conj() @ m @ rays.T)
        phase.check(m @ rays.T, rays.T * diag)
        first = np.kron(diag, diag.conj())
        final = end @ np.kron(n, n.conj()) @ (travel * first)
        diffs = []
        for q in (1j, 1):
            probs = final @ np.array([1, q.conjugate(), q, 1]) / 2
            phase.check(probs.imag, 0)
            assert min(probs.real) > -1e-13
            total = float(probs.sum().real)
            assert total > 1e-6
            diffs.append(float((probs[0] - probs[3]).real / total))
            rates.append(a * b * total)
            norm.append(total)
        phase.check(final[0, [0, 3]], final[3, [0, 3]])
        scores.append(complex(*diffs))
    phase.check(np.array(rates[::2]) / rates[1::2], 1)
    phase.check(norm, norm[0])
    return np.array(scores), rates[::2]


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    turn, block = blocks()
    _, terminal = phase.instruments()
    trips = {k: retraces.round_trip(int(k), False) for k in "05"}
    z, rates = panel(trips, terminal, turn, block, retraces.A)
    # Only the first three bins enter the phase forecast.
    a, b, c = z[:3]
    step = (c - b) / (b - a)
    centre = (b - step * a) / (1 - step)
    prediction = centre + (a - centre) * step ** np.arange(3, len(z))
    phase.check(prediction, z[3:])
    assert abs(abs(np.angle(step)) - pi / 6) < 1e-10
    phase.check(z[6:] + z[:-6], 2 * centre)
    phase.check(z[0], z[12])
    fixed, _ = panel(trips, terminal, turn, block, "")
    phase.check(fixed, fixed[0])
    short, weights = panel(trips, terminal, turn, block, retraces.A, (2, 1, 1))
    test, _ = panel(trips, terminal, turn, block, retraces.A, (4, 2, 2))
    phase.check((test[2] - test[1]) / (test[1] - test[0]), step)
    return dict(
        short=[[q.real, q.imag, p] for q, p in zip(short, weights, strict=True)],
        short_angle=float(np.angle(short[1] / short[0])),
        central_word=retraces.A,
        step=float(np.angle(step)),
        centre=[float(centre.real), float(centre.imag)],
        radius=float(abs(a - centre)),
        control=float(abs(fixed[0])),
        error=float(max(abs(prediction - z[3:]))),
        readings=[
            dict(j=j, z=[float(v.real), float(v.imag)], rate=p)
            for j, (v, p) in enumerate(zip(z, rates, strict=True), start=LOW)
        ],
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
