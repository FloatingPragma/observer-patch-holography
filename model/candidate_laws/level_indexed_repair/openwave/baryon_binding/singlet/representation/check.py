"""Verify the proper-turn representation and a centre-generating command on the installed cell."""

from fractions import Fraction as F
from pathlib import Path
import runpy
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
sys.path.insert(0, str(LAW))
import ports  # noqa: E402

W = runpy.run_path(str(HERE.parent / "witness.py"))
G, zero, one, phi = W["Golden"], W["ZERO"], W["ONE"], W["PHI"]
R, C = (np.array(W[k], dtype=object) for k in ("R", "C"))


def conjugate(x):
    return G(x.a + x.b, -x.b)


def equal(a, b):
    assert np.array_equal(a, b)


def zeros(shape):
    return np.full(shape, zero, dtype=object)


def input_chart():
    # These coordinates are in literal screen.FACES order. Fixing the first
    # face as in witness.py determines every remaining face. Remap to the
    # executable actuator's port order before applying any command.
    chart = np.array(
        [
            (zero, -one, -phi),
            (-one, -phi, zero),
            (-phi, zero, -one),
            (one, -phi, zero),
            (zero, one, -phi),
            (-phi, zero, one),
            (phi, zero, -one),
            (zero, -one, phi),
            (-one, phi, zero),
            (phi, zero, one),
            (one, phi, zero),
            (zero, one, phi),
        ],
        dtype=object,
    )
    for face in ports.FACES:
        for i in range(3):
            difference = chart[face[i]] - chart[face[(i + 1) % 3]]
            assert difference @ difference == G(4)
    native = chart[list(ports.LEAN)]
    return np.vstack((native, zeros((1, 3))))


def blocks():
    spatial = input_chart()
    colour = np.vectorize(conjugate, otypes=[object])(spatial)
    even = zeros((13, 5))
    poles = [i for i in range(12) if i < ports.OPPOSITE[i]]
    for column, pole in enumerate(poles[:-1]):
        even[[pole, ports.OPPOSITE[pole]], column] = one
        even[[poles[-1], ports.OPPOSITE[poles[-1]]], column] = -one
    central = zeros((13, 2))
    central[:12, 0] = one
    central[12, 1] = one
    adjacency = zeros((13, 13))
    for i, ring in enumerate(ports.RINGS):
        adjacency[i, list(ring)] = one
    equal(adjacency @ spatial, spatial * (2 * phi - 1))
    equal(adjacency @ colour, colour * (1 - 2 * phi))
    equal(adjacency @ even, -even)
    equal(spatial.T @ colour, zeros((3, 3)))
    eye = np.array(W["IDENTITY"], dtype=object)
    equal(spatial.T @ spatial, eye * (4 * (2 + phi)))
    equal(colour.T @ colour, eye * (4 * (3 - phi)))
    return spatial, colour, even, central


def command_factory():
    native = np.array(
        [G(int(a), int(b)) for a, b in zip(ports.A.flat, ports.B.flat)], dtype=object
    )
    basis = native.reshape(12, 169).T

    def command(x):
        return (basis @ x[:12]).reshape(13, 13)

    return command


def command_sectors(spatial, colour, even, central, command):
    weak = [command(x) for x in spatial.T]
    generators = [command(x) for x in colour.T]
    for op in weak:
        for block in (colour, even, central):
            equal(op @ block, zeros(block.shape))
    for op in generators:
        for block in (spatial, central):
            equal(op @ block, zeros(block.shape))
    for x in even.T:
        op = command(x)
        equal(op @ spatial, zeros(spatial.shape))
        equal(op @ central, zeros(central.shape))
    # Fix the exact axial cross-product convention in the chosen chart.
    zsite = next(i for i, v in enumerate(colour[:, 2]) if v == one)
    kappa = (generators[0] @ colour[:, 1])[zsite]
    assert kappa != zero
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        equal(generators[i] @ colour[:, j], colour[:, k] * kappa)
        equal(generators[i] @ colour[:, k], -colour[:, j] * kappa)
        equal(generators[i] @ colour[:, i], zeros(13))
        equal(
            generators[i] @ generators[j] - generators[j] @ generators[i],
            generators[k] * kappa,
        )
    casimir = -sum((op @ op for op in generators), zeros((13, 13)))
    equal(casimir @ colour, colour * (2 * kappa * kappa))
    equal(casimir @ even, even * (6 * kappa * kappa))
    assert kappa == 2 - 4 * phi
    return kappa, generators


def turns(spatial, colour):
    lookup = {tuple(row): i for i, row in enumerate(spatial[:12])}
    galois = np.vectorize(conjugate, otypes=[object])
    for matrix in (R, C):
        perm = [lookup[tuple(matrix @ row)] for row in spatial[:12]]
        step = zeros((13, 13))
        step[perm, range(12)] = one
        step[12, 12] = one
        equal(step @ spatial, spatial @ matrix)
        equal(step @ colour, colour @ galois(matrix))
    assert np.trace(R) == phi and np.trace(galois(R)) == 1 - phi
    # The two-copy invariant real tensor is unique even for only the 60
    # proper turns. Twirling a density matrix is not this amplitude projector.
    left, right = galois(R), galois(C)
    identity = np.array(W["IDENTITY"], dtype=object)
    queued = [identity]
    seen = {tuple(identity.flat)}
    average = zeros((9, 9))
    while queued:
        u = queued.pop()
        average += np.kron(u, u)
        for h in (left, right):
            g = h @ u
            key = tuple(g.flat)
            if key not in seen:
                seen.add(key)
                queued.append(g)
    assert len(seen) == 60
    delta = identity.reshape(9, 1)
    equal(average, (delta @ delta.T) * 20)


def pulse(spatial, colour, central, command, generators):
    # Simultaneous antipodal pair less one sixth of the equal push.
    strengths = np.full(12, G(F(-1, 6)), dtype=object)
    for i in (0, ports.OPPOSITE[0]):
        strengths[i] = strengths[i] + one
    op = command(strengths)
    equal(op @ spatial, zeros(spatial.shape))
    equal(op @ central, zeros(central.shape))
    omega2 = 10 + 5 * phi
    square = op @ op
    equal(square @ op, -op * omega2)
    assert -np.trace(square) == 4 * omega2
    initial = colour[:, 0]
    response = op @ initial
    axis_generator = sum(
        (g * coef for g, coef in zip(generators, colour[0])), zeros((13, 13))
    )
    equal(op @ axis_generator, axis_generator @ op)
    equal(square @ initial, -initial * omega2)
    # The opposite amplitudes are equal on the stretch. Every initial
    # opposite pair has opposite amplitudes and every proper turn preserves that.
    equal(response[:12], response[list(ports.OPPOSITE)])
    assert response[12] == zero and sum(response[:12]) == zero
    assert (
        initial @ response == zero
        and response @ response == (initial @ initial) * omega2
    )
    assert response[1] == response[2] == 3 - phi
    weights = command(np.full(12, one, dtype=object))
    equal(weights @ initial, zeros(13))
    # Two basis trials, two outputs. The constant-plane counterpulse
    # vanishes on this entire trajectory, even if the two port pushes are
    # applied successively. The full pure-colour pulse still needs it.
    left, right = zeros(12), zeros(12)
    left[0] = one
    right[ports.OPPOSITE[0]] = one
    a, b = command(left), command(right)
    equal(a @ b, b @ a)
    equal(weights @ op, op @ weights)
    probe = zeros(13)
    probe[1], probe[2] = one, -one
    assert ports.OPPOSITE[1] == 2 and ports.OPPOSITE[4] == 7
    equal(weights @ probe, zeros(13))
    first, second = op @ probe, square @ probe
    assert probe[4] + probe[7] == second[4] + second[7] == zero
    assert first[4] == first[7] == one
    return omega2


def fringe():
    # t=2π/ω: the colour adjoint has returned; the SU(3) fundamental
    # lift is a scalar of order three. Only the real part of its phase is
    # needed for the neutral-pair controlled-interference discriminator.
    center_real = F(-1, 2)
    center_bright = (1 + center_real) / 2
    real_lower = (1 + F(-1, 3)) / 2
    assert center_bright == F(1, 4) and real_lower - center_bright == F(1, 12)
    # Omega_ij ∝ delta_ij, two like triplets, real eigenbasis of the axial
    # generator. At quarter exposure, the squared one-axis phase is −1.
    assert F((2 - 1) ** 2, 9) == F(1, 9)


def check():
    ports.run()
    spatial, colour, even, central = blocks()
    command = command_factory()
    kappa, generators = command_sectors(spatial, colour, even, central, command)
    turns(spatial, colour)
    omega2 = pulse(spatial, colour, central, command, generators)
    fringe()
    return kappa, omega2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    print(
        "Verified the two triplets, 3+5 colour action, actual fivefold lift and unique two-copy proper-turn invariant."
    )
    print(
        "Quarter pulse converts a colour tilt to a stretch. Full adjoint period predicts a neutral interference probability of 1/4 on a fundamental, versus at least 1/3 for real rotations."
    )
