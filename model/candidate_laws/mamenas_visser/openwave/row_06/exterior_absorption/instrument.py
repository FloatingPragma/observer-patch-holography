"""Whole-shell rotation, covariant absorption and native conditional bookings."""

from functools import cache

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser.openwave.row_05.handed_relay import (
    instrument as relay,
)
from model.executable_model import cell


@cache
def geometry():
    radial = np.stack([relay.body(k) for k in range(12)])
    turn = Rotation.from_rotvec(2 * np.pi / 5 * radial[0]).as_matrix()
    perm = np.argmax((radial @ turn.T) @ radial.T, axis=1)
    if not np.allclose(radial[perm], radial @ turn.T, atol=2e-13, rtol=0):
        raise ArithmeticError("The physical fivefold turn does not match the cell")
    near = set(cell().neighbours[0])
    root = min(near)
    far = min(set(cell().neighbours[root]) - near - {0})
    rings = []
    for start in (root, far):
        ring = [start]
        for _ in range(4):
            ring.append(int(perm[ring[-1]]))
        if len(set(ring)) != 5 or perm[ring[-1]] != start:
            raise ArithmeticError("Incomplete exterior ring")
        rings.append(ring)
    return radial, turn, perm, rings


def contacts(order):
    near, far = geometry()[3]
    ix = list(range(5)) if order == "forward" else [0, 4, 3, 2, 1]
    word = [(0, near[i]) for i in ix] + [(near[i], far[i]) for i in ix]
    if not all(b in cell().neighbours[a] for a, b in word):
        raise ArithmeticError("Non-adjacent service")
    return word


def histories(core, word, exchanged):
    radial = geometry()[0]
    payload = radial[None, :, :].astype(complex)
    payload[0, 0] = core
    weight = np.ones(1)
    for a, b in word:
        overlap = np.sum(payload[:, a].conj() * payload[:, b], axis=1)
        active = np.clip((1 - abs(overlap) ** 2) / 2, 0, 1)
        weight = np.column_stack([weight * (1 - active), weight * active]).ravel()
        next_payload = np.repeat(payload, 2, axis=0)
        u = relay.turn(a, b)
        for site in (a, b):
            next_payload[1::2, site] = payload[:, site] @ u.T
        if exchanged:
            next_payload[:, [a, b]] = next_payload[:, [b, a]]
        payload = next_payload
    return weight, payload


def probabilities(characters):
    # If R|m> = exp(-2πi (2m)/10)|m>, this sign returns the bin 2m.
    values = np.fft.ifft(characters, axis=-1)
    if (
        np.max(abs(values.imag)) > 2e-12
        or np.min(values.real) < -2e-12
        or np.max(abs(values.real.sum(axis=-1) - 1)) > 2e-12
    ):
        raise ArithmeticError("Invalid angular-momentum distribution")
    return np.maximum(values.real, 0)


def character_bins(payload):
    """Physical rotations of all eleven receiving addresses and their vector modes."""
    _, turn, perm, _ = geometry()
    sites = np.arange(1, 12)
    rotated = payload.copy()
    characters = [np.ones(len(payload))]
    for _ in range(4):
        rotated = rotated[:, np.argsort(perm)] @ turn.T
        overlaps = np.sum(payload[:, sites].conj() * rotated[:, sites], axis=2)
        characters.append(np.prod(overlaps, axis=1))
    first = np.stack(characters, axis=1)
    # Physical R^5 is the identity on this entire shell, including its address action.
    return probabilities(np.concatenate([first, first], axis=1))


def absorb(payload, reference):
    """Interchange the eleven exterior slots, preserving the source and absorber hubs."""
    quiet = np.broadcast_to(reference, payload.shape)
    remaining, absorber = payload.copy(), quiet.astype(payload.dtype, copy=True)
    remaining[..., 1:, :], absorber[..., 1:, :] = quiet[..., 1:, :], payload[..., 1:, :]
    return remaining, absorber


def second_absorption(core):
    weights, payload = histories(core, contacts("forward"), False)
    radial = geometry()[0]
    remaining, _ = absorb(payload, radial)
    _, detector = absorb(remaining, radial)
    return weights @ character_bins(detector)


def joint(core, word, exchanged):
    weights, payload = histories(core, word, exchanged)
    kept = np.clip(abs(payload[:, 0] @ core.conj()) ** 2, 0, 1)
    _, absorber = absorb(payload, geometry()[0])
    angular = character_bins(absorber)
    return (
        weights[:, None, None]
        * np.stack([kept, 1 - kept], axis=1)[:, :, None]
        * angular[:, None, :]
    )


def calibration():
    # The five ring states each carry one real tangent marker at a different port.
    # A physical angular step moves each marker to the next member of this basis.
    j = np.arange(5)
    vortex = np.exp(2j * np.pi * j / 5) / np.sqrt(5)
    phases = np.array([np.vdot(vortex, np.roll(vortex, n)) for n in range(10)])
    blank = np.ones(10)
    # The reference has a singlet vacuum and two oriented half-spin levels.
    spin = np.exp(-1j * np.pi * np.arange(10) / 5)
    return {
        name: probabilities(chars)
        for name, chars in (
            ("circulation_plus", phases),
            ("circulation_minus", phases.conj()),
            ("half_mean", (blank + phases) / 2),
            ("half_spin_plus", spin),
            ("half_spin_minus", spin.conj()),
        )
    }
