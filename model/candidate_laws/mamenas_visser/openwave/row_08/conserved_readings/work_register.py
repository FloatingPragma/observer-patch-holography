"""A finite work pointer coupled to the two cold placement amplitudes."""

import argparse
import json

import numpy as np

from ..observer_time.__main__ import registered_generator
from ..particle_hole.__main__ import SOURCE, branches, references


ATOL = 3e-12


def equal(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=ATOL, equal_nan=False)


def native_amplitudes():
    """Reduce actual source branches in order of increasing left-hold energy."""
    clear, marked = (basis[:, 0] for basis in references()[0])
    slots = np.column_stack((np.kron(marked, clear), np.kron(clear, marked)))
    held = slots.conj().T @ np.kron(registered_generator(), np.eye(6)) @ slots
    equal(held, np.diag(held.diagonal().real))
    energies = held.diagonal().real
    basis = slots[:, np.argsort(energies)]
    equal(basis.reshape(6, 6, 2).swapaxes(0, 1).reshape(36, 2), basis[:, ::-1])
    gap = float(np.ptp(energies))
    if not gap > ATOL:
        raise ValueError("two cold placements with distinct held energies required")
    amplitudes = np.zeros((2, 2, 2), complex)
    for sign, operators in enumerate(branches(SOURCE)):
        occupied = []
        for op in operators:
            reduced = basis.conj().T @ op @ basis
            equal(op @ basis, basis @ reduced)
            for dest, row in enumerate(reduced):
                if np.linalg.norm(row) > ATOL:
                    occupied.append(dest)
                    amplitudes[sign, dest] = row
        if sorted(occupied) != [0, 1]:
            raise ValueError("expected one recorded Kraus row per cold output order")
        # Phase and ground labels come from the source, including the minus turn.
        equal(abs(amplitudes[sign]), np.full((2, 2), 0.5))
        equal(amplitudes[sign, :, 1], (-1)**sign * amplitudes[sign, :, 0])
    return amplitudes, gap


def instrument(amplitudes, width):
    """Outcomes (plus, minus, boundary refusal) on order × pointer level."""
    if type(width) is not int or width < 1:
        raise ValueError("positive number of interior pointer levels required")
    levels = width + 2
    dimension = 2 * levels
    operators = np.zeros((3, 2, dimension, dimension), complex)
    for order in range(2):
        for level in range(levels):
            incident = order * levels + level
            energy = order + level
            if energy in (0, levels):
                operators[2, order, incident, incident] = 1
                continue
            for dest in range(2):
                outgoing = dest * levels + energy - dest
                operators[:2, dest, outgoing, incident] = amplitudes[:, dest, order]
    h = np.add.outer(np.arange(2), np.arange(levels)).ravel()
    ops = operators.reshape(-1, dimension, dimension)
    equal(sum(k.conj().T @ k for k in ops), np.eye(dimension))
    equal(operators * (h[:, None] - h[None, :]), 0)
    return operators


def records(operators, state):
    """Resolve sign or refusal, output placement, and final work level."""
    equal(np.vdot(state, state), 1)
    amplitudes = operators @ state
    law = (abs(amplitudes)**2).reshape(3, 2, 2, -1).sum(axis=2)
    equal(law.sum(), 1)
    return law


def parked_records(amplitudes, pair, pointer):
    """Keep the original collision and read the fully disconnected work register."""
    law = abs(amplitudes @ pair)[:, :, None]**2 * abs(pointer)**2
    equal(law.sum(), 1)
    return law


def energy_invariant_distance(pointer_density):
    """Best parity discrimination by any incoming total-energy-invariant measurement."""
    density = np.asarray(pointer_density)
    if density.ndim != 2 or density.shape[0] != density.shape[1] or not density.size:
        raise ValueError("A square nonempty pointer density matrix is required")
    equal(density, density.conj().T)
    equal(np.trace(density), 1)
    if not np.isfinite(density).all() or np.linalg.eigvalsh(density)[0] < -ATOL:
        raise ValueError("Invalid pointer state")
    return float(np.sum(abs(np.diag(density, k=1))))


def parity_readouts(amplitudes, interior_density):
    """Distinguish equal sum/difference inputs before and after the fixed contact."""
    density = np.asarray(interior_density)
    incoming = energy_invariant_distance(density)
    ops = instrument(amplitudes, len(density))
    levels = len(density) + 2
    energy = np.add.outer([0, 1], np.arange(levels)).ravel()
    same_energy = energy[:, None] == energy[None, :]
    difference = np.kron([[0, 1], [1, 0]], np.pad(density, 1))
    # Each sign, output order and refusal is classical. Within a recorded
    # branch, only matrix entries at equal total energy can contribute to
    # a measurement commuting with the energy. Optimize each branch separately.
    returned = ops @ difference @ ops.conj().swapaxes(-1, -2)
    fixed = float(np.sum(abs(np.linalg.eigvalsh(returned * same_energy))) / 2)
    signs = np.trace(returned, axis1=-2, axis2=-1).sum(axis=1)
    sign_only = float(abs(signs).sum() / 2)
    real_coherences = np.diag(density, k=1).real
    equal(fixed, sum(abs(real_coherences)))
    equal(sign_only, abs(sum(real_coherences)))
    return {"optimal_incoming_invariant": incoming, "fixed_outgoing_invariant": fixed,
            "fixed_sign_only": sign_only}


def complementary_read(ops):
    """Recombine adjacent work levels on a separate copy with a one-level input."""
    shelf = np.eye(3)
    banks = []
    for parity in (0, 1):
        pair = np.array([1., (-1.)**parity]) / np.sqrt(2)
        out = (ops @ np.kron(pair, shelf[1])).reshape(3, 2, 2, 3)
        equal(out[2], 0)
        law = np.zeros((2, 2, 3))
        for sign in range(2):
            for dest in range(2):
                # The alternate terminal apparatus resolves pointer phase in
                # these two levels. Its third answer is the orthogonal level.
                a, b = shelf[1-dest], shelf[2-dest]
                frame = np.array([(a + (-1.)**sign * b) / np.sqrt(2),
                                  (a - (-1.)**sign * b) / np.sqrt(2), shelf[2*dest]])
                equal(frame @ frame.T, np.eye(3))
                law[sign, dest] = abs(frame @ out[sign, dest, dest])**2
        equal(law.sum(axis=(0, 1)), shelf[parity])
        banks.append(law.tolist())
    return banks


def run(full=False):
    amplitudes, gap = native_amplitudes()
    trials = []
    for width in range(1, 9):
        levels = width + 2
        ops = instrument(amplitudes, width)
        path = (np.eye(width, k=1) + np.eye(width, k=-1)) / 2
        optimum = float(np.cos(np.pi / (width + 1))) if width > 1 else 0.
        equal(np.linalg.eigvalsh(path)[-1], optimum)
        envelope = np.zeros(levels)
        envelope[1:-1] = np.sin(np.pi * np.arange(1, width + 1) / (width + 1))
        envelope /= np.linalg.norm(envelope)
        equal(path @ envelope[1:-1], optimum * envelope[1:-1])
        equal(energy_invariant_distance(np.outer(envelope, envelope)), optimum)
        equal(energy_invariant_distance(np.diag(envelope**2)), 0)
        banks = {}
        for prep, pointer in (("sharp", np.eye(levels)[1]), ("sine", envelope)):
            for order, name in enumerate(("lower", "higher")):
                bank = records(ops, np.kron(np.eye(2)[order], pointer))
                equal(bank[:2].sum(axis=-1), np.full((2, 2), .25))
                equal(bank[2], 0)
                if prep == "sharp":
                    for dest in range(2):
                        equal(bank[:2, dest, 1 + order - dest], [.25, .25])
                banks[f"{prep}/{name}"] = bank
            visibility = np.vdot(pointer[1:], pointer[:-1]).real
            for sign, name in enumerate(("even", "odd")):
                pair = np.array([1., (-1.)**sign]) / np.sqrt(2)
                bank = records(ops, np.kron(pair, pointer))
                signs = bank.sum(axis=(1, 2))
                equal(signs[sign] - signs[1-sign], visibility)
                equal(signs[2], 0)
                banks[f"{prep}/{name}"] = bank
        for order, level in ((0, 0), (1, levels - 1)):
            boundary = np.kron(np.eye(2)[order], np.eye(levels)[level])
            bank = records(ops, boundary)
            equal(bank[2, order, level], 1)
            banks[f"boundary/{order}"] = bank
        sharp = np.eye(levels)[1]
        parked = {}
        bypass = {}
        for order, name in enumerate(("lower", "higher")):
            pair = np.eye(2)[order]
            parked[name] = parked_records(amplitudes, pair, sharp)
            bypass[name] = abs(np.outer(pair, sharp))**2  # no collision, hence no sign
            equal(parked[name][:, 1-order, 1].sum(), .5)
            equal(bypass[name][order, 1], 1)
        for sign, name in enumerate(("even", "odd")):
            pair = np.array([1., (-1.)**sign]) / np.sqrt(2)
            parked[name] = parked_records(amplitudes, pair, sharp)
            equal(parked[name].sum(axis=(1, 2)), np.eye(2)[sign])
        entry = {"interior_rungs": width, "pointer_levels": levels,
                 "optimal_parity_visibility": optimum,
                 "minimum_sign_only_parity_error": (1 - optimum) / 2}
        if full:
            entry["sign_or_refusal_output_order_final_pointer"] = {k: v.tolist() for k, v in banks.items()}
            entry["parked_native_sign_order_pointer"] = {k: v.tolist() for k, v in parked.items()}
            entry["bypass_order_pointer"] = {k: v.tolist() for k, v in bypass.items()}
        trials.append(entry)
    phase_banks = complementary_read(instrument(amplitudes, 1))
    phase_controls = {}
    for name, ray in (("relative_quarter_turn", [1., 1j]), ("alternating_coherences", [1., 1., -1.])):
        density = np.outer(ray, np.conj(ray)) / np.vdot(ray, ray)
        phase_controls[name] = parity_readouts(amplitudes, density)
    return {"rung_in_inverse_native_exposure": gap,
            "instrument": "supplied placement-work coupling on the two cold orders",
            "sharp_pointer_exchange_probability": 0.5,
            "one_rung_complementary_phase_read": phase_banks,
            "parity_readout_distances": phase_controls, "comparisons": trials}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--full", action="store_true", help="emit every sign, order, refusal and pointer bin")
    print(json.dumps(run(cli.parse_args().full), indent=2, allow_nan=False))
