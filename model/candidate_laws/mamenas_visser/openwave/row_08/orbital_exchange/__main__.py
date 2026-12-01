"""Search two native orbital receivers for conserved placement work and compare local laws."""

import argparse
from itertools import product
import json
import math

import numpy as np
from scipy.linalg import expm

from .clocks import close, read_clocks, seam, verify_shelf_pulse


# A word records (source placement, first receiver, second receiver).
# Each 0..5 is clear/marked times three rungs in the registered clock frame.
WORDS = tuple(product(range(2), range(6), range(6)))
INDEX = {word: i for i, word in enumerate(WORDS)}


def inventory(word):
    _, a, b = word
    counts = [0, 0]
    for stock in (a, b):
        sector, rung = divmod(stock, 3)
        counts[sector] += rung
    return tuple(counts)


def resonances(spacings, delta):
    """All high-to-low bookings at fixed receiver mark count, also allowing reordered stocks."""
    energy = np.array([x * delta + np.dot(inventory((x, a, b)), spacings) for x, a, b in WORDS])
    matching = []
    for initial in (w for w in WORDS if w[0] == 1):
        for final in (w for w in WORDS if w[0] == 0):
            s, t = [[stock // 3 for stock in w[1:]] for w in (initial, final)]
            if sum(s) != sum(t):
                continue
            gain = np.subtract(inventory(final), inventory(initial))
            equal_energy = abs(energy[INDEX[initial]] - energy[INDEX[final]]) < 3e-12
            if equal_energy != np.array_equal(gain, [1, -1]):
                raise ArithmeticError("Energy enumeration disagrees with the integer resonance")
            if equal_energy:
                matching.append((initial, final))
    return energy, matching


def exchange_generator(law):
    """Work in the two cold orders tensor the entire pair of six-level receivers."""
    if law not in {"flat", "ladder"}:
        raise ValueError("Unknown exchange law")
    generator = np.zeros((len(WORDS), len(WORDS)))
    for initial in WORDS:
        placement, a, b = initial
        if placement != 1 or a // 3 == b // 3:
            continue
        clear_port = 0 if a < 3 else 1
        stock = [a, b]
        i, j = stock[clear_port] % 3, stock[1 - clear_port] % 3
        if i == 2 or j == 0:
            continue
        stock[clear_port] += 1
        stock[1 - clear_port] -= 1
        weight = 1. if law == "flat" else math.sqrt((i + 1) * j)
        p, q = INDEX[initial], INDEX[(0, *stock)]
        generator[p, q] = generator[q, p] = weight
    return generator


def changed_readings(name, energy):
    interaction = exchange_generator(name)
    close(interaction * (energy[:, None] - energy[None, :]), 0)
    u = expm(-.5j * math.pi * interaction)
    close(u.conj().T @ u, np.eye(len(WORDS)))
    for high, low in [((1, 0, 4), (0, 1, 3)), ((1, 4, 0), (0, 3, 1))]:
        verify_shelf_pulse(u, [INDEX[high], INDEX[low]])
    banks = abs(u)**2
    close(banks.sum(axis=0), 1)
    # A common phase reference prepares and reads the two commissioned
    # placements coherently. Reversing the pulse on a separate copy tests
    # the channel beyond its ordered populations.
    ray = np.zeros(len(WORDS))
    ray[[INDEX[(1, 0, 4)], INDEX[(0, 1, 3)]]] = 1 / math.sqrt(2)
    returned = u @ ray
    recovered = abs(np.vdot(ray, u.conj().T @ returned))**2
    dephased = np.sum(abs(returned)**4)
    close([recovered, dephased], [1., .5])
    return u, {"coherent": float(recovered), "intermediate_rung_read": float(dephased)}


def compare_channels(flat, ladder, fixed_sectors):
    """Resolve the relative unitary by the symmetric/antisymmetric resonant pairs."""
    relative = flat.conj().T @ ladder
    identity = np.eye(len(WORDS))
    projectors = {0.: identity.copy()}
    for initial, final in fixed_sectors:
        i, j = inventory(initial)
        weight = math.sqrt((i + 1) * j)
        if weight == 1:
            continue
        x, y = identity[INDEX[initial]], identity[INDEX[final]]
        for parity in (-1, 1):
            phase = -.5 * math.pi * parity * (weight - 1)
            ray = (x + parity * y) / math.sqrt(2)
            block = np.outer(ray, ray)
            if phase not in projectors:
                projectors[phase] = np.zeros_like(identity)
            projectors[phase] += block
            projectors[0.] -= block
    close(sum(projectors.values()), identity)
    sectors = []
    for phase, block in sorted(projectors.items()):
        close(block @ block, block)
        close(relative @ block, np.exp(1j * phase) * block)
        sectors.append({"relative_phase": phase, "dimension": round(float(np.trace(block)))})
    dimensions = [sector["dimension"] for sector in sectors]
    if dimensions != [2, 4, 60, 4, 2]:
        raise ArithmeticError("Unexpected relative phase multiplicities")

    # Each terminal word measures one row of the pulse matrix. Pull its
    # projector back through each pulse to compare the actual readouts.
    effects = np.einsum("oi,oj->oij", flat.conj(), flat) - np.einsum("oi,oj->oij", ladder.conj(), ladder)
    predicted = np.zeros_like(effects)
    changed = 0
    for initial, final in fixed_sectors:
        p, q = INDEX[initial], INDEX[final]
        i, j = inventory(initial)
        weight = math.sqrt((i + 1) * j)
        if weight == 1:
            continue
        c, s = math.cos(math.pi * weight / 2), math.sin(math.pi * weight / 2)
        for outcome, direction in ((p, 1), (q, -1)):
            predicted[outcome][np.ix_([p, q], [p, q])] = direction * np.array(
                [[-c*c, 1j*c*s], [-1j*c*s, c*c]])
        changed += 1
    close(effects, predicted)
    rows = effects.reshape(len(WORDS), -1)
    gram = rows @ rows.conj().T
    close(gram.imag, 0)
    rank = int(np.linalg.matrix_rank(gram.real, tol=3e-12))
    if rank != changed:
        raise ArithmeticError("The disjoint exchange pairs do not span the terminal probability differences")
    return {"relative_phase_sectors": sectors,
            "indistinguishable_hermitian_dimension": sum(n**2 for n in dimensions),
            "rung_readout_difference_rank": rank,
            "rung_readout_equal_hermitian_dimension": len(WORDS)**2 - rank}


def run(full=False):
    spacings, delta, signed = seam()
    phase = read_clocks(spacings, delta)
    if phase["minimum_cold_detuning_lower_99"] <= 0:
        raise ArithmeticError("The archived clocks cannot resolve a cold mismatch")
    energy, matching = resonances(spacings, delta)
    # Keep every sign, including when it causes no material change. The two
    # receivers are disconnected on both the native comparison and bypass.
    native = np.array([np.kron(sum(abs(k)**2 for k in ks), np.eye(36)) for ks in signed])
    close(native.sum(axis=(0, 1)), 1)
    close(native.reshape(2, 2, 36, 2, 36), np.broadcast_to(np.eye(36)[None, None, :, None, :] / 4,
                                                           (2, 2, 36, 2, 36)))
    pulses, refunds = {}, {}
    for law in ("flat", "ladder"):
        pulses[law], refunds[law] = changed_readings(law, energy)
    banks = {law: abs(u)**2 for law, u in pulses.items()}
    norms = .5 * abs(banks["flat"] - banks["ladder"]).sum(axis=0)
    same = [w for w in WORDS if np.isclose(norms[INDEX[w]], 0, atol=3e-12, rtol=0)]
    difference = pulses["ladder"] - pulses["flat"]
    close(difference[:, [INDEX[w] for w in same]], 0)
    agreement_dimension = len(WORDS) - np.linalg.matrix_rank(difference, tol=3e-12)
    if agreement_dimension != len(same):
        raise ArithmeticError("Additional coherent fixed-phase agreement directions")
    best = [w for w in WORDS if np.isclose(norms[INDEX[w]], max(norms), atol=3e-12, rtol=0)]
    fixed_sectors = [(w, v) for w, v in matching if w[1] // 3 == v[1] // 3]
    operational = compare_channels(pulses["flat"], pulses["ladder"], fixed_sectors)
    for initial, final in fixed_sectors:
        i, j = inventory(initial)
        for name, book in banks.items():
            rate = 1. if name == "flat" else math.sin(math.pi / 2 * math.sqrt((i + 1) * j))**2
            close([book[INDEX[final], INDEX[initial]], book[INDEX[initial], INDEX[final]]], rate)
    # The bypass and both active laws leave every cold receiver unchanged.
    # The native source may change the placement with the receivers disconnected.
    for word in WORDS:
        if inventory(word) == (0, 0):
            for book in banks.values():
                close(book[INDEX[word], INDEX[word]], 1)
    record = {"source_gap": delta, "orbital_spacings": spacings.tolist(),
              "minimum_cold_detuning": min(delta - spacings[1], 2 * spacings[1] - delta),
              "archived_clock_bounds": phase, "input_words": len(WORDS),
              "high_to_low_at_fixed_words": len(fixed_sectors),
              "high_to_low_at_fixed_counts": len(matching),
              "minimum_incident_marked_rungs": min(inventory(w)[1] for w, _ in matching),
              "equal_probability_inputs": len(same), "same_amplitude_dimension": int(agreement_dimension),
              **operational,
              "largest_total_variation": float(max(norms)),
              "maximizing_words": best, "refund_plus_probability": refunds}
    if full:
        # All arrays share the same order. First matrix index = terminal word.
        record.update(words=WORDS, resonances=matching, bypass=np.eye(len(WORDS)).tolist(),
                      native_by_sign=native.tolist(), **{name: p.tolist() for name, p in banks.items()})
    return record


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--full", action="store_true", help="emit every input/output law and bypass")
    print(json.dumps(run(cli.parse_args().full), indent=2, allow_nan=False))
