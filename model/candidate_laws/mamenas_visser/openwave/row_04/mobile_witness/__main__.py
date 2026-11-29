"""Compute optimal terminal detection and location from independently released materials."""
from functools import cache
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier
from model.experiments.mamenas_visser.__main__ import turn_reader
from ...clock_readout import run_cli


HERE = Path(__file__).resolve().parent
SOURCE = (0, 1)
STOPS = (0, 1, 11, 37, 150, 300, 1000, 3000)
T = np.eye(3) / 3
EDGES = tuple(e for a, b in carrier.CELL_SEAMS for e in ((a, b), (b, a)))
ARMS = {"native": 0., "quarter_unread": .25, "fair_unread": .5, "full_swap": 1.}
DIM = 3**12


def ray():
    return turn_reader(law.port_vectors()[0], SOURCE)[0][:3, :3].real


def active_rate(edge):
    return 1/3 if SOURCE[0] in edge else 8/27


@cache
def rotation(edge):
    return law.seam_kraus(edge, np.sqrt(2))[0][:3, :3].real


def material_map(q):
    # Each 9-vector encodes a port's one-body deviation. C-order vectorization
    # gives (R x R)vec(B) for the real rotation R B R^T.
    ident = np.eye(9)
    out = np.eye(12 * 9)
    path = np.eye(12)
    for edge in EDGES:
        a, b = edge
        r = rotation(edge)
        f = active_rate(edge)
        local = (1-f)*ident + f*np.kron(r, r)
        for target, other in ((a, b), (b, a)):
            rows = slice(9*target, 9*(target+1))
            cols = slice(9*other, 9*(other+1))
            out[rows, rows] += ((1-q)*local - ident) / len(EDGES)
            out[rows, cols] += q*local / len(EDGES)
            path[target, target] -= q / len(EDGES)
            path[target, other] += q / len(EDGES)
    return out, path


@cache
def words(n):
    return np.array(np.unravel_index(np.arange(3**n), (3,)*n), dtype=np.uint8)


def receiver(spectra, positions):
    """All commuting likelihoods are compared on each word of measured local eigenlabels."""
    n = len(positions)
    total = np.zeros(3**n)
    most_likely = np.zeros(3**n)
    for values, chance, indices in zip(spectra, positions, words(n), strict=True):
        score = values[indices]
        total += score
        most_likely = np.maximum(most_likely, chance + 3*score)
    # Source minus host has diagonal 3 * sum(local eigenvalues) / 3^n.
    distance = 1.5 * np.mean(np.abs(total))
    positive = total > 0
    host_yes = float(np.mean(positive))
    return float(distance), float(np.mean(most_likely)), host_yes, host_yes + float(distance)


def readings(deviations, positions):
    spectra = np.linalg.eigvalsh((deviations + deviations.transpose(0, 2, 1))/2)
    if np.max(np.abs(spectra.sum(axis=1))) > 2e-13:
        raise ArithmeticError("port perturbation is not traceless")
    squares = np.einsum("pi,pi->p", spectra, spectra)
    whole, location, host, signal = receiver(spectra, positions)
    remote, _, remote_host, remote_source = receiver(spectra[1:], positions[1:])
    return {"port_deviation_matrices": deviations.tolist(),
            "port_deviation_eigenvalues": spectra.tolist(),
            "routing_prior": positions.tolist(),
            "sum_local_swap_plus_excess": float(squares.sum()/2),
            "global_swap_plus_excess": float(3*squares.sum()/(2*DIM)),
            "optimal_source_vs_host_total_variation": whole,
            "optimal_source_vs_host_excluding_launch": remote,
            "positive_sum_receiver_host_and_source": [host, signal] if whole > 1e-10 else None,
            "remote_receiver_host_and_source": [remote_host, remote_source] if remote > 1e-10 else None,
            "remote_starts_sufficient_for_one_percent_assignment":
                math.ceil(2 * math.log(200) / remote**2) if remote > 1e-10 else None,
            "optimal_single_release_location": location,
            "best_location_guess_from_schedule_alone": float(np.max(positions))}


def classical():
    initial = np.zeros((12, 3, 3))
    initial[SOURCE[0]] = ray() - T
    initial_position = np.eye(12)[:, SOURCE[0]]
    results = {}
    for arm, q in ARMS.items():
        channel, path = material_map(q)
        panels = {}
        for n in STOPS:
            ds = (np.linalg.matrix_power(channel, n) @ initial.ravel()).reshape(12, 3, 3)
            # Subtract only trace roundoff inherited from the spectral projections.
            ds -= np.trace(ds, axis1=1, axis2=2)[:, None, None] * T
            pos = np.linalg.matrix_power(path, n) @ initial_position
            panels[str(n)] = readings(ds, pos)
        results[arm] = panels
    return results


def one_booking(arm):
    """Exact finite first-booking mixture, including genuinely two-site coherences."""
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    bell = np.eye(3).ravel()/np.sqrt(3)
    reflection = np.eye(9) - 2*np.outer(bell, bell)
    onebody = np.zeros((12, 3, 3), complex)
    connected = {}
    for edge in EDGES:
        original = ray() - T
        if SOURCE[0] not in edge:
            onebody[SOURCE[0]] += original / len(EDGES)
            continue
        a, b = sorted(edge)
        source = np.kron(original, T) if a == SOURCE[0] else np.kron(T, original)
        f = active_rate(edge)
        for active, weight in ((False, 1-f), (True, f)):
            r = rotation(edge) if active else np.eye(3)
            pair = np.kron(r, r)
            moved = pair @ source @ pair.T
            if arm in ARMS:
                q = ARMS[arm]
                output = (1-q)*moved + q*swap@moved@swap
            elif arm == "erase":
                output = np.zeros_like(moved)
            else:
                if arm == "coherent_half_exchange":
                    v = (np.eye(9) + 1j*swap) / np.sqrt(2)
                elif arm == "catalogue_phase":
                    v = reflection if active else np.eye(9)
                else:
                    raise ValueError(arm)
                output = v @ moved @ v.conj().T
            density = output.reshape(3, 3, 3, 3)
            left, right = np.trace(density, axis1=1, axis2=3), np.trace(density, axis1=0, axis2=2)
            scale = weight / len(EDGES)
            onebody[a] += scale*left
            onebody[b] += scale*right
            pair_only = output - np.kron(left, T) - np.kron(T, right)
            connected[(a, b)] = connected.get((a, b), 0) + scale*pair_only
    single = np.vdot(onebody, onebody).real
    double = sum(np.vdot(v, v).real for v in connected.values())
    return {"sum_local_swap_plus_excess": float(single/2),
            "remote_only_local_swap_plus_excess": float(np.vdot(onebody[1:], onebody[1:]).real/2),
            "global_swap_plus_excess": float((3*single+9*double)/(2*DIM)),
            "pair_correlation_share_of_normalized_excess": float(9*double)}


def run():
    """Reproduce the unconditioned material laws and first-booking controls."""
    design = sha256((HERE/"DESIGN.md").read_bytes()).hexdigest()
    if design != (HERE/"DESIGN.sha256").read_text().split()[0]:
        raise ValueError("local protocol hash mismatch")
    panels = classical()
    erasure = {str(n): {"untouched_probability": float(Fraction(5,6)**n),
                         "optimal_source_vs_host_total_variation": float(Fraction(2,3)*Fraction(5,6)**n),
                         "sum_local_swap_plus_excess": float(Fraction(1,3)*Fraction(5,6)**(2*n))}
               for n in STOPS}
    return {"design_sha256": design, "observable": "Calculated finite probabilities, no sampled counts",
            "source": list(SOURCE), "per_orientation_reference_rates":
                [[a,b,active_rate((a,b))] for a,b in EDGES],
            "matched_deterministic_unitary_global_plus_excess_exact": f"1/{DIM}",
            "independent_history_classical_exchanges": panels, "erasure": erasure,
            "independent_history_one_booking": {
                arm: one_booking(arm) for arm in (*ARMS, "coherent_half_exchange", "catalogue_phase", "erase")},
            "summary": {a: {str(n): panels[a][str(n)]["optimal_source_vs_host_total_variation"]
                            for n in STOPS} for a in ARMS}}


if __name__ == "__main__":
    run_cli(__file__, run)
