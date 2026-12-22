"""Exact booking and sector-detector distributions on the native cell."""
from collections import Counter
from fractions import Fraction
from math import comb

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law


PORTS = 12
SEAMS = tuple(law.LABELLING)
APPOINTMENTS = (0, 1, 6, 12, 18, 37, 150)


def subset_counts():
    """For each possible untouched subset T, count the seams avoiding T."""
    seam_masks = [(1 << a) | (1 << b) for a, b in SEAMS]
    return Counter((mask.bit_count(), sum(not (mask & edge) for edge in seam_masks))
                   for mask in range(1 << PORTS))


def untouched_histogram(n, subsets):
    """Integer counts out of 30**n sequences. Orientation cancels exactly."""
    moments = [0] * (PORTS + 1)
    for (size, avoiding), multiplicity in subsets.items():
        moments[size] += multiplicity * avoiding**n
    # moments[j] counts every outcome with k untouched ports binom(k,j) times.
    return [sum((-1)**(j - k) * comb(j, k) * moments[j] for j in range(k, PORTS + 1))
            for k in range(PORTS + 1)]


def eventual_singleton(subsets):
    """Occupation time of the one-untouched-port class divided by its mean dwell."""
    incident_probability = Fraction(sum(0 in edge for edge in SEAMS), len(SEAMS))
    occupation = sum((-1)**(size - 1) * size * multiplicity * Fraction(len(SEAMS), len(SEAMS) - avoiding)
                     for (size, avoiding), multiplicity in subsets.items() if size)
    return occupation * incident_probability


def quarter_swap_walk():
    """One marked port, with a quarter exchange after each uniformly booked seam."""
    walk = np.eye(PORTS)
    for a, b in SEAMS:
        chance = 1 / (4 * len(SEAMS))
        walk[a, a] -= chance
        walk[b, b] -= chance
        walk[a, b] += chance
        walk[b, a] += chance
    return walk


def return_and_coverage():
    subsets = subset_counts()
    ever = eventual_singleton(subsets)
    walk = quarter_swap_walk()
    results = []
    for n in APPOINTMENTS:
        histories = len(SEAMS)**n
        hist = untouched_histogram(n, subsets)
        if min(hist) < 0 or sum(hist) != histories:
            raise ArithmeticError("booking law lost an outcome")
        returns = np.linalg.matrix_power(walk, n)
        if np.ptp(returns.diagonal()) > 1e-11 or abs(returns.sum(axis=1) - 1).max() > 1e-11:
            raise ArithmeticError("quarter-swap address law violates symmetry or normalization")
        results.append({
            "bookings": n, "unordered_seam_sequences": str(histories),
            "sequences_by_untouched_count_0_to_12": list(map(str, hist)),
            "chance_one_coherent_port": hist[1] / histories,
            "chance_incomplete_coverage": (histories - hist[0]) / histories,
            "same_coherent_singleton_given_one_at_release": (5 / 6)**n,
            "same_committed_singleton_given_one_at_release": 1,
            "quarter_swap_terminal_port_given_start_0": np.round(returns[0], 12).tolist(),
        })
    return {"panels": results, "probability_ever_one_coherent_port": str(ever),
            "probability_ever_one_coherent_port_decimal": float(ever),
            "mean_additional_bookings_to_first_hit_given_one_coherent_port": 6,
            "quarter_swap_limiting_terminal_port_probability": "1/12"}


def occupation_law(p):
    return [comb(PORTS, k) * p**k * (1 - p)**(PORTS - k) for k in range(PORTS + 1)]
