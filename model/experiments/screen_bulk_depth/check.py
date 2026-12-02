"""Check the two-depth signed records for Interval Echo and Reciprocal Seam."""

import argparse
from collections import Counter
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import diags, eye
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.interval_echo import candidate as interval_echo
from model.executable_model.carrier import federation


REFERENCE = 47
WAIT = 1 / 64


def detector_columns(board, gateway):
    """Form the unnormalized three-gateway and nine-interior profiles."""
    columns = np.zeros((board.n, 2), dtype=np.int64)
    columns[:, 0] = gateway
    columns[:, 1] = ~gateway
    return columns.reshape(board.cells, 12, 2)


def local_read(board, energy, columns, source, receiver):
    """Read the neighbour's interior amplitude against the parked stock."""
    launch = np.zeros(board.n)
    target = np.zeros(board.n)
    launch[12 * source:12 * (source + 1)] = columns[source, :, 0] / sqrt(3)
    target[12 * receiver:12 * (receiver + 1)] = columns[receiver, :, 1] / 3
    amplitude = target @ expm_multiply(-1j * WAIT * energy, launch)
    plus = abs(1 + amplitude) ** 2 / 4
    minus = abs(1 - amplitude) ** 2 / 4
    return {
        "elapsed_clock_units": WAIT,
        "plus": plus,
        "minus": minus,
        "quiet": 1 - plus - minus,
        "quadratic_coefficient_estimate": -2 * (plus - minus) / WAIT**2,
        "taylor_error_bound": 7**4 * WAIT**2 / 12,
    }


def check_level(level):
    board = federation(level)
    gateway = np.zeros(board.n, dtype=bool)
    for a, b in board.external:
        gateway[[a, b]] = True
    columns = detector_columns(board, gateway)
    np.testing.assert_array_equal(columns.sum(axis=1), np.broadcast_to([3, 9], (board.cells, 2)))
    laplacian = board.laplacian()
    echo_energy = interval_echo.generator(board) - REFERENCE * eye(board.n, format="csr")
    np.testing.assert_array_equal(
        (echo_energy - laplacian / 2 - (48 - REFERENCE) * eye(board.n, format="csr")).data, []
    )
    reciprocal_energy = laplacian / 2 + diags(8 * board.degree - REFERENCE)
    second = [(2 * h) @ (2 * h) for h in (echo_energy, reciprocal_energy)]

    bound_counts = Counter()
    asymmetry = None
    initial = None
    for a, b in [(a, b) for u, v in board.external for a, b in ((u, v), (v, u))]:
        first, second_owner = a // 12, b // 12
        first_rows = slice(12 * first, 12 * (first + 1))
        second_rows = slice(12 * second_owner, 12 * (second_owner + 1))
        d_a, d_b = [sum(x // 12 == p // 12 and not gateway[x]
                        for x in board.neighbours[p]) for p in (a, b)]
        # In units of the twice-generator, a gateway diagonal is 2(51-E)
        # at either end for both laws. The gateway edge has weight -1.
        expected = [[-4 * (51 - REFERENCE) + 10 - d_a - d_b, d_a], [d_b, 0]]
        for square in second:
            actual = columns[second_owner].T @ square[second_rows, first_rows] @ columns[first]
            np.testing.assert_array_equal(actual, expected)
        bound_counts[d_b] += 1
        if initial is None:
            initial = (first, second_owner, d_b)
        if asymmetry is None and d_a != d_b:
            asymmetry = {
                "gateway_ports": [a, b],
                "interior_neighbour_counts": [d_a, d_b],
                "scaled_curvature_numerators": expected,
                "reference_independent_singular_value_gap_lower_bound": abs(d_a - d_b) / (4 * sqrt(27)),
            }

    first, second_owner, paths = initial
    exact = paths / (4 * sqrt(27))
    distributions = {}
    for law, energy in (("Interval Echo", echo_energy), ("Reciprocal Seam", reciprocal_energy)):
        observed = local_read(board, energy, columns, first, second_owner)
        if abs(observed["quadratic_coefficient_estimate"] - exact) > observed["taylor_error_bound"] + 1e-12:
            raise ValueError("Held finite-wait read disagrees with two-hop coefficient")
        distributions[law] = observed
    return {
        "level": level,
        "native_observers": board.cells,
        "directed_gateways_checked": len(board.external) * 2,
        "receiving_interior_neighbour_histogram": dict(bound_counts),
        "first_gateway_observer_pair": [first, second_owner],
        "signed_curvature_exact_numerator_over_4sqrt27": paths,
        "signed_curvature": exact,
        "separable_product_prediction": 0,
        "frame_invariance_witness": asymmetry,
        "measured_detector_distributions": distributions,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", required=True, type=Path)
    args = cli.parse_args()
    receipt = {
        "scope": "One stock on the blank carrier, a fixed held phase reference, and normalized local gateway/interior profiles",
        "interval_echo_wait": "Registered one-load free generator L/2 + 48 I, including degree correction",
        "reciprocal_seam_wait": "Continuous sum of established native isolated blank contacts, H = L/2 + 8 diag(degree)",
        "law_match": "Every compared cross-owner curvature block is identical because the two generators differ only at the interior ports in the diagonal",
        "levels": [check_level(level) for level in range(3)],
    }
    args.output.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
