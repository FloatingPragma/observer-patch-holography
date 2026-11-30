"""Compute the matter representations and a phase readout of the prepared six-column code."""

import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, expm

from .collective_port_current import address_response, encoded_columns


RESULT = Path(__file__).with_name("current-matter-readout.json")


def coordinates(matrices):
    flat = np.asarray(matrices).reshape(len(matrices), -1)
    return np.hstack((flat.real, flat.imag))


def isolated_basis(brackets, active):
    # Isolate one block and verify every resulting operator belongs to the
    # joint derived algebra. This rules out two responding blocks locked together.
    block = brackets[:, active, active]
    _, singular, rows = np.linalg.svd(coordinates(block), full_matrices=False)
    rows = rows[singular > 1e-10]
    basis = (rows[:, :9] + 1j * rows[:, 9:]).reshape(-1, 3, 3)
    isolated = np.zeros((len(rows), 6, 6), dtype=complex)
    isolated[:, active, active] = basis
    actual, targets = coordinates(brackets).T, coordinates(isolated).T
    weights = np.linalg.lstsq(actual, targets, rcond=1e-10)[0]
    np.testing.assert_allclose(actual @ weights, targets, atol=2e-13, rtol=0)
    return -1j * basis


def operator_sectors(colour, weak):
    """Read Casimirs of all complex operators by the actual commutator action."""
    identity = np.eye(6)
    casimirs = []
    for menu in (colour, weak):
        action = np.array([np.kron(h, identity) - np.kron(identity, h.T) for h in menu])
        casimirs.append((action @ action).sum(axis=0))
    # This weighted combination has distinct eigenvalues for the label pairs below.
    spectrum, eigenvectors = np.linalg.eigh(10 * casimirs[0] + casimirs[1])
    sectors = [(0, 0, 2), (3, 0, 8), (0, 2, 3), (0, 6, 5), (4 / 3, 2, 18)]
    expected = sorted(10 * c + w for c, w, dimension in sectors for _ in range(dimension))
    np.testing.assert_allclose(spectrum, expected, atol=3e-12, rtol=0)
    # Verify both individual labels on the joint eigenspaces as well.
    for c, w, dimension in sectors:
        vectors = eigenvectors[:, np.isclose(spectrum, 10 * c + w, atol=1e-10)]
        assert vectors.shape[1] == dimension
        np.testing.assert_allclose(casimirs[0] @ vectors, c * vectors, atol=3e-12, rtol=0)
        np.testing.assert_allclose(casimirs[1] @ vectors, w * vectors, atol=3e-12, rtol=0)
    return [
        {"colour_casimir": str(c) if c != 4 / 3 else "4/3", "weak_casimir": w, "dimension": d}
        for c, w, d in sectors
    ]


def run():
    odd, _, projectors, _ = address_response()
    zero = np.zeros((3, 3))
    currents = odd + np.array([block_diag(1j * p, zero) for p in projectors])
    brackets = np.array([a @ b - b @ a for a, b in combinations(currents, 2)])
    colour = isolated_basis(brackets, slice(0, 3))
    weak = isolated_basis(brackets, slice(3, 6))
    assert (len(colour), len(weak)) == (8, 3)
    # Conventional fundamental colour normalization Tr(Ta Tb) = delta_ab / 2.
    colour /= np.sqrt(2)
    np.testing.assert_allclose((colour @ colour).sum(axis=0), 4 * np.eye(3) / 3, atol=2e-13)
    # Fix the rank-one scale by the generator bracket of the encoded response.
    bracket_scale = np.linalg.norm(weak[0] @ weak[1] - weak[1] @ weak[0])
    weak /= bracket_scale
    np.testing.assert_allclose((weak @ weak).sum(axis=0), 2 * np.eye(3), atol=2e-13)
    np.testing.assert_allclose(np.linalg.eigvalsh(weak[0]), [-1, 0, 1], atol=2e-13)
    weak_turn = block_diag(np.eye(3), expm(2j * np.pi * weak[0]))
    np.testing.assert_allclose(weak_turn, np.eye(6), atol=2e-13)

    # Use a traceless Cartan path in the isolated colour algebra. Its endpoint
    # happens to coincide on this representation with a central U(1) phase.
    cartan = np.diag([1, 1, -2])
    fit = coordinates(colour).T
    target = coordinates([cartan]).ravel()
    np.testing.assert_allclose(fit @ np.linalg.lstsq(fit, target, rcond=None)[0], target, atol=2e-13)
    centre = block_diag(expm((2j * np.pi / 3) * cartan), np.eye(3))
    omega = np.exp(2j * np.pi / 3)
    np.testing.assert_allclose(centre, block_diag(omega * np.eye(3), np.eye(3)), atol=2e-13)

    code = encoded_columns().reshape(-1, 6)
    left, right = np.eye(6)[[0, 3]]
    source = (left + right) / np.sqrt(2)
    quadrature = code @ ((left + 1j * right) / np.sqrt(2))
    xy = [
        abs(np.vdot(quadrature, code @ (turn @ source))) ** 2
        for turn in (centre, centre.conj().T, weak_turn)
    ]
    expected = [(2 - np.sqrt(3)) / 4, (2 + np.sqrt(3)) / 4, 0.5]
    np.testing.assert_allclose(xy, expected, atol=2e-13)
    return {
        "derived_directions_on_first_second_logical_blocks": [8, 3],
        "colour_quadratic_casimir_by_block": ["4/3", "0"],
        "weak_quadratic_casimir_by_block": [0, 2],
        "weak_cartan_weights_by_block": [[0, 0, 0], [-1, 0, 1]],
        "relative_colour_centre_phase_in_turns_by_block": ["1/3", "0"],
        "weak_two_pi_is_identity_on_all_six_columns": True,
        "prepared_quadrature_probability_colour_forward_inverse_weak_two_pi": np.round(xy, 9).tolist(),
        "operator_space_joint_casimir_dimensions": operator_sectors(
            [block_diag(h, zero) for h in colour], [block_diag(zero, h) for h in weak]
        ),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = run()
    if args.write:
        RESULT.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    elif json.loads(RESULT.read_bytes()) != receipt:
        raise ValueError("Matter readout differs from its deposited result")
    print(json.dumps(receipt, indent=2))
