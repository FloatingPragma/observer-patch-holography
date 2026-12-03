"""Resolve the mass-operator commutant on the native single-stock code."""

import argparse
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from model.experiments.joined_seam.current_epoch import oriented_cell_frames

OUT = Path(__file__).with_name("gauge-mass-constraints.json")


def port_service():
    slow, fast = (np.asarray(m.evalf(), dtype=float).T for m in oriented_cell_frames())
    sigma = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    turns = []
    for v, w in zip(slow, fast):
        v = v / np.linalg.norm(v)
        w = w / np.linalg.norm(w)
        x, y, z = v
        cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        h = np.zeros((5, 5), complex)
        h[:3, :3] = (np.eye(3) - np.outer(v, v) - 1j * cross) / 2
        h[3:, 3:] = -(np.eye(2) + np.einsum("i,ijk->jk", w, sigma)) / 2
        turns.append(h)
    return turns


def commuting_dimension(operators):
    n = len(operators[0])
    equations = np.concatenate(
        [np.kron(h, np.eye(n)) - np.kron(np.eye(n), h.T) for h in operators]
    )
    singular = np.linalg.svd(equations, compute_uv=False)
    return n * n - int((singular > 1e-8).sum())


def measure():
    current = port_service()
    co = np.asarray(current).reshape(12, -1)
    assert np.linalg.matrix_rank(co) == 12
    # Taking linear combinations of the full accessible service preserves the basis used to test M.
    residual = 0
    for a, b in combinations(current, 2):
        comm = 1j * (a @ b - b @ a)
        parameter = np.linalg.lstsq(co.T, comm.ravel(), rcond=None)[0]
        residual = max(residual, np.linalg.norm(parameter @ co - comm.ravel()))
    assert residual < 1e-10
    em = np.diag([1 / 3, 1 / 3, 1 / 3, 0, -1])
    col = []
    for h in current:
        t = np.zeros((5, 5), complex)
        t[:3, :3] = h[:3, :3] - np.trace(h[:3, :3]) * np.eye(3) / 3
        col.append(t)
    full = commuting_dimension(current)
    broken = commuting_dimension(col + [em])
    assert (full, broken) == (2, 3)
    # Explicit independent mass choices commute with every measured port.
    for colour, weak in product([1.0, 5.0], [2.0, 11.0]):
        m = np.diag([colour] * 3 + [weak] * 2)
        assert all(np.linalg.norm(h @ m - m @ h) < 1e-11 for h in current)
    # The average of the twelve compiled port comparisons supplies the hypercharge direction.
    hypercharge = np.mean(current, axis=0)
    assert np.allclose(hypercharge, np.diag([1 / 3] * 3 + [-1 / 2] * 2))
    rng = np.random.default_rng(202612038)
    classes = []
    shots = 1 << 18
    for occupation in product((0, 1), repeat=5):
        y = float(np.array(occupation) @ hypercharge.diagonal().real)
        amplitude = np.exp(2j * np.pi * y)
        clicks = [
            int(rng.binomial(shots, (1 + s) / 2))
            for s in (amplitude.real, amplitude.imag)
        ]
        observed = np.array(clicks) * 2 / shots - 1
        measured_class = (
            int(round(6 * np.arctan2(observed[1], observed[0]) / (2 * np.pi))) % 6
        )
        expected = int(round(6 * y)) % 6
        assert measured_class == expected
        classes.append(
            {
                "occupation": list(occupation),
                "electric_charge": round(
                    float(np.array(occupation) @ em.diagonal()), 6
                ),
                "Y": round(y, 6),
                "sixth_turn_character": measured_class,
                "XY_bright": clicks,
            }
        )
    split = np.diag([1.0, 2.0, 1.0, 3.0, 3.0])
    return {
        "visible_port_rank": 12,
        "commissioned_hypercharge_character_readouts": classes,
        "character_shots_per_quadrature": shots,
        "pair_commutators_checked": 66,
        "commutator_projection_residual_below": 1e-10,
        "real_mass_parameters_one_copy_unbroken": full,
        "real_mass_parameters_one_copy_colour_and_Q": broken,
        "three_equivalent_families_real_mass_parameters_before_breaking": 9 * full,
        "unequal_colour_mass_test_largest_commutator": round(
            max(np.linalg.norm(h @ split - split @ h) for h in current), 10
        ),
        "explanation": "An invariant Hermitian rest or gap operator on one faithful colour-triplet plus weak-doublet stock is scalar on each irreducible block. Three independent family copies permit a Hermitian 3x3 matrix per block, by Schur's lemma. After breaking, the two weak charges can be distinguished. Spin, release and a common physical vacuum are separate hypotheses.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure()
    if args.verify:
        if json.loads(OUT.read_bytes()) != result:
            raise ValueError("Gauge-invariant mass constraints changed")
        print(
            "Verified 12 port directions, 66 brackets and the two mass-operator commutants."
        )
    else:
        print(json.dumps(result, indent=2))
