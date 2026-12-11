"""Which of the three colour carriers responds with the weak centre of a bound star?"""

import argparse
from itertools import combinations, permutations
import json
from math import pi, sin
import numpy as np
from scipy.linalg import expm
from ....particles.standard_model.quark_channels import sheet, ANGLE, STEPS
from .complete_sphere import HERE, require


def run():
    gates, _, centre, centre_error = sheet()
    generators = (gates - gates.conj().transpose(0, 2, 1)) / (2j * sin(ANGLE))

    def coordinates(x):
        return np.r_[x.real.ravel(), x.imag.ravel()]

    target = np.diag([1, -1, 0, 0, 0])
    design = np.stack([coordinates(g) for g in generators], axis=1)
    coeff = np.linalg.lstsq(design, coordinates(target), rcond=None)[0]
    require(
        np.max(abs(np.einsum("i,ijk->jk", coeff, generators) - target)) < 1e-12,
        "Calibration",
    )
    parts = [
        expm(0.5j * pi * w * g / STEPS) for w, g in zip(coeff, generators, strict=True)
    ]
    turn = np.eye(5, dtype=complex)
    for gate in parts + parts[::-1]:
        turn = turn @ gate
    noncentral = np.linalg.matrix_power(turn, STEPS)
    noncentral_error = np.linalg.norm(noncentral - expm(1j * pi * target), 2)
    eps = np.zeros((3, 3, 3), int)
    for abc in permutations(range(3)):
        eps[abc] = (-1) ** sum(x > y for x, y in combinations(abc, 2))
    require(np.vdot(eps, eps) == 6, "Singlet norm")
    panels = []
    for i in range(3):
        view = np.moveaxis(eps, i, 0).reshape(3, 9)
        require(np.array_equal(view @ view.T, 2 * np.eye(3)), "Single-colour reduction")
        record = {}
        for name, gate, ideal, bound in [
            ("centre", centre, np.exp(2j * pi / 3), centre_error),
            ("noncentral", noncentral, -1 / 3, noncentral_error),
        ]:
            occupied = np.trace(view.T @ gate[:3, :3] @ view) / 6
            require(abs(occupied - ideal) <= bound + 1e-12, "Colour analyzer")
            # The four-stock preparation factors into the one-dimensional
            # three-colour singlet and the held lower weak stock.
            weak = np.array([[1, 0], [0, -1]])
            joint = np.kron(view @ view.T / 6, np.diag([0, 1]))
            same = np.trace(joint @ np.kron(gate[:3, :3], weak))
            require(abs(same + occupied) < 1e-12, "Weak-colour factorization")
            record[name] = {
                "occupied_singlet_tip_XY": [
                    round(float(occupied.real), 9),
                    round(float(occupied.imag), 9),
                ],
                "vacant_tip_signal_XY": [1, 0],
                "ideal_vacancy_relative_to_occupied_XY": [
                    round(float(ideal.real), 9),
                    round(float(-complex(ideal).imag), 9),
                ],
                "weak_colour_connected_moment": 0,
            }
        panels.append(record)
    require(
        all(
            np.array_equal(np.swapaxes(eps, a, b), -eps)
            for a, b in [(0, 1), (0, 2), (1, 2)]
        ),
        "Odd colour",
    )
    return {
        "three_tip_analyzers": panels,
        "each_tip_pair_swap": -1,
        "sign_on_singlet_central_loop_with_one_weak": -1,
        "distinct_removed_colour_orders_leaving_identical_empty_star": 6,
        "noncentral_compilation_error": round(float(noncentral_error), 12),
        "centre_compilation_error": round(float(centre_error), 12),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = run()
    p = HERE / "star-colour.json"
    if args.write:
        p.write_text(json.dumps(result, indent=2) + "\n")
    else:
        require(result == json.loads(p.read_bytes()), "Star readers differ")
    print(result["three_tip_analyzers"][0])
