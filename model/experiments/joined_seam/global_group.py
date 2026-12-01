"""Exact lifted and projective group checks for the joined stock."""

from itertools import product
import json
from pathlib import Path
import sys

import sympy as sp

from model.experiments.joined_seam.current_epoch import (
    FIELD,
    booked_turn,
    exact,
    oriented_cell_frames,
    port_generators,
    spatial_clock,
)


RECORDS = Path(__file__).with_name("global_group_records.json")
MODULI = (3, 2, 30)


def centre_exponents(label):
    """Colour and weak phases in units of a thirtieth of a turn."""
    colour, weak, phase = label
    return (10 * colour + 2 * phase) % 30, (15 * weak - 3 * phase) % 30


def cyclic_subgroup(generator, order):
    return {tuple(k * value % n for value, n in zip(generator, MODULI, strict=True))
            for k in range(order)}


def group_kernels():
    labels = tuple(product(*(range(n) for n in MODULI)))
    lifted_kernel = {label for label in labels if centre_exponents(label) == (0, 0)}
    ray_kernel = {label for label in labels if len(set(centre_exponents(label))) == 1}
    lifted_generator = (2, 1, 5)
    ray_generator = (1, 1, 1)
    assert len(lifted_kernel) == 6 and lifted_kernel == cyclic_subgroup(lifted_generator, 6)
    assert len(ray_kernel) == 30 and ray_kernel == cyclic_subgroup(ray_generator, 30)
    assert {centre_exponents(label)[0] for label in ray_kernel} == {0, 6, 12, 18, 24}
    assert centre_exponents((0, 1, 3)) == (6, 6)
    return {
        "label_moduli": MODULI,
        "lifted_cover_kernel_order": len(lifted_kernel),
        "lifted_cover_kernel_generator": lifted_generator,
        "fixed_load_ray_cover_kernel_order": len(ray_kernel),
        "fixed_load_ray_cover_kernel_generator": ray_generator,
        "fixed_load_scalar_exponents_in_trace_balanced_lift": [0, 6, 12, 18, 24],
        "primitive_scalar_witness_label": [0, 1, 3],
    }


def phases(n):
    """Root-of-unity phases for the primitive fifth-root witness and its inverse."""
    c = (sp.sqrt(5) - 1) / 4
    s = sp.sqrt(10 + 2 * sp.sqrt(5)) / 4
    unitary_phase = {0: sp.S.One, 1: c + sp.I * s, -1: c - sp.I * s}[n]
    assert sp.expand(unitary_phase * sp.conjugate(unitary_phase)) == 1
    return unitary_phase


def ray_and_mixed_load_records(frame):
    # Use the same source spatial mode, clock and held basis stock in both arms.
    # The clock output is a common local port index without a cell key.
    clock = spatial_clock(frame)
    address_weights = [sp.sympify(value) for value in clock["complete_address_probabilities"][1]["sine"]]
    records = {}
    for key, phase, copied in (("idle", phases(0), False), ("primitive_fifth_root", phases(1), False),
                               ("inverse_fifth_root", phases(-1), False), ("fifth_root_with_path_copy", phases(1), True)):
        cosine, sine = (sp.S.Zero, sp.S.Zero) if copied else (sp.re(phase), sp.im(phase))
        weights = {"closing_contact": [(1 + cosine) / 2, (1 - cosine) / 2],
                   "swap_parity": [(1 + sine) / 2, (1 - sine) / 2]}
        record = {"fixed_load_projector": ["1", "0"]}
        for name, pair in weights.items():
            joint = [[sp.expand(address * prob) for prob in pair] for address in address_weights]
            assert sp.expand(sum(sum(row) for row in joint)) == 1
            assert all(sp.expand(sum(row) - address) == 0 for row, address in zip(joint, address_weights, strict=True))
            record[name] = [str(x) for x in pair]
            record[name + "_by_port"] = [[str(x) for x in row] for row in joint]
        if copied:
            record["copied_cell_and_terminal_weights"] = {
                analyzer: {cell: ["1/4", "1/4"] for cell in ("active", "held")}
                for analyzer in weights
            }
        records[key] = record
    assert records["primitive_fifth_root"]["closing_contact"] == [str((3 + sp.sqrt(5)) / 8), str((5 - sp.sqrt(5)) / 8)]
    assert records["primitive_fifth_root"]["swap_parity"] == records["inverse_fifth_root"]["swap_parity"][::-1]
    return {"clock_stop_in_quarter_periods": 1, "clock_port_weights": list(map(str, address_weights)), "arms": records}


def amplitude_readout(entry):
    """Complete readout against a matched held rail and its two quadratures."""
    squared_norm = sp.expand(entry * sp.conjugate(entry))
    recorded = []
    for amplitude in (sp.re(entry), sp.im(entry)):
        outcomes = [(1 + squared_norm + 2 * amplitude) / 4, (1 + squared_norm - 2 * amplitude) / 4,
                    (1 - squared_norm) / 2]
        assert sp.expand(sum(outcomes)) == 1
        recorded.append(outcomes)
    return recorded


def cayley_control(frame, conjugate):
    generators = port_generators(frame, conjugate)
    cubic_trace = (935 + 1877 * sp.sqrt(5)) / 144
    for h in generators:
        matrix = exact(h)
        assert sp.trace(h) == 0 and sp.expand(sp.trace((matrix * matrix * matrix).to_Matrix()) - cubic_trace) == 0

    turn = booked_turn(generators[0], sp.Rational(1, 16)).to_Matrix()
    records = {}
    recovered = sp.zeros(turn.rows, turn.cols)
    for k, j in product(range(turn.rows), range(turn.cols)):
        if (k < 3) != (j < 3):
            assert turn[k, j] == 0
            continue
        real, imag = amplitude_readout(turn[k, j])
        recovered[k, j] = sp.expand(real[0] - real[1] + sp.I * (imag[0] - imag[1]))
        records[f"{k},{j}"] = [[str(prob) for prob in real], [str(prob) for prob in imag]]
    reconstructed_exact = exact(recovered)
    assert reconstructed_exact == exact(turn)
    det = sp.expand(FIELD.to_sympy(reconstructed_exact.det()))
    assert det != 1 and sp.expand(det * sp.conjugate(det)) == 1
    return {
        "port_gain": "1/16",
        "determinant_reconstructed_from_mixed_load_records": str(det),
        "raw_mixed_load_probabilities_by_row_and_column": records,
        "raw_outcome_order": ["plus", "minus", "complement"],
        "trace_cube_every_port": str(cubic_trace),
        "phase_cubic_coefficient_every_port": str(sp.expand(-cubic_trace / 12)),
    }


def run():
    frame, conjugate = oriented_cell_frames()
    return {
        "kernels": group_kernels(),
        "phase_readout": ray_and_mixed_load_records(frame),
        "cayley_control": cayley_control(frame, conjugate),
    }


if __name__ == "__main__":
    result = json.dumps(run(), indent=2) + "\n"
    if sys.argv[1:] == ["--check"]:
        assert RECORDS.read_text() == result
    else:
        print(result, end="")
