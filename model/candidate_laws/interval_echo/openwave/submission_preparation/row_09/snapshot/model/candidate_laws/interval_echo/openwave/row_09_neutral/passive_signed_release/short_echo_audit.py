"""Independent full-rail vacuum and complete coherent clock check for the short echo."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.interval_echo.openwave.row_20_electric.guard_echo import (
    verify,
)
from model.candidate_laws.interval_echo.openwave.row_20_electric.guard_echo.short import (
    calendar,
    parity,
    validate,
)

from ..critical_emission import apparatus, emitter
from ..passive_decay.measure import compare_records

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
RECORD = HERE / "short_echo_audit.json"
LABELS = 2048
DIMERS = 3


def vacuum_witness(guide, degrees, balanced):
    """Pull the physical exchange word back through actual rail gates."""
    _, vacuum, holds = parity.mode_reader.analyzer(guide)
    nrails = len(degrees)
    physical = np.eye(2**nrails, dtype=complex)
    for port, duration in holds:
        if port % 2 == 0:
            gate = verify.native_layer(degrees[port : port + 2], 0, duration)
            acted_on = (port, port + 1)
        else:
            active = degrees[port - 1 : port + 3]
            half, _, _ = verify.guard_piece(active, duration / 2)
            swap = verify.native_layer(active, 0, np.pi)
            gate = swap @ half @ swap @ half
            acted_on = tuple(range(port - 1, port + 3))
        physical = validate.left_action(gate, acted_on, physical, nrails)
    leakage = float(np.linalg.norm(physical[np.ix_(~balanced, balanced)]))
    assert leakage < 1e-12
    supported = physical[np.ix_(balanced, balanced)]
    exchange_word = np.ones(1)
    for signed_level in vacuum:
        exchange_word = np.kron(exchange_word, np.array([1, signed_level]) / np.sqrt(2))
    return supported.conj().T @ exchange_word, leakage


def explicit_clock(period, z_end, label):
    """Sum every delay with independent convolution of four uniform clocks."""
    uniform = np.ones(LABELS) / LABELS
    weight = uniform.copy()
    for _ in range(3):
        weight = np.convolve(weight, uniform)
    coefficients = weight * np.exp(1j * label * np.arange(len(weight)))
    heisenberg = z_end.astype(complex)
    answer = np.zeros_like(heisenberg)
    for c in coefficients:
        answer += c * heisenberg
        heisenberg = period.conj().T @ heisenberg @ period
    return answer, len(coefficients)


def run():
    steps = calendar.calibrated(1)
    _, rails, degrees, pins = calendar.geometry(DIMERS)
    _, native, _, _ = validate.small_native(steps, degrees)
    raw_words = np.asarray(list(product((0, 1), repeat=2 * DIMERS)))
    balanced = (raw_words[:, 0::2] != raw_words[:, 1::2]).all(axis=1)
    ready = np.repeat(balanced, 4) & np.tile([False, False, False, True], len(balanced))
    period = native[np.ix_(ready, ready)]
    g = apparatus.Guide(DIMERS, "native", 1)
    reservoir = apparatus.Guide(DIMERS, "native", 0)
    ground, analyzed_leak = vacuum_witness(g, degrees, balanced)
    cold, prep_leak = vacuum_witness(reservoir, degrees, balanced)
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    global_parity = np.kron(np.kron(x, x), x)
    parent_read = np.kron(x, np.eye(4))
    z_near = np.kron(z, np.eye(4))
    z_far = np.kron(np.eye(4), z)
    ideal_parent_frame = np.eye(2**DIMERS)
    elapsed = 4 * DIMERS
    label = g.phi[0]
    target = label / g.period
    clock, delay_words = explicit_clock(period, z_far, label)
    reduced_clock = emitter.absorber(g, target)
    motion = np.linalg.matrix_power(g.r, elapsed)
    propagated = np.linalg.matrix_power(period, elapsed)
    parity_error = float(
        np.linalg.norm(period @ global_parity - global_parity @ period)
    )
    assert parity_error < 2e-12
    records = []
    for kind, initial in (("sham", cold), ("parent", z_near @ cold)):
        direct = propagated @ initial
        c = motion @ emitter.launch(reservoir, kind) @ motion.T
        for sign in (1, -1, None):
            projected = (
                direct
                if sign is None
                else (ideal_parent_frame + sign * parent_read) @ direct / 2
            )
            probability = abs(ground.conj().T @ clock @ projected) ** 2
            parent, conditioned = (
                (1.0, c) if sign is None else emitter.selected_parent(c, sign)
            )
            reduced = (
                0.0
                if conditioned is None
                else parent
                * emitter.three_exits(conditioned, reduced_clock, kind == "sham")[0]
            )
            residual = abs(probability - reduced)
            assert residual < 3e-11
            if kind == "sham":
                assert probability < 1e-20
            records.append(
                dict(
                    preparation=kind,
                    parent_record=sign,
                    direct=float(probability),
                    covariance=float(reduced),
                    absolute_error=float(residual),
                )
            )
    custody = (
        Path(__file__),
        Path(calendar.__file__),
        Path(parity.__file__),
        Path(validate.__file__),
        Path(verify.__file__),
        Path(emitter.__file__),
        Path(apparatus.__file__),
    )
    return dict(
        scope="Independent native small receiver verification, on unopened balanced arms",
        physical_rails=rails,
        prepared_reference_pins=pins,
        quantum_clock=dict(
            labels_per_register=LABELS, registers=4, distinct_delays=delay_words
        ),
        vacuum_witness_leakage=analyzed_leak,
        cold_preparation_leakage=prep_leak,
        parity_commutator_error=parity_error,
        vacuum_parity=float(np.vdot(ground, global_parity @ ground).real),
        cold_preparation_parity=float(np.vdot(cold, global_parity @ cold).real),
        complete_parent_bank=records,
        source_sha256={
            p.relative_to(ROOT).as_posix(): sha256(p.read_bytes()).hexdigest()
            for p in custody
        },
    )


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--acquire", type=Path)
    options = args.parse_args()
    records = run()
    canonical = json.loads(json.dumps(records, allow_nan=False))
    if options.acquire:
        with options.acquire.open("x") as archive:
            json.dump(canonical, archive, indent=2, allow_nan=False)
            archive.write("\n")
    else:
        compare_records(json.loads(RECORD.read_text()), canonical)
    residual = max(x["absolute_error"] for x in records["complete_parent_bank"])
    print(
        f"Three-dimer direct vacuum audit, largest probability difference {residual:.3g}"
    )


if __name__ == "__main__":
    main()
