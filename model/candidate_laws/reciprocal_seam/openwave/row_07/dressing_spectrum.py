"""Passive path-port readings for a coherent lift of a deterministic field record.

In the reference arm's input frame let the relative map send |x> to
w(x)|x+d>, with |w(x)|=1 on the rational field and meter coordinates. For
d != 0 the records x+k*d are distinct for all integer k. An eigenvector
would have constant norm along each such orbit and cannot be normalized.
This argument also applies with a spectator quantum reference.

Let N be the longest consecutive occupied run in any orbit of d in the
input support. Write a_k for the norm of the amplitude at readout k.
Cauchy-Schwarz bounds the absolute path overlap by the sum of a_k*a_(k+1)
over occupied links. On each run this quadratic form has a tridiagonal
matrix with 1/2 on its adjacent diagonals. Its sine eigenvectors have
eigenvalues cos(j*pi/(N+1)), j=1,...,N for a run of length N. Summing
the norm weights of the runs gives the bound cos(pi/(N+1)). Purification
extends the result to mixed inputs with the same support. A normalized
sine packet on the longest run attains the bound. Recursively matching
its phases to w sets either sign or any other port angle.

The controls below use integer coordinates k on a nonzero orbit. Neither
the coherent field preparation nor its path recombiner is a source event.
"""

import argparse
import cmath
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path

import sympy as sp

from ...electric import ElectricField
from ..receipts import matches
from ..row_04.local_visibility import aperture
from ..row_04.released_phase import field_word


RECEIPT = Path(__file__).with_name("dressing-spectrum.json")


def populations(arm):
    """Unnormalized standalone field counts at each record."""
    return {k: sp.expand_complex(value * sp.conjugate(value)).simplify()
            for k, value in arm.items()}


def translate(packet, weights, step):
    """Apply the relative deterministic record map with a declared coherent lift."""
    if set(packet) != set(weights):
        raise ValueError("Each occupied record needs its own lift phase.")
    if any(value != 1 for value in populations(weights).values()):
        raise ValueError("A lift phase must have unit modulus.")
    return {k + step: weight * packet[k] for k, weight in weights.items()}


def detector_ports(reference, exchanged):
    """Born weights in both balanced path ports on independent copies."""
    norm = sum(populations(reference).values())
    if not norm or norm != sum(populations(exchanged).values()):
        raise ValueError("The arms must have the same positive norm.")
    ports = {}
    for analyzer, setting in (("x", 1), ("y", -sp.I)):
        for name, sign in (("plus", 1), ("minus", -1)):
            output = {k: reference.get(k, 0) + sign * setting * exchanged.get(k, 0)
                      for k in reference.keys() | exchanged.keys()}
            ports[f"{analyzer}_{name}"] = sum(populations(output).values()) / (4 * norm)
    return ports


def finite_controls(length=31):
    """Compare reference phase changes at identical standalone field counts."""
    if length < 2:
        raise ValueError("The phase control needs two or more occupied records.")
    plus = dict.fromkeys(range(length), sp.Integer(1))
    minus = {k: (-1) ** k for k in plus}
    # -i per prepared record gives positive imaginary overlap with a right shift.
    quarter = {k: (-sp.I) ** k for k in plus}
    baseline = translate(plus, plus, 1)
    controls = {}
    for name, packet in (("flat", plus), ("alternating", minus), ("quarter_turn", quarter)):
        exchange = translate(packet, plus, 1)
        if populations(packet) != populations(plus) or populations(exchange) != populations(baseline):
            raise ValueError("The field-count controls acquired different marginals.")
        controls[name] = detector_ports(packet, exchange)

    # Common passive recharting of both arms rewrites the link phases too.
    gauge = {k: (sp.Rational(3, 5) + sp.I * sp.Rational(4, 5)) ** (k % 3)
             for k in range(length + 1)}
    recharted = {k: gauge[k] * quarter[k] for k in quarter}
    weights = {k: gauge[k + 1] * sp.conjugate(gauge[k]) for k in quarter}
    if detector_ports(recharted, translate(recharted, weights, 1)) != controls["quarter_turn"]:
        raise ValueError("Passive field recharting changed a detector probability.")

    controls["sharp_displaced"] = detector_ports({0: 1}, {1: 1})
    for name, phase in (("coincident_plus", 1), ("coincident_minus", -1), ("coincident_i", sp.I)):
        controls[name] = detector_ports({0: 1}, translate({0: 1}, {0: phase}, 0))
    return {name: {port: str(p) for port, p in obs.items()} for name, obs in controls.items()}


def sine_control(length):
    """A two-port check of the optimal negative reading with nonconstant link phases."""
    if length < 1:
        raise ValueError("A nonempty orbit segment is required.")
    weights = [cmath.rect(1, (k % 5 + 1) / 7) for k in range(length)]
    state = []
    phase = 1
    for k, w in enumerate(weights):
        state.append(math.sqrt(2 / (length + 1)) * math.sin((k + 1) * math.pi / (length + 1)) * phase)
        phase = -w * phase
    fixed = state + [0]
    moved = [0] + [w * a for w, a in zip(weights, state, strict=True)]
    minus_port = sum(abs(a - b) ** 2 for a, b in zip(fixed, moved, strict=True)) / 4
    y_plus = sum(abs(a - 1j * b) ** 2 for a, b in zip(fixed, moved, strict=True)) / 4
    bound = math.cos(math.pi / (length + 1))
    if abs(2 * minus_port - 1 - bound) > 1e-12 or abs(y_plus - 0.5) > 1e-12:
        raise ValueError("The finite packet failed its two-port calibration.")
    return {"occupied_records": length, "absolute_overlap_bound": round(bound, 12),
            "x_minus": round(minus_port, 12), "y_plus": round(y_plus, 12)}


def initial_field(chart, base, offset):
    flux = {edge: base.read(*edge) + value
            for edge, value in zip(chart.edges, offset[:len(chart.edges)], strict=True)}
    field = ElectricField(chart.edges, flux, faces=chart.faces)
    for face, value in zip(chart.faces, offset[len(chart.edges):], strict=True):
        field._magnetic[face] = base._magnetic[face] + value
    if field.divergence() != base.divergence():
        raise ValueError("The phase reference changed the initial charge readout.")
    return field


def terminal_record(chart, arm):
    electric, magnetic = field_word(chart, arm.field)
    return tuple(arm.stocks[p] for p in chart.sites), electric + magnetic


def replay_packet(case, chart, stocks, base, words):
    """Run each definite-input component through both matter and field schedules."""
    from .exchange_routes import SCHEDULES, replay

    relative = case.input_displacement
    step = int(any(relative))
    # A purely magnetic perturbation also tests a coincident route off its baseline.
    direction = relative if step else (0,) * len(chart.edges) + (1,) + (0,) * (len(chart.faces) - 1)
    if len(direction) != len(chart.edges) + len(chart.faces):
        raise ValueError("The relative map has a different coordinate domain.")
    reference = {}
    exchanged = {}
    reference_amplitudes = {}
    exchanged_amplitudes = {}
    packet = {-1: 1, 0: -1, 1: sp.I}
    arms = ((reference, reference_amplitudes, words["reference"]),
            (exchanged, exchanged_amplitudes, words[case.name]))
    for k in (-1, 0, 1, 2):
        field = initial_field(chart, base, [k * x for x in direction])
        for records, amplitudes, word in arms:
            arm = replay(chart, stocks, field, word, SCHEDULES[case.schedule])
            records[k] = terminal_record(chart, arm)
            if k in packet:
                amplitudes[records[k]] = packet[k] * arm.amplitude
        field_shift = tuple(b - a for a, b in zip(reference[k][1], exchanged[k][1], strict=True))
        if field_shift != tuple(case.displacement):
            raise ValueError("The complete field difference depended on the incoming dressing.")

    if any(exchanged[k] != reference[k + step] for k in packet) or len(set(reference.values())) != 4:
        raise ValueError("The displaced reference failed to match full terminal readouts.")
    ports = detector_ports(reference_amplitudes, exchanged_amplitudes)
    return {port: str(p) for port, p in ports.items()}


def unsigned_product_overlap(amplitudes, shift):
    """Contract a real product packet with its zero-extended lattice translation."""
    norm = math.fsum(a * a for a in amplitudes)
    if not norm:
        raise ValueError("The field preparation must have positive norm.")
    overlap = 1.0
    for step in shift:
        # A real autocorrelation has the same value at opposite offsets.
        shifted = amplitudes[abs(step):]
        overlap *= math.fsum(a * b for a, b in zip(amplitudes, shifted)) / norm
    return overlap


def common_preparation(cases, chart, stocks, base, words, length=31):
    """One Gauss-compatible packet and one phase convention for all six paths.

    The nonzero input shifts generate a lattice with four independent basis
    vectors. On its L^4 box prepare amplitude (-1)^sum(k)/L^2. The two
    arm populations overlap on (L-1)*L^3 records for each unit shift;
    every shared record contributes the negative product. For the product
    of the four alternating sine packets the one-axis overlap is instead
    -cos(pi/(L+1)). Every other coordinate contributes its norm, one.
    """
    from .exchange_routes import SCHEDULES, replay

    columns = sp.Matrix([c.input_displacement for c in cases]).T
    pivots = columns.rref()[1]
    basis = columns[:, list(pivots)]
    independent_rows = list(basis.T.rref()[1])
    minor = basis[independent_rows, :]
    coordinates = minor.inv() * columns[independent_rows, :]
    if len(pivots) != 4 or basis * coordinates != columns:
        raise ValueError("The four rational field directions must span every declared route.")
    modes = []
    for axis in range(len(cases)):
        coeffs = list(coordinates[:, axis])
        if any(c.is_integer is not True for c in coeffs) or sum(map(abs, coeffs)) > 1:
            raise ValueError("The route does not translate by one signed lattice basis vector or zero.")
        modes.append([int(c) for c in coeffs])
    basis_vectors = [cases[i].input_displacement for i in pivots]
    # Gauss is linear. Checking each generator leaves every tensor-product
    # input on the same initial charge fiber, including unenumerated widths.
    for generator in basis_vectors:
        initial_field(chart, base, generator)
    if length < 2:
        raise ValueError("The common reference needs at least two records per axis.")
    controls = []
    small_ports = {}
    for schedule, ticks in SCHEDULES.items():
        group = [c for c in cases if c.schedule == schedule]
        arms = {name: {} for name in ("reference", *(c.name for c in group))}
        for k in product(range(2), repeat=len(pivots)):
            offset = [sum(v for v, bit in zip(row, k, strict=True) if bit)
                      for row in zip(*basis_vectors, strict=True)]
            field = initial_field(chart, base, offset)
            amplitude = (-1) ** sum(k)
            for name, outputs in arms.items():
                arm = replay(chart, stocks, field, words[name], ticks)
                record = terminal_record(chart, arm)
                if record in outputs:
                    raise ValueError("The forward clock identified two distinct prepared records.")
                outputs[record] = amplitude * arm.amplitude
        for case in group:
            small_ports[case.name, schedule] = detector_ports(arms["reference"], arms[case.name])
    sine_packet = [(-1)**k * math.sin((k + 1) * math.pi / (length + 1)) for k in range(length)]
    sine_probabilities = {}
    for case, coeffs in zip(cases, modes, strict=True):
        # A nonzero unit step flips the lattice character; the identity fixes it.
        moved = any(coeffs)
        p_minus = sp.Rational(3, 4) if moved else 0
        ports = small_ports[case.name, case.schedule]
        if (ports["x_minus"] != p_minus or ports["x_plus"] != 1 - p_minus
                or ports["y_plus"] != sp.Rational(1, 2) or ports["y_minus"] != sp.Rational(1, 2)):
            raise ValueError("The common reference failed its complete sixteen-input replay.")
        overlap = unsigned_product_overlap(sine_packet, coeffs)
        expected = -math.cos(math.pi / (length + 1)) if moved else 1
        if not math.isclose(overlap, expected, rel_tol=0, abs_tol=1e-12):
            raise ValueError("The common unsigned sine packet missed its predicted overlap.")
        sine_minus = round((1 - overlap) / 2, 12)
        sine_probabilities[moved] = sine_minus
        controls.append({"route": case.name, "clock": case.schedule, "lattice_shift": coeffs,
                         "two_per_axis_x_minus": str(p_minus),
                         "sine_packet_x_minus": sine_minus,
                         "flat_packet_x_minus": str(1 - sp.Rational(1, 2 * length)) if moved else "0"})
    return {"rational_rank": len(pivots), "basis": [[cases[i].name, cases[i].schedule] for i in pivots],
            "independent_coordinate_rows": independent_rows, "minor_determinant": str(minor.det()),
            "axis_length": length, "occupied_records": length ** len(pivots),
            "y_plus_each_route": "1/2", "sine_packet_displaced_x_minus": sine_probabilities[True],
            "sine_packet_coincident_x_minus": sine_probabilities[False], "route_comparisons": controls}


def route_receipt(case, chart, stocks, base, words):
    displacement = case.input_displacement
    first = next((i for i, value in enumerate(displacement) if value), None)
    if (first is not None) != any(case.displacement) or int(first is None) != case.sharp_overlap:
        raise ValueError("The input and output comparisons disagree about the field record.")
    return {"route": case.name, "clock": case.schedule, "coordinates": len(displacement),
            "relative_input_displacement_sha256_csv_rationals":
                sha256(",".join(map(str, displacement)).encode("ascii")).hexdigest(),
            "first_nonzero_index": first,
            "first_nonzero_value": str(displacement[first]) if first is not None else None,
            "unsigned_swap_and_field_lift": "displaced" if first is not None else "identity",
            "exact_minus_eigenstate_with_arbitrary_lift":
                "excluded" if first is not None else "iff some admissible record has relative phase -1",
            "sharp_field_path_overlap_modulus": case.sharp_overlap,
            "three_record_unsigned_ports": replay_packet(case, chart, stocks, base, words)}


def build():
    from .exchange_routes import native_cases, prepare, route_words

    chart = aperture()
    stocks, base = prepare(chart, (5, 5))
    words = route_words()
    cases = native_cases()
    routes = [route_receipt(case, chart, stocks, base, words) for case in cases]
    if not any(row["first_nonzero_index"] is not None for row in routes):
        raise ValueError("The calibrated routes contain no nonzero relative displacement.")
    return {"relative_map": "reference inverse after exchange on orthogonal rational field records",
            "phase_and_packet_origin": "declared comparison preparations",
            "routes": routes,
            "finite_reference": {"occupied_records": 31, "probabilities": finite_controls()},
            "common_unsigned_reference": common_preparation(cases, chart, stocks, base, words),
            "optimal_negative_port": [sine_control(n) for n in (1, 2, 7, 31, 127)]}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true", help="regenerate the committed receipt")
    mode.add_argument("--verify", action="store_true", help="compare against the committed receipt (default)")
    args = parser.parse_args()
    result = build()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    elif not matches(RECEIPT, result):
        raise SystemExit("Electric dressing spectrum receipt differs from replay.")
    print(f"Verified the electric dressing comparison on {len(result['routes'])} route/clock pairs.")


if __name__ == "__main__":
    main()
