"""Distinguish local colour, phase, flavour and scalar hypotheses with registered seams."""
from itertools import combinations, permutations

import numpy as np

from model.candidate_laws.interval_echo.clock import material_replay
from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import cell, federation
from model.experiments.interval_echo_clock.publication import SCHEDULE
from model.experiments.interval_echo_consensus.signed_effects.sequential import grid_binomial
from model.experiments.mamenas_visser.__main__ import overlap_records, rank_one
from model.experiments.mamenas_visser.clock_bridge import SEEDS
from model.experiments.mamenas_visser.defect_field import SHOTS, bank

from ..__main__ import CONTRAST, EDGE


def grid_read(rng, shots, chance):
    """A click bank drawn with integers only, so a seed gives the same counts on every platform."""
    if not -1e-11 <= chance <= 1 + 1e-11:
        raise ArithmeticError(f"invalid detector probability {chance}")
    chance = float(np.clip(round(float(chance), 12), 0, 1)) + 0.0
    clicks = grid_binomial(rng, shots, chance)
    return {"born_probability": chance, "yes": clicks, "no": shots - clicks}


def internal_doublet(rng):
    """Read two signed internal transitions and polarization on the same clocked plane."""
    labs = []
    for seed in SEEDS:
        calibration = overlap_records(rank_one(np.eye(3)[0]), mv.SECTORS[1]/3, rng, SHOTS, alpha=.005,
                                      reader=grid_read)
        gates = mv.seam_kraus(EDGE, np.sqrt(calibration["phi_estimate"]))
        turn = gates[0][:3, :3].real
        axis = np.array([turn[2, 1]-turn[1, 2], turn[0, 2]-turn[2, 0], turn[1, 0]-turn[0, 1]])
        axis /= np.linalg.norm(axis)
        x = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
        x /= np.linalg.norm(x)
        y = np.cross(axis, x)
        angle = round(float(np.arctan2(y @ turn @ x, x @ turn @ x)), 12)
        sources = {"x": x, "y": y, "axis": axis, "plus": (x+1j*y)/np.sqrt(2), "minus": (x-1j*y)/np.sqrt(2)}
        stocks = {k: rank_one(v) for k, v in sources.items()}
        clock = material_replay(federation(0), SCHEDULE, seed=seed)
        bits = [r["tick"] for r in clock["local_events"]]
        records, used = [], []
        for bit in bits:
            used.append(bit)
            if not bit:
                continue
            stocks = {k: mv.channel(gates, rho) for k, rho in stocks.items()}
            settings = {"x_to_y": ("x", y), "y_to_x": ("y", x), "axis_to_y": ("axis", y),
                        "x_to_diagonal": ("x", (x+y)/np.sqrt(2)), "plus_on_plus": ("plus", sources["plus"]),
                        "minus_on_plus": ("minus", sources["plus"])}
            records.append({k: grid_read(rng, SHOTS, mv.probability(stocks[src], rank_one(det)))
                            for k, (src, det) in settings.items()})
            if len(records) == 3:
                break
        if len(records) != 3 or clock["reunion"]["traveller"] != sum(bits):
            raise ArithmeticError("the accepted clock record is incomplete")
        off = mv.channel(mv.seam_kraus(EDGE, 0.), rank_one(x))
        labs.append({"clock_seed": seed, "published_bits_used": used, "booking": calibration,
                     "angle_per_tick": angle, "basis_x_y_axis": [v.round(12).tolist() for v in (x, y, axis)],
                     "accepted_tick_records": records, "zero_contrast_x_to_y": grid_read(rng, SHOTS, mv.probability(off, rank_one(y)))})
    return labs


def sector_charge_records(rng):
    face = cell().faces()[0]
    words = [format(i, "03b") for i in range(8)]
    launch = np.array([int(w.count("1") == 2) for w in words]) / np.sqrt(3)
    density = np.outer(launch, launch)
    # All three marginals agree. At zero contrast the restriction to one
    # representative of each sector is the registered two-outcome pinching.
    basis = np.eye(6)[:, [0, 3]]
    local = [basis.T @ k @ basis for k in mv.seam_kraus(tuple(face[:2]), 0.)]
    operators = [np.kron(pair, np.eye(2)) for pair in mv.pair_kraus(local)]
    output = mv.channel(operators, density)
    probabilities = np.diag(output).real
    counts = rng.multinomial(SHOTS, probabilities / probabilities.sum())
    one_port = sum(float(p) for p, w in zip(probabilities, words, strict=True) if w[0] == "1")
    directions = []
    gates = mv.seam_kraus(EDGE, CONTRAST)
    for bit in (0, 1):
        source, receiver = mv.SECTORS[bit], mv.SECTORS[1 - bit]
        start = np.kron(source, receiver) / 9
        flipped = np.kron(receiver, source)
        directions.append({"receiver_initial_label": 1 - bit, "receiver_final_label_sought": bit,
                           "native": bank(rng, mv.probability(mv.channel(mv.pair_kraus(gates), start), flipped)),
                           "quarter_swap": bank(rng, mv.probability(mv.exchange_control(gates, start, .25), flipped))})
    return {"face": list(face), "booked_squared_contrast": 0,
            "whole_face_counts": dict(zip(words, counts.tolist(), strict=True)),
            "one_port_mean_above_empty": round(one_port, 12), "one_port_mean_above_full": round(one_port - 1, 12),
            "coherent_return_before_service": bank(rng, mv.probability(density, density)),
            "coherent_return_after_service": bank(rng, mv.probability(output, density)),
            "opposite_sector_exchange_at_contrast_squared_two_thirds": directions}


def singlet_records(rng):
    # Each addressed triplet has a uniform marginal and its own opposite-sector helper.
    turn = mv.seam_kraus(EDGE, CONTRAST)[0][:3, :3]
    phase_plate = np.diag([1j, -1j, 1])
    pair = np.eye(3).ravel() / np.sqrt(3)
    triple = np.zeros((3, 3, 3))
    for perm in permutations(range(3)):
        triple[perm] = np.linalg.det(np.eye(3)[list(perm)]) / np.sqrt(6)
    triple = triple.ravel()
    rows = {}
    for name, u in (("native", turn), ("common_colour_phase_control", phase_plate @ turn)):
        double = np.kron(u, u)
        rows[name] = {"same_representation_pair": bank(rng, abs(np.vdot(pair, double @ pair))**2),
                      "representation_and_conjugate": bank(rng, abs(np.vdot(pair, np.kron(u, u.conj()) @ pair))**2),
                      "alternating_triple": bank(rng, abs(np.vdot(triple, np.kron(double, u) @ triple))**2)}
    # Hermitian tangent generators in the calibrated real coordinate frame.
    spans = []
    for edge in mv.LABELLING:
        for ordered in (edge, edge[::-1]):
            gamma, delta = mv.cell_seam_terms(ordered)
            generator = (1j * CONTRAST * gamma + CONTRAST**2 * delta)[:3, :3]
            if np.max(abs(generator.real)) > 1e-13 or np.max(abs(generator.T + generator)) > 1e-13:
                raise ArithmeticError("registered triplet generator is outside the real-rotation algebra")
            spans.append(generator.imag.ravel())
    return {"oriented_seams": len(spans), "generator_rank_in_first_triplet": int(np.linalg.matrix_rank(spans)),
            "gell_mann_directions_in_real_rotation_algebra": ["g2", "g5", "g7"],
            "singlet_return": rows}


def phase_lines(rng, mass_reference):
    gamma, delta = mv.cell_seam_terms(EDGE)
    generator = mv.THETA * (1j * CONTRAST * gamma + CONTRAST**2 * delta)
    levels, modes = np.linalg.eigh(generator[:3, :3])
    unitary = mv.seam_kraus(EDGE, CONTRAST)[0][:3, :3]
    readings = []
    for index in (1, 2):
        low, high = modes[:, 0], modes[:, index]
        start = (low + high) / np.sqrt(2)
        quadrature = (low + 1j * high) / np.sqrt(2)
        out = unitary @ start
        pair = [bank(rng, abs(np.vdot(detector, out))**2) for detector in (start, quadrature)]
        angles = [2 * row["yes"] / SHOTS - 1 for row in pair]
        readings.append({"modes": [0, index], "quadratures": pair,
                         "angle": round(float(np.arctan2(angles[1], angles[0])), 12)})
    radius = np.arcsin(2 * np.sqrt(2) * np.sqrt(np.log(8 / .01) / (2 * SHOTS)))
    a, b = [row["angle"] for row in readings]
    combined = np.linalg.eigvalsh(generator)
    ratios = [(z - x) / (y - x) for x, y, z in combinations(combined, 3)
              if min(y - x, z - y) > 1e-12]
    golden = (1 + np.sqrt(5)) / 2
    tested = 0
    for edge in mv.LABELLING:
        for oriented in (edge, edge[::-1]):
            g, d = mv.cell_seam_terms(oriented)
            for s in (.125, CONTRAST, 1., np.sqrt(2)):
                matrix = mv.THETA * (1j * s * g + s**2 * d)
                gaps = [np.linalg.eigvalsh(block)[-1] for block in (matrix[:3, :3], matrix[3:, 3:])]
                expected = mv.THETA * s * np.sqrt(1 + s**2 / 4) / 2 * np.array([golden, 1 / golden])
                if np.max(abs(gaps - expected)) > 1e-12:
                    raise ArithmeticError("single-seam phases disagree with the golden-coordinate formula")
                tested += 1
    return {"booked_contrast_squared": "2/3", "gap_measurements": readings,
            "fundamental_phases": levels.round(12).tolist(),
            "gap_ratio_read": round(b / a, 9),
            "gap_ratio_interval_99pct": [round((b - radius) / (a + radius), 9),
                                         round((b + radius) / (a - radius), 9)],
            "positive_gap_triples_both_sectors": len(ratios),
            "range_across_both_sector_triplets": np.round([min(ratios), max(ratios)], 9).tolist(),
            "single_seam_gap_ratio_between_sectors": round(golden**2, 12),
            "ordered_seam_and_contrast_checks": tested,
            "charged_lepton_PDG_ratio": mass_reference["PDG"],
            "charged_lepton_reported_mass_error_box": mass_reference["PDG_reported_mass_error_box"],
            "local_three_tag_probabilities_after_one_tick": (abs(unitary)**2).round(12).tolist(),
            "local_three_tag_counts_by_source": [rng.multinomial(SHOTS, col).tolist() for col in (abs(unitary)**2).T]}


def contrast_records(rng):
    meter = mv.SECTORS[0] / 3
    unitary = mv.seam_kraus(EDGE, CONTRAST)
    twins = []
    for name, state in (("other_uniform_sector", mv.SECTORS[1] / 3),
                        ("pure_first_sector", rank_one(np.eye(3)[0]))):
        twins.append({"source": name, "phi": round(mv.mismatch(state, meter), 12),
                      "swap": overlap_records(state, meter, rng, SHOTS),
                      "second_sector": bank(rng, mv.probability(mv.channel(unitary, state), mv.SECTORS[1]))})
    # The booking itself can carry a real-valued source signal.
    receiver = rank_one(np.eye(3)[0])
    feedback = []
    for axis in np.eye(3)[:2]:
        source = rank_one(axis)
        phi = mv.mismatch(source, receiver)
        output = mv.channel(mv.seam_kraus(EDGE, np.sqrt(phi)), receiver)
        feedback.append({"phi": phi, "receiver_return": bank(rng, mv.probability(output, receiver))})
    return {"equal_scalar_sources": twins, "changed_real_source_with_rebooked_contrast": feedback}


def conjugate_launches(rng):
    """Couple the real calibration records of opposite circular launches on the native cell."""
    x, y = np.eye(3)[:2]
    plus = rank_one((x + 1j * y) / np.sqrt(2))
    baseline = [rank_one(v / np.linalg.norm(v)) for v in mv.port_vectors()[0]]
    remote = 3
    histories = [[plus.copy(), *baseline[1:]], [plus.conj(), *baseline[1:]]]
    turns = [np.eye(3, dtype=complex) for _ in baseline]
    transcript = []
    for sweep in (mv.LABELLING, [edge[::-1] for edge in reversed(mv.LABELLING)]):
        for edge in sweep:
            a, b = edge
            chances = []
            for states in histories:
                left, right = states[a], states[b]
                comparisons = ((left, left), (right, right), (left, right))
                chances.append([(1 + mv.probability(p, q)) / 2 for p, q in comparisons])
            if np.max(abs(np.subtract(*chances))) > 1e-12:
                raise ArithmeticError("conjugate launches gave different SWAP laws")
            # The same random draws couple two equal conditional transcript laws.
            hits = [bank(rng, p)["yes"] for p in chances[0]]
            aa, bb, ab = [2 * h / SHOTS - 1 for h in hits]
            s = np.sqrt(np.clip(aa + bb - 2 * ab, 0, 2))
            operators = mv.seam_kraus(edge, s)
            for port in edge:
                turns[port] = operators[0][:3, :3] @ turns[port]
                for states in histories:
                    states[port] = mv.channel(operators, states[port])
            transcript.append({"seam": list(edge), "swap_plus_counts_aa_bb_ab": hits})
    # Independent terminal banks with analyzers rotated from the public transcript.
    at_source = turns[0] @ (x + 1j * y) / np.sqrt(2)
    remote_axis = mv.port_vectors()[0][remote].copy()
    remote_axis /= np.linalg.norm(remote_axis)
    perpendicular = np.cross(remote_axis, x)
    perpendicular /= np.linalg.norm(perpendicular)
    at_remote = turns[remote] @ (remote_axis + 1j * perpendicular) / np.sqrt(2)
    terminal = [{"source_plus": bank(rng, mv.probability(states[0], rank_one(at_source))),
                 "remote_plus": bank(rng, mv.probability(states[remote], rank_one(at_remote)))}
                for states in histories]
    return {"source_port": 0, "receiver_port": remote, "adaptive_sweeps": 2,
            "public_bookings": transcript, "opposite_circular_launches": terminal}
