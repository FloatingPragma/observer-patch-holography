"""Calibrate two native workload hypotheses and read the cost of splitting a colour-singlet face."""
import argparse
import hashlib
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate as law
from .. import measure, sphere

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "results.json"
SEED, SHOTS = 334927, 2**26
BANK_LIMIT = 20_000  # all binomial proportions of both laboratories together
ALPHA = 0.01 / BANK_LIMIT
SIGNS = np.array(list(product((1, -1), repeat=3)))
ACTIVE = SIGNS[:, 0] + SIGNS[:, 1] > 2 * SIGNS[:, 2]
PROTON, PROTON_U = 938.27208943, 0.00000029
NEUTRON, NEUTRON_U = 939.56542194, 0.00000048
SPLIT, SPLIT_U = 1.29333251, 0.00000038
BATTERY_CAPACITY = 6


def interval(successes, enrolled=SHOTS):
    """Two-sided exact binomial bounds; Bonferroni handles reused instruments."""
    k = int(successes)
    lower = 0 if k == 0 else beta.ppf(ALPHA / 2, k, enrolled - k + 1)
    upper = 1 if k == enrolled else beta.ppf(1 - ALPHA / 2, k + 1, enrolled - k)
    return [float(lower), float(upper)]


def triple(value, lo, hi):
    return np.array([float(value), float(lo), float(hi)])


def ratio(numerator, denominator):
    n, d = numerator, denominator
    if d[1] <= 0:
        raise ValueError("the proton calibration does not resolve a positive cost")
    return triple(n[0] / d[0], n[1] / d[2], n[2] / d[1])


def angle_from_probabilities(probabilities):
    cosine = (sum(np.sqrt(probabilities)) - 1) / 2
    return float(np.arccos(np.clip(cosine, -1, 1)))


def angular_banks(tape, rng, commutator=True):
    readings, banks = {}, {}
    generators = law.generators(*law.port_vectors())
    for pair in sorted({labels for _, _, labels, _ in tape}):
        terms = law.seam_terms(*(generators[i] for i in pair))
        u = law.seam_unitary(terms, np.sqrt(2), commutator=commutator)
        for sector, branch in enumerate(law.kraus(u)):
            block = slice(3*sector, 3*sector+3)
            rotation = branch[block, block]
            if np.max(abs(rotation.imag)) > 1e-13 or np.min(rotation.diagonal().real) < 0:
                raise ArithmeticError("three-axis sign decoder is outside its real positive-diagonal domain")
            probs = np.clip(abs(rotation.diagonal())**2, 0, 1).round(13)
            hits = [int(rng.binomial(SHOTS, p)) for p in probs]
            lower, upper = np.transpose([interval(k) for k in hits])
            reading = triple(angle_from_probabilities(np.array(hits) / SHOTS),
                             angle_from_probabilities(upper), angle_from_probabilities(lower))
            readings[pair, sector] = reading
            banks[f"{pair[0]}-{pair[1]}-sector{sector}"] = {
                "axis_returns": hits, "angle_radians": reading.tolist()}
    return readings, banks


def swap_bank(same_sector, rng):
    # Separate aa, bb, ab preparations, each uniform within its measured triplet.
    plus = np.array([2/3, 2/3, 2/3 if same_sector else 1/2])
    probabilities = np.where(SIGNS > 0, plus, 1 - plus).prod(axis=1)
    draws = rng.multinomial(SHOTS, probabilities / probabilities.sum())
    hits = int(sum(draws[ACTIVE]))
    return draws.tolist(), triple(hits / SHOTS, *interval(hits))


def archive_effort(tape, sites):
    incident = [sign for a, b, _, sign in tape if a in sites or b in sites]
    return {"incident": len(incident), "active": sum(sign < 0 for sign in incident),
            "sum_booked_phi": sum(2 for sign in incident if sign < 0)}


def workload(archive, rng, changed_rng):
    native = sphere.first_word(archive)
    faces, _ = sphere.selected_sites(native)
    original = native + [peer["peer_sector"] for peer in archive["peers"]]
    tape = sphere.steps(archive)
    angles, axis_banks = angular_banks(tape, rng)
    changed_angles, changed_axis_banks = angular_banks(tape, changed_rng, commutator=False)
    runs = {}
    for name, word in (("archived_word", original), ("complement", [1-bit for bit in original])):
        sign_banks, active = [], []
        for a, b, _, _ in tape:
            counts, fraction = swap_bank(word[a] == word[b], rng)
            sign_banks.append(counts)
            active.append(fraction)
        totals = {}
        for key, sites in faces.items():
            phi_sum = np.zeros(3)
            angle_sum = np.zeros(3)
            changed_angle_sum = np.zeros(3)
            for (a, b, labels, _), rate in zip(tape, active, strict=True):
                endpoints = [i for i in (a, b) if i in sites]
                if endpoints:
                    phi_sum += 2 * rate
                    for i in endpoints:
                        angle_sum += rate * angles[labels, word[i]]
                        changed_angle_sum += rate * changed_angles[labels, word[i]]
            totals[key] = {"occupation": sum(word[i] for i in sites),
                           "sum_phi": phi_sum.tolist(), "sum_endpoint_angles": angle_sum.tolist(),
                           "sum_endpoint_angles_no_commutator": changed_angle_sum.tolist()}
        runs[name] = {"sign_banks_by_contact": sign_banks, "faces": totals}
    calibration = {}
    for key in ("sum_phi", "sum_endpoint_angles", "sum_endpoint_angles_no_commutator"):
        rows = runs["archived_word"]["faces"]
        measured = ratio(rows["1"][key], rows["2"][key])
        # Counting interval is simultaneous at the tabulated proton central value.
        # Proton's CODATA standard uncertainty is supplied separately, not an exact bound.
        calibration[key] = {"neutron_over_proton": measured.tolist(),
                            "held_neutron_MeV": (PROTON * measured).tolist(),
                            "anchor_standard_uncertainty_MeV": PROTON_U * measured[0]}
    return {"axis_banks_at_nonzero_booking": axis_banks, "changed_law_axis_banks": changed_axis_banks,
            "runs": runs, "calibration": calibration}


def meter_permutation(contact):
    """Explicit energy-conserving geometry/battery transfer in each singlet block."""
    levels = BATTERY_CAPACITY + 1
    # (compact or split, determinant tag, battery level); both maps act as
    # identity on the 26-dimensional orthogonal colour multiplicity.
    states = list(product(range(2), range(2), range(levels)))
    unitary = np.eye(len(states))
    energies = np.array([k - (1-geometry)*contact*d for geometry, d, k in states])
    for d in (0, 1):
        for k in range(levels):
            final_battery = k - contact*d
            if 0 <= final_battery < levels:
                i, j = states.index((0, d, k)), states.index((1, d, final_battery))
                unitary[:, [i, j]] = unitary[:, [j, i]]
    if (not np.array_equal(unitary @ unitary.T, np.eye(len(states))) or
            not np.array_equal(energies[:, None]*unitary, unitary*energies)):
        raise ArithmeticError("the breakup meter does not conserve probability and energy")
    return states, unitary


def sample_meter(contact, fidelity, start_geometry, charge, rng):
    states, transition = meter_permutation(contact)
    outcomes = np.zeros((2, BATTERY_CAPACITY + 1))
    for d, weight in enumerate((1 - fidelity, fidelity)):
        initial = states.index((start_geometry, d, charge))
        final = states[np.argmax(transition[:, initial])]
        outcomes[final[0], final[2]] += weight
    counts = rng.multinomial(SHOTS, outcomes.ravel()).reshape(outcomes.shape)
    return {"geometry_battery_counts": counts.tolist()}


def public_frame(tape, word, sites, changed=False):
    ops = [np.eye(3, dtype=complex) for _ in sites]
    generators = law.generators(*law.port_vectors())
    for a, b, pair, sign in tape:
        terms = law.seam_terms(*(generators[i] for i in pair))
        u = law.seam_unitary(terms, np.sqrt(2) if sign < 0 else 0, commutator=not changed)
        branches = law.kraus(u)
        for j, site in enumerate(sites):
            if site in (a, b):
                sector = word[site]
                sl = slice(3*sector, 3*sector + 3)
                ops[j] = branches[sector][sl, sl] @ ops[j]
    return measure.tensor(ops)


def full_face_replay(tape, word, sites):
    # Direct joint branch product; multiplication order differs from public_frame.
    result = np.eye(27, dtype=complex)
    for a, b, pair, sign in tape:
        turns = measure.turns(pair, sign < 0)
        joint = measure.tensor([turns[word[s]] if s in (a, b) else measure.EYE for s in sites])
        result = joint @ result
    return result


def colour_fidelity(source, joint, reference):
    if source == "erased":
        rho = measure.lose_first_port(measure.initial("determinant"))
    else:
        rho = measure.initial("sphere product" if source == "product" else "determinant")
    vector = reference @ measure.DET
    final = joint @ rho @ joint.conj().T
    value = np.vdot(vector, final @ vector).real
    return float(np.clip(np.round(value, 12), 0, 1))


def read_meter(data, operation, charge, contact_magnitude):
    start = 0 if operation == "breakup" else 1
    counts = np.array(data["geometry_battery_counts"])
    assert counts.shape == (2, BATTERY_CAPACITY+1) and counts.sum() == SHOTS
    changes = np.arange(BATTERY_CAPACITY+1) - charge
    paid = counts[1-start, abs(changes) == contact_magnitude].sum()
    moved = counts[1-start].sum()
    signed_work = float(-(counts.sum(axis=0) @ changes) / SHOTS)
    return {"transferred": int(moved), "transferred_with_battery_change": int(paid),
            "paid_fraction_interval": interval(paid), "work_drawn_per_enrollment": signed_work}


def separation(archive, rng):
    tape = sphere.steps(archive)
    words = sphere.first_word(archive)
    faces, disjoint = sphere.selected_sites(words)
    reports = {}
    for key, face in faces.items():
        cases = {}
        for label, sites, source, energy in (
            ("native_product", face, "product", 0),
            ("native_intact", face, "intact", 0),
            ("contact_intact", face, "intact", 3),
            ("contact_erased", face, "erased", 3),
            ("contact_product", face, "product", 3),
            ("contact_separated", disjoint[key], "intact", 0),
            ("reversed_contact", face, "intact", -3),
        ):
            joint = full_face_replay(tape, words, sites)
            three_independent = public_frame(tape, words, sites)
            if not np.allclose(joint, three_independent, rtol=0, atol=3e-13):
                raise ArithmeticError("native face and separated histories have a connected residual")
            f = colour_fidelity(source, joint, three_independent)
            scans = {}
            for op, charges in (("breakup", range(BATTERY_CAPACITY+1)), ("capture", (0, 3, 6))):
                scans[op] = {}
                for k in charges:
                    bank = sample_meter(energy, f, 0 if op == "breakup" else 1, k, rng)
                    bank["readings"] = read_meter(bank, op, k, 3)
                    scans[op][str(k)] = bank
            cases[label] = {"ports": sites, "colour_source": source, "work_scan": scans}
        reports[key] = cases
    return reports


def symmetry():
    """Common basis, private bases and publicly realigned bases on the same trilinear source."""
    shift = np.roll(np.eye(3), 1, axis=0)
    clock = np.diag(np.exp(2j*np.pi*np.arange(3)/3))
    frames = [np.linalg.matrix_power(shift, a) @ np.linalg.matrix_power(clock, b)
              for a, b in product(range(3), repeat=2)]
    if any(abs(np.linalg.det(v)-1) > 2e-14 for v in frames):
        raise ArithmeticError("frame perturbation is outside SU(3)")
    common = [measure.tensor([v]*3) @ measure.DET for v in frames]
    common_error = max(np.linalg.norm(w-measure.DET) for w in common)
    probabilities, restored = [], []
    for frame in product(frames, repeat=3):
        u = measure.tensor(frame)
        rotated = u @ measure.DET
        probabilities.append(abs(np.vdot(measure.DET, rotated))**2)
        restored.append(abs(np.vdot(measure.DET, u.conj().T @ rotated))**2)
    lots = {"common_frame": np.mean([abs(np.vdot(measure.DET, w))**2 for w in common]),
            "independent_hidden_frames": np.mean(probabilities),
            "independent_frames_publicly_undone": np.mean(restored)}
    labs = []
    for rng in map(np.random.default_rng, np.random.SeedSequence([SEED,83]).spawn(2)):
        observed = {}
        for label, p in lots.items():
            bank = sample_meter(3, np.clip(round(float(p), 14), 0, 1), 0, 3, rng)
            observed[label] = read_meter(bank, "breakup", 3, 3)
        labs.append(observed)
    return {"common_transports": 9, "independent_transports": 729,
            "common_determinant_vector_max_error": float(common_error), "paid_work_readers": labs}


def run():
    archive = json.loads(sphere.EXCERPT.read_text())
    tape = sphere.steps(archive)
    faces, _ = sphere.selected_sites(sphere.first_word(archive))
    labs = []
    for seed in np.random.SeedSequence(SEED).spawn(2):
        meter, cost, control = [np.random.default_rng(s) for s in seed.spawn(3)]
        labs.append({"workload": workload(archive, cost, control), "breakup": separation(archive, meter)})
    return {"schema": "oph.mv.nucleon_mass.v1", "seed": SEED, "trials_per_bank": SHOTS,
            "familywise_counting_confidence_at_least": 1 - ALPHA*BANK_LIMIT,
            "interval_layout": ["estimate", "lower", "upper"], "swap_outcomes": SIGNS.tolist(),
            "archive_excerpt_sha256": hashlib.sha256(sphere.EXCERPT.read_bytes()).hexdigest(),
            "level": archive["level"], "cell": archive["cell"], "faces": faces,
            "original_archive_bookings": {k: archive_effort(tape,v) for k,v in faces.items()},
            "primary_inputs_MeV": {"proton_anchor_with_standard_uncertainty": [PROTON, PROTON_U],
                                   "neutron_comparison_with_standard_uncertainty": [NEUTRON, NEUTRON_U],
                                   "neutron_minus_proton_with_standard_uncertainty": [SPLIT, SPLIT_U],
                                   "source": "https://physics.nist.gov/cuu/pdf/all.pdf"},
            "symmetry": symmetry(), "labs": labs}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    out = json.dumps(run(), allow_nan=False, indent=1) + "\n"
    if args.check:
        if out != RECEIPT.read_text():
            raise SystemExit("Nucleon meter or calibration records differ")
        print("All nucleon calibration and breakup detector banks match.")
    else:
        RECEIPT.write_text(out)


if __name__ == "__main__":
    main()

