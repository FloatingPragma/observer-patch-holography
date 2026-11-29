"""Mamenas-Visser ternary spin records on one released sector defect."""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser.__main__ import overlap_records, rank_one

HERE = Path(__file__).resolve().parent
RECORD = HERE / "records.json"
EDGE = (0, 1)
BOOK_SHOTS = 2**18
READ_SHOTS = 2**23
TIMES = tuple(range(9)) + (31, 32, 63, 64, 127, 128)
SEEDS = (31603, 41703)
SIGNS = np.array([-1, 0, 1])
SPIN_PRODUCTS = np.outer(SIGNS, [-1, 0, 1, 0])
TAU = law.SECTORS[1] / 3
EYE = np.eye(3)


def spin_instruments():
    """Reference before release and complete terminal spin/sector instruments."""
    spin = 1j * np.stack([law.hat(axis) for axis in EYE])
    square = spin @ spin
    small = np.stack(((square - spin) / 2, EYE - square, (square + spin) / 2), axis=1)
    terminal = np.zeros((3, 4, 6, 6), dtype=complex)
    terminal[:, :3, 3:, 3:] = small
    terminal[:, 3] = law.SECTORS[0]
    # Axis i at the receiver, axis j at the reference, outcome a there and b here.
    delayed = np.array([[[[np.kron(proj.T, effect) for effect in row]
                           for proj in ref] for ref in small] for row in terminal])
    return small, terminal, delayed


SMALL, TERMINAL, DELAYED = spin_instruments()


def reference_pair(correlated):
    if not correlated:
        return np.kron(EYE / 3, TAU)
    ket = np.zeros((3, 6))
    ket[:, 3:] = EYE / np.sqrt(3)
    return np.outer(ket.ravel(), ket.ravel())


def early_branches():
    branches = np.zeros((3, 3, 6, 6), dtype=complex)
    branches[:, :, 3:, 3:] = SMALL / 3
    return branches


def signed_turn_vector(edge, contrast):
    """Independent real-axis formula for the tested, second triplet."""
    left, right = law.port_vectors()[1][list(edge)]
    return -law.THETA * (contrast * (left + right) / 4
                         + contrast**2 * np.cross(left, right) / 8)


def angle_of(matrix):
    anti = np.array([matrix[2, 1] - matrix[1, 2], matrix[0, 2] - matrix[2, 0],
                     matrix[1, 0] - matrix[0, 1]]) / 2
    return float(np.arctan2(np.linalg.norm(anti), (np.trace(matrix) - 1) / 2))


def read_and_book(source, partner, rng):
    bank = overlap_records(source, partner, rng, BOOK_SHOTS)
    return [bank["swap_records"][key]["yes"] for key in ("aa", "bb", "ab")]


def raw_phi(plus):
    aa, bb, ab = plus
    return 2 * (aa + bb - 2 * ab) / BOOK_SHOTS


def terminal_record(pair, rng):
    laws = np.einsum("ijabkl,lk->ijab", DELAYED, pair).real
    if laws.min() < -1e-11 or np.max(abs(laws.sum(axis=(2, 3)) - 1)) > 1e-11:
        raise ValueError("incomplete terminal outcome law")
    matrix = 1.5 * np.einsum("ijab,ab->ij", laws, SPIN_PRODUCTS)
    # A joint bank consists of simulated draws from this computed law.
    counts, example = [], None
    for i, rows in enumerate(laws):
        for j, probabilities in enumerate(rows):
            p = np.round(probabilities.ravel(), 12)
            p /= p.sum()  # roundoff already bounded by the full-law check
            first = int(rng.choice(len(p), p=p))
            n = rng.multinomial(READ_SHOTS - 1, p)
            n[first] += 1
            counts.append(n.tolist())
            if (i, j) == (0, 1):
                a, b = divmod(first, 4)
                example = {"reference": int(SIGNS[a]), "terminal": [-1, 0, 1, "other sector"][b]}
    return {"joint_counts": counts, "first_xy_trial": example,
            "computed_spin_matrix": matrix.round(10).tolist()}, laws


def recorded_matrix(row):
    counts = np.asarray(row["joint_counts"]).reshape(3, 3, 3, 4)
    if (counts < 0).any() or not (counts.sum(axis=(2, 3)) == READ_SHOTS).all():
        raise ValueError("incomplete matched spin records")
    return 1.5 * np.einsum("ijab,ab->ij", counts, SPIN_PRODUCTS) / READ_SHOTS


def host(material):
    if material == "sharp":
        return rank_one(EYE[0], sector=0)
    if material == "matched":
        return TAU
    if material == "uniform":
        return law.SECTORS[0] / 3
    raise ValueError(material)


def formation_banks(material, rng):
    partner = host(material)
    return [{"inserted": read_and_book(TAU, partner, rng),
             "homogeneous": read_and_book(partner, partner, rng)} for _ in range(5)]


def release(material, rng, *, history=None, fair=False):
    source = TAU.copy()
    partner = host(material).copy()
    pair = reference_pair(True)
    early = early_branches()
    transport = EYE.copy()
    readings, bookings, unrelated = {}, [], {}
    maximum_error = 0.
    local_error = 0.
    for n in range(TIMES[-1] + 1):
        if n in TIMES:
            record, laws = terminal_record(pair, rng)
            readings[str(n)] = record
            temporal = np.einsum("ibkl,jalk->ijab", TERMINAL, early).real
            moments = 1.5 * np.einsum("ijab,ab->ij", laws, SPIN_PRODUCTS)
            maximum_error = max(maximum_error, np.max(abs(temporal - laws)), np.max(abs(moments - transport)))
            local_error = max(local_error, np.max(abs(laws.sum(axis=3) - 1/3)),
                              np.max(abs(laws.sum(axis=2)[:, :, :3] - 1/3)), np.max(abs(laws[:, :, :, 3])))
            if material == "uniform" and not fair and n in (0, 1, 64, 128):
                # Uncorrelated reference on an identically evolved defect marginal.
                unrelated[str(n)] = terminal_record(np.kron(EYE / 3, source), rng)[0]
        if n == TIMES[-1]:
            break
        counts = read_and_book(source, partner, rng) if history is None else history[n]
        bookings.append(counts)
        setting = float(np.sqrt(np.clip(raw_phi(counts), 0, 2)))
        operators = law.seam_kraus(EDGE, setting)
        rotation = Rotation.from_rotvec(signed_turn_vector(EDGE, setting)).as_matrix()
        maximum_error = max(maximum_error, np.max(abs(operators[1][3:, 3:] - rotation)))
        if fair:
            inverse = tuple(k.conj().T for k in operators)  # commutes with both sector projectors
            operators = tuple(k / np.sqrt(2) for k in (*operators, *inverse))
            rotation = (rotation + rotation.T) / 2
        transport = rotation @ transport
        pair = law.channel([np.kron(EYE, k) for k in operators], pair)
        early = sum(k @ early @ k.conj().T for k in operators)
        source = law.channel(operators, source)
        partner = law.channel(operators, partner)
        if abs(np.trace(pair) - 1) > 1e-11 or abs(np.trace(partner) - 1) > 1e-11:
            raise ValueError("service lost probability")
    if maximum_error > 1e-10 or local_error > 1e-10:
        raise ValueError("rotation, temporal/delayed joint law or single-reader control failed")
    return {"swap_plus": bookings, "terminal": readings, "uncorrelated_terminal": unrelated,
            "joint_formula_and_temporal_max_error_at_most": 1e-10,
            "single_reader_error_at_most": 1e-10}


def shot_bounds():
    # Half the failure budget for all signed spin products, half for four launch costs.
    epsilon = 1.5 * np.sqrt(2 * np.log(2 * 4096 / .005) / READ_SHOTS)
    delta = 3 * epsilon
    difference = 2 * delta + delta**2
    phase = np.arcsin(np.sqrt(5) * difference / 2)
    cost = np.sqrt(120 * np.log(2 * 4 / .005) / BOOK_SHOTS)
    return float(epsilon), float(phase), float(cost)


def intervals_for_proxy(lab):
    _, phase, cost = shot_bounds()
    energy, angular = [], []
    for material in ("uniform", "sharp"):
        banks = lab["formation"][material]
        m = sum(raw_phi(b["inserted"]) - raw_phi(b["homogeneous"]) for b in banks)
        r = lab[material]["terminal"]
        omega = angle_of(recorded_matrix(r["1"]) @ recorded_matrix(r["0"]).T)
        energy.append([m - cost, m + cost])
        angular.append([max(0, omega - phase), min(np.pi, omega + phase)])
    prediction = [angular[0][0] * energy[1][0] / energy[0][1],
                  angular[0][1] * energy[1][1] / energy[0][0]]
    return {"formation_intervals": energy, "measured_phase_intervals": angular,
            "predicted_sharp_host_phase_if_proportional": prediction,
            "disjoint_between_materials": angular[1][0] > angular[0][1],
            "disjoint_from_proportional_prediction": prediction[0] > angular[1][1]}


def from_readings(arm, *, unitary):
    r = {int(key): recorded_matrix(v) for key, v in arm["terminal"].items()}
    summary = {"directed_first_amplitude": np.linalg.norm(r[1] - r[1].T) / np.sqrt(8),
               "smallest_singular_at_64_128": [np.linalg.svd(r[n], compute_uv=False)[-1] for n in (64, 128)]}
    if unitary:
        turns = [angle_of(r[n + 1] @ r[n].T) for n in r if n + 1 in r]
        summary.update(first_turn=turns[0], adjacent_turn_range=[min(turns), max(turns)])
    return summary


def summarize(lab):
    summary = {key: from_readings(lab[key], unitary=(key != "fair_direction"))
               for key in ("uniform", "sharp", "matched", "fair_direction")}
    summary["unrelated_max_component"] = max(np.max(abs(recorded_matrix(r)))
                                              for r in lab["uniform"]["uncorrelated_terminal"].values())
    summary["mismatch_clock_test"] = intervals_for_proxy(lab)
    return summary


def sensitivity(rng):
    reads = {}
    for label, angle in (("positive", np.pi / 2), ("negative", -np.pi / 2)):
        u = np.eye(6)
        u[3:, 3:] = Rotation.from_rotvec([0., 0., angle]).as_matrix()
        pair = law.channel([np.kron(EYE, u)], reference_pair(True))
        reads[label] = terminal_record(pair, rng)[0]
    return reads


def ideal_calibration():
    rates = {}
    vectors = law.port_vectors()[1]
    for material in ("uniform", "sharp", "matched"):
        phi = law.mismatch(TAU, host(material))
        angle = np.linalg.norm(signed_turn_vector(EDGE, np.sqrt(phi)))
        for a, b in law.LABELLING:
            for edge in ((a, b), (b, a)):
                vec = signed_turn_vector(edge, np.sqrt(phi))
                registered = law.seam_kraus(edge, np.sqrt(phi))[1][3:, 3:]
                if abs(np.linalg.norm(vec) - angle) > 1e-11 or not np.allclose(
                        Rotation.from_rotvec(vec).as_matrix(), registered, atol=1e-12, rtol=0):
                    raise ValueError("rotations on the 60 ordered seams disagree with the closed formula")
        rates[material] = {"phi": round(phi, 12), "radians_per_completion": round(float(angle), 12)}
    left, right = vectors[list(EDGE)]
    rates["A_B_in_omega_squared_equals_A_phi_plus_B_phi_squared"] = [
        round(float(law.THETA**2 * np.linalg.norm(left + right)**2 / 16), 12),
        round(float(law.THETA**2 * np.linalg.norm(np.cross(left, right))**2 / 64), 12)]
    return rates


def make_records():
    records = {"law_source_sha256": sha256(Path(law.__file__).read_bytes()).hexdigest(),
               "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
               "local_seam": list(EDGE), "booking_shots": BOOK_SHOTS, "terminal_shots": READ_SHOTS,
               "counts_layout": "receiver axis x,y,z then reference axis x,y,z; for each setting "
                                "reference -1,0,1 then receiver -1,0,1,other sector; SWAP banks aa,bb,ab",
               "ideal_material": ideal_calibration(), "labs": []}
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        lab = {"seed": seed, "formation": {key: formation_banks(key, rng) for key in ("uniform", "sharp")}}
        for material in ("uniform", "sharp", "matched"):
            lab[material] = release(material, rng)
        lab["fair_direction"] = release("uniform", rng, history=lab["uniform"]["swap_plus"], fair=True)
        records["labs"].append(lab)
    records["planted_turns"] = sensitivity(np.random.default_rng(137))
    return records


def verify_science(records):
    positive = recorded_matrix(records["planted_turns"]["positive"])
    negative = recorded_matrix(records["planted_turns"]["negative"])
    if positive[1, 0] < .95 or negative[1, 0] > -.95:
        raise ValueError("reference/receiver instrument misses a planted direction")
    epsilon, _, _ = shot_bounds()
    summaries = []
    for lab in records["labs"]:
        results = summarize(lab)
        native, control = results["uniform"], results["fair_direction"]
        if not (native["directed_first_amplitude"] > .06 and control["directed_first_amplitude"] < .02
                and min(native["smallest_singular_at_64_128"]) > .95
                and control["smallest_singular_at_64_128"][-1] < .8):
            raise ValueError("directed-turn or long-exposure control failed")
        if results["unrelated_max_component"] > epsilon:
            raise ValueError("uncorrelated stocks gave a resolved directed record")
        test = results["mismatch_clock_test"]
        if not (test["disjoint_between_materials"] and test["disjoint_from_proportional_prediction"]):
            raise ValueError("material rigidity or linear-mismatch rejection is unresolved")
        summaries.append(results)
    return summaries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--record", action="store_true", help="create a first record, refusing overwrite")
    mode.add_argument("--check", action="store_true", help="replay and compare without writing")
    mode.add_argument("--check-readings", action="store_true",
                      help="compare every recorded field except the historical design digest and report both digests")
    mode.add_argument("--read", action="store_true", help="decode the saved receiver/booking records")
    args = parser.parse_args()
    if args.read:
        print(json.dumps(verify_science(json.loads(RECORD.read_text())), indent=2))
        return
    records = make_records()
    verify_science(records)
    if args.record:
        with RECORD.open("x") as out:
            json.dump(records, out, indent=1, allow_nan=False)
            out.write("\n")
    else:
        original = json.loads(RECORD.read_text())
        if args.check_readings:
            original_design = original.pop("design_sha256")
            current_design = records.pop("design_sha256")
            print(f"Recorded design SHA-256: {original_design}\nCurrent design SHA-256:  {current_design}")
        if original != records:
            raise SystemExit("OW-03 saved evidence differs from the replay")
    print("OW-03 joint spin records verified on both material preparations, motion control and matched cell.")


if __name__ == "__main__":
    main()
