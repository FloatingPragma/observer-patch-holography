"""Read finite spatial angular characters and same-field matter currents for boson candidates."""
import argparse
import hashlib
import json
from functools import cache
from itertools import permutations, product
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model.symmetry import rotations
from model.experiments.mamenas_visser_family_measurements.gauge_bosons import __main__ as release
from model.experiments.mamenas_visser_family_measurements.gauge_bosons.mass import __main__ as gauge
from model.experiments.mamenas_visser_family_measurements.scalar_boson.mass import __main__ as scalar_field

HERE = Path(__file__).resolve().parent
FAMILY = HERE.parents[1]
SOURCE = FAMILY / "assignments/bosons/results.json"
SCALAR = FAMILY / "scalar_boson/mass/results.json"
NATIVE_SCALAR = FAMILY / "scalar_boson/results.json"
COLOURS = tuple(f"g{i}" for i in range(1, 9))
LABELS = ("photon+", "photon-", "W+", "W-", "Z", *COLOURS)
WEIGHTS = (-2, -1, 0, 1, 2)
SLOTS = ("neutral_L", "charged_L", "charged_R", "r", "g", "b")
CHARGE = np.array([0, -1, -1, 0, 0, 0])
T, SIZE, STATION = 2, 128, 4
SHOTS = 2**25
LIMIT, ALPHA = 16384, .01
MEAN_ERR = np.sqrt(2 * np.log(2 * LIMIT / ALPHA) / SHOTS)
PROB_ERR = MEAN_ERR / 2
SEED = 2001697


class Station:
    def __init__(self, seed):
        self.rng = np.random.default_rng(seed)
        self.banks = 0

    def signed(self, a):
        vals = np.array([a.real, a.imag])
        if np.max(abs(vals)) > 1 + 1e-10:
            raise ArithmeticError("Invalid signed effect")
        self.banks += 2
        hits = self.rng.binomial(SHOTS, np.clip(np.round((1 + vals) / 2, 13), 0, 1))
        return {"positive_X_Y": hits.tolist(), "mean": (2 * hits / SHOTS - 1).tolist()}

    def categories(self, probs):
        probs = np.maximum(0, np.round(probs, 13))
        if abs(probs.sum() - 1) > 1e-9:
            raise ArithmeticError("Incomplete angular polarimeter")
        self.banks += 2 * len(probs)  # Hoeffding means and exact zero-count upper bounds.
        return self.rng.multinomial(SHOTS, probs / probs.sum()).tolist()

    def binary(self, prob):
        if not -1e-10 <= prob <= 1 + 1e-10:
            raise ArithmeticError("Invalid detection probability")
        self.banks += 1
        return int(self.rng.binomial(SHOTS, np.clip(round(float(prob), 13), 0, 1)))


@cache
def physical_rotation(port):
    x, y = mv.port_vectors()
    axis = x[port] / np.linalg.norm(x[port])
    turn = expm(2 * np.pi / 5 * mv.hat(axis))
    rotated = x @ turn.T
    perm = tuple(int(i) for i in np.argmin(np.linalg.norm(rotated[:, None] - x[None, :], axis=2), axis=1))
    if perm not in rotations() or perm[port] != port:
        raise ArithmeticError("Source rotation is outside the proper carrier group")
    image = np.linalg.lstsq(y, y[list(perm)], rcond=None)[0].T
    return perm, turn, image


def projectors(rot):
    return [sum(np.exp(2j * np.pi * m * t / 5) * np.linalg.matrix_power(rot, t)
                for t in range(5)) / 5 for m in WEIGHTS]


def angular(bank, rho, rot, service):
    evolved = service @ rho @ service.conj().T
    detectors = [service @ p @ service.conj().T for p in projectors(rot)]
    return bank.categories(np.array([np.trace(p @ evolved).real for p in detectors]))


def native_local(bank, contrast):
    stock = release.tags()
    one = mv.seam_kraus((0, 1), contrast)[0][:3, :3]
    pair = np.kron(one, one)
    result = {}
    for port in (0, 1):
        perm, vector, conjugate = physical_rotation(port)
        measured = {}
        for tag, source in stock.items():
            for arm, rho in enumerate(source):
                name = f"{tag}_{arm}"
                if rho.shape == (9, 9):
                    measured[name] = angular(bank, rho, np.kron(vector, vector), pair)
                else:
                    measured[name] = angular(bank, rho, vector, one)
        material_ranks = [[int(np.rint(np.trace(p).real)) for p in projectors(rot)]
                          for rot in (vector, conjugate)]
        result[str(port)] = {"permutation": perm, "rank_by_m_first_and_second_triplet": material_ranks,
                             "counts": measured}
    return result


def scalar_mismatch(bank, contrast):
    a = np.eye(3)[0]
    b = np.array([np.sqrt(1 - contrast**2 / 2), contrast / np.sqrt(2), 0.])
    turn = mv.seam_kraus((0, 1), contrast)[0][:3, :3]
    a, b = turn @ a, turn @ b
    settings = {"baseline": (a, b)}
    for p in (0, 1):
        _, rotate, _ = physical_rotation(p)
        settings[f"both_rotated_{p}"] = (rotate @ a, rotate @ b)
        settings[f"one_rotated_{p}"] = (rotate @ a, b)
    phases = np.diag(np.exp(1j * np.array([1., -1., 0.])))
    complex_plate = expm(.8j * gauge.pair_modes()["g1"].reshape(3, 3))
    for name, plate in (("charge_reference", phases), ("colour_reference", complex_plate)):
        settings[f"both_{name}"] = (plate @ a, plate @ b)
        settings[f"one_{name}"] = (plate @ a, b)
    output = {}
    for label, (x, y) in settings.items():
        minus = bank.binary((1 - abs(np.vdot(x, y))**2) / 2)
        output[label] = {"SWAP_minus": minus, "phi": 4 * minus / SHOTS}
    return output


def cubic_scalar(bank):
    # Active +90-degree rotation of the x,y axes on the original eight-coins.
    # The ordered slots are (+x,-x,+y,-y,+z,-z,+private,-private).
    rot = np.eye(8)[:, [2, 3, 1, 0, 4, 5, 6, 7]]
    proj = [sum(np.exp(2j * np.pi * m * j / 4) * np.linalg.matrix_power(rot, j)
                for j in range(4)) / 4 for m in (0, 1, 2, 3)]
    positive = proj[1] @ np.eye(8)[0]
    positive /= np.linalg.norm(positive)
    rows = {}
    for kz in (0, 1):
        gate = scalar_field.period(2 * np.pi / SIZE * np.array([0, 0, kz, 1]))
        for name, packet in (("scalar", scalar_field.EQUAL), ("circular_control", positive)):
            after = np.linalg.matrix_power(gate, 2 * T) @ packet
            probs = np.array([np.vdot(after, p @ after).real for p in proj])
            rows[f"k{kz}_{name}"] = {"counts_m_0_1_2_3": bank.categories(probs),
                                    "held_twist": bank.signed(np.vdot(after, rot @ after))}
    return rows


def matter_vertices(gw, gy, gs, reverse_y=False):
    """Supplied weak doublet, charged right singlet and neutral colour reference triplet."""
    currents = np.zeros((12, 6, 6), complex)
    currents[0, :2, :2] = gw * np.array([[0, 1], [1, 0]]) / 2
    currents[1, :2, :2] = gw * np.array([[0, -1j], [1j, 0]]) / 2
    currents[2, :2, :2] = gw * np.diag([1, -1]) / 2
    currents[3, :3, :3] = (-1 if reverse_y else 1) * gy * np.diag([-.5, -.5, -1])
    modes = gauge.pair_modes()
    for j, name in enumerate(COLOURS):
        currents[4 + j, 3:, 3:] = gs * modes[name].reshape(3, 3) / np.sqrt(2)
    return currents


def absorption(v, currents):
    j = np.einsum("i,ijk->jk", v, currents)
    z = np.zeros_like(j)
    gate = expm(-1j * np.block([[z, j], [j.conj().T, z]]))
    # Remove the known -i of the one-unit absorption arm with a quadrature plate.
    return 1j * gate[:6, 6:]


def current_record(bank, amplitude):
    raw = [[bank.signed(a) for a in line] for line in amplitude]
    complex_means = np.array([[complex(*col["mean"]) for col in row] for row in raw])
    observed = np.argwhere(abs(complex_means) > np.sqrt(2) * MEAN_ERR)
    steps = sorted({int(CHARGE[out] - CHARGE[before]) for out, before in observed})
    return {"matrix": raw, "resolved_out_in": observed.tolist(), "resolved_charge_steps": steps}


def colour_rank(field):
    # Under the declared Hermitian absorber the signed amplitude is sin(J).
    # On the calibrated low band its matrix arcsine recovers J. The divided
    # difference bound in the two spectral bases controls Frobenius errors.
    harmonics = [gauge.pair_modes()[g].reshape(3, 3) for g in COLOURS]
    generators = []
    band = 0.
    raw_error = 3 * np.sqrt(2) * MEAN_ERR
    for g in COLOURS:
        rows = field[g]["matter"]["matrix"]
        amplitude = np.array([[complex(*rows[i][j]["mean"]) for j in (3, 4, 5)] for i in (3, 4, 5)])
        hermitian = (amplitude + amplitude.conj().T) / 2
        eig, frame = np.linalg.eigh(hermitian)
        band = max(band, np.max(abs(eig)) + raw_error)
        if band >= 1:
            raise ArithmeticError("Inverse sine is unresolved on the recorded branch")
        full = (frame * np.arcsin(eig)) @ frame.conj().T
        generators.append(full - np.trace(full) * np.eye(3) / 3)
    err = raw_error / np.sqrt(1 - band**2)
    coords = np.array([[np.vdot(h, a).real for a in generators] for h in harmonics])
    singular = np.linalg.svd(coords, compute_uv=False)[-1]
    a, b, c = [generators[i - 1] for i in (1, 4, 7)]
    bracket = -1j * (a @ b - b @ a)
    bracket_error = 2 * err * (np.linalg.norm(a, 2) + np.linalg.norm(b, 2) + err)
    norm = np.linalg.norm(bracket)
    proposed = .25  # calibrated supplied colour coupling divided by two
    residual = np.linalg.norm(bracket - proposed * c)
    return {"absorption_spectral_band_max": band, "per_generator_frobenius_error": err,
            "smallest_singular": singular, "smallest_singular_lower": singular - np.sqrt(8) * err,
            "bracket_1_4_norm": norm, "bracket_1_4_norm_lower": norm - bracket_error,
            "coefficient_at_g7_from_supplied_coupling": proposed,
            "residual_bracket_minus_quarter_g7": residual, "residual_allowance": bracket_error + proposed * err}


def material_herald(k, mass, vector):
    h = gauge.hamiltonian(k, SIZE, mass, gauge.LIGHT)
    f = expm(-1j * T * h)[:12, :12]
    # A normalized plane wave has 1/SIZE occupation at the designated site.
    return float(abs(np.vdot(vector, f @ vector) * np.exp(2j * np.pi * k * STATION / SIZE))**2 / SIZE)


def angular_state(port, m, sector=0):
    _, first, second = physical_rotation(port)
    rot = first if sector == 0 else second
    a = projectors(rot)[WEIGHTS.index(m)]
    v = a[:, np.argmax(np.linalg.norm(a, axis=0))]
    if np.linalg.norm(v) < .5:
        raise ValueError("Absent spatial character")
    return v / np.linalg.norm(v), rot


def routed_read(bank, channel, mass, currents):
    vector, source_polarization = channel
    xyz = mv.port_vectors()[0][0]
    axis = xyz / np.linalg.norm(xyz)
    ex = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
    ex /= np.linalg.norm(ex)
    ey = np.cross(axis, ex)
    embedding = np.column_stack((ex, ey))
    rot = physical_rotation(0)[1]
    archived_polarization = 1 if abs(np.vdot(gauge.POL[0], source_polarization)) > .5 else -1
    arrivals, angular_reads = {}, {}
    for k in (1, -1):
        p = material_herald(k, mass, vector)
        wave = np.exp(2j * np.pi * k * np.arange(SIZE) / SIZE) / np.sqrt(SIZE)
        arrivals[str(k)] = {"site_hits": bank.binary(p),
                            "winding_shift_eight_sites": bank.signed(np.vdot(wave, np.roll(wave, -8))),
                            "expected_site_probability": p}
        for m in (1, -1):
            pol = source_polarization if m == archived_polarization else source_polarization.conj()
            state = embedding @ pol
            oriented = rot if k == 1 else rot.T
            # The field return is scalar on the polarization factor and cancels
            # between the two paths after a successful same-field material herald.
            angular_reads[f"k{k}_pol{m}"] = {
                "counts": bank.categories(np.array([np.vdot(state, x @ state).real
                                                     for x in projectors(oriented)])),
                "held_double_rotation": bank.signed(np.vdot(state, oriented @ oriented @ state))}
    currents_read = current_record(bank, absorption(vector, currents))
    # Additional conditional preparations drawn until a fixed accepted denominator is
    # reached. Independently re-enroll every current and polarimeter trial.
    enrollment = {}
    for k in (1, -1):
        herald_banks = 2 * 3 + (2 * 36 if k == 1 else 0)
        required = herald_banks * SHOTS
        refused = int(bank.rng.negative_binomial(required, material_herald(k, mass, vector)))
        enrollment[str(k)] = {"required_heralds": required, "rejected_starts": refused}
    return {"arrival": arrivals, "archived_positive_winding_polarization": archived_polarization,
            "spatial": angular_reads, "matter": currents_read,
            "conditional_enrollments": enrollment}


def full_rotation_filters(bank, contrast):
    # Ordered source positions rotate with the receiver. On its two first-sector
    # factors the intrinsic proper icosahedral representation is 3 tensor 3.
    swap = np.eye(9).reshape(3, 3, 3, 3).transpose(1, 0, 2, 3).reshape(9, 9)
    trace = np.eye(3).ravel() / np.sqrt(3)
    p0 = np.outer(trace, trace)
    p1 = (np.eye(9) - swap) / 2
    projections = (p0, p1, np.eye(9) - p0 - p1)
    single = mv.seam_kraus((0, 1), contrast)[0][:3, :3]
    double = np.kron(single, single)
    proportions = {}
    for name, vec in gauge.pair_modes().items():
        frame = double @ vec
        probs = np.array([np.vdot(frame, p @ frame).real for p in projections])
        proportions[name] = bank.categories(probs)

    # All 24 spatial proper rotations of the protected cubic scalar at rest.
    # The private circle keeps its orientation under this 3-dimensional group.
    cubic = []
    for axes in permutations(range(3)):
        for signs in product((1, -1), repeat=3):
            r = np.eye(3)[:, axes] * signs
            if np.linalg.det(r) < 0:
                continue
            labels = []
            for axis, sign in zip(axes, signs):
                labels.extend((2 * axis + int(sign < 0), 2 * axis + int(sign > 0)))
            cubic.append(np.eye(8)[:, labels + [6, 7]])
    trivial = sum(cubic) / len(cubic)
    gate = scalar_field.period(2 * np.pi / SIZE * np.array([0, 0, 0, 1]))
    receipts = {}
    difference = (np.eye(8)[0] - np.eye(8)[1]) / np.sqrt(2)
    for name, packet in (("equal_coin", scalar_field.EQUAL), ("odd_control", difference)):
        evolved = np.linalg.matrix_power(gate, 2 * T) @ packet
        q = np.vdot(evolved, trivial @ evolved).real
        receipts[name] = bank.categories(np.array([q, 1-q]))
    return {"local_pair_icosahedral_1_3_5_counts": proportions, "proper_cubic_rotations": len(cubic),
            "scalar_cubic_trivial_other_counts": receipts}


def positive_controls(bank, mass, vector, gw, gy):
    initial = material_herald(1, mass, vector)
    results = {}
    for name, w, sec in (("vector", 1, 0), ("second_triplet", 2, 1), ("longitudinal", 0, 0)):
        state, rot = angular_state(0, w, sec)
        p = np.array([np.vdot(state, pj @ state).real for pj in projectors(rot)])
        results[name] = {"same_field_site_hits": bank.binary(initial), "character_counts": bank.categories(p),
                         "held_double_rotation": bank.signed(np.vdot(state, rot @ rot @ state))}
    source = np.einsum("i,ijk->jk", vector, matter_vertices(gw, gy, .5))
    results["selected_field_source_norm"] = float(np.linalg.norm(source))
    return results


def run():
    mass_archive = json.loads(gauge.RESULT.read_bytes())
    scan = next(s for s in json.loads(gauge.SEAM.read_bytes())["results"]
                if s["source_squared_mismatch"] == .64)
    (gw, gy), _ = gauge.measured_coefficients(scan, True)
    contrast = np.sqrt(scan["stock_booking"]["phi_estimate"])
    mass, channels = gauge.source_map(gw, gy, False)
    currents = matter_vertices(gw, gy, .5)
    foil = matter_vertices(gw, gy, .5, reverse_y=True)
    readers = []
    count = 0
    for seed, old in zip(np.random.SeedSequence(SEED).spawn(2), mass_archive["labs"], strict=True):
        bank = Station(seed)
        local, scalar = native_local(bank, contrast), scalar_mismatch(bank, contrast)
        scalar_spatial = cubic_scalar(bank)
        field = {label: routed_read(bank, channels[label], mass, currents) for label in LABELS}
        comparison = {name: current_record(bank, absorption(channels[name][0], foil))
                      for name in ("photon+", "Z")}
        comparison["no_vertex"] = current_record(bank, absorption(channels["Z"][0], 0 * currents))
        checks = positive_controls(bank, mass, channels["Z"][0], gw, gy)
        readers.append({"clock_seed": old["clock_seed"], "opportunity_at_two_bits":old["appointments_at_opportunities"]["2"],
                        "colour_current_rank": colour_rank(field), "native_angular": local, "native_scalar": scalar, "protected_scalar_spatial": scalar_spatial, "routed": field,
                        "alternative_matter": comparison, "alternative_polarimeter": checks,
                        "full_rotation_filters": full_rotation_filters(bank, contrast)})
        count += bank.banks
    if count > LIMIT:
        raise ArithmeticError("Simultaneous readout budget exceeded")
    prior_scalar = []
    for row in json.loads(NATIVE_SCALAR.read_bytes())["labs"]:
        spec = row["spectroscopy"]
        read = spec["readouts"]
        prior_scalar.append({"booking": spec["booked_setting"]["phi"],
                             "stationary_stops": list(read["stationary"]["records"]),
                             "local_transitions": {key: {v: read[key]["short_time_fit"][v]
                                                         for v in ("frequency", "interval")}
                                                   for key in ("axial_circular", "opposite_circular")}})
    archive = json.loads(SOURCE.read_bytes())
    def sha(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()
    return {"schema": "oph.mv.boson_properties.v1", "shots":SHOTS, "banks_or_category_bounds": count,
            "joint_failure_bound": ALPHA, "maximum_banks": LIMIT, "mean_error": MEAN_ERR,
            "probability_error": PROB_ERR, "zero_hits_upper_probability": -np.expm1(np.log(ALPHA / LIMIT) / SHOTS),
            "ordered_spatial_weights": list(WEIGHTS),
            "charge_meter_slots": list(SLOTS), "charge_at_each_slot": CHARGE.tolist(),
            "electroweak_rates": [gw, gy], "supplied_colour_coupling": .5,
            "source_squared_booking": contrast**2, "site": STATION, "sites": SIZE, "time": T,
            "ancestry_sha256":{"gauge": sha(gauge.RESULT), "rates": sha(gauge.SEAM), "relay": sha(SOURCE),
                               "scalar": sha(SCALAR), "native_scalar": sha(NATIVE_SCALAR)},
            "archived_native_scalar": prior_scalar, "archived_field_gaps": archive["prior_propagating_field_gaps"],
            "native_two_hop_bounds": mass_archive["native_two_hop_upper_record_differences"], "labs": readers}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--write", action="store_true")
    g.add_argument("--check", action="store_true")
    args = p.parse_args()
    d = run()
    from .atlas import assemble
    for name, obj in (("results", d), ("atlas", assemble(d))):
        data = json.dumps(obj, allow_nan=False, indent=2 if name == "atlas" else None,
                          separators=None if name == "atlas" else (",", ":")) + "\n"
        path = HERE / f"{name}.json"
        if args.write:
            path.write_text(data)
        elif path.read_text() != data:
            raise SystemExit(f"{name} differs")
    if args.check:
        print("Boson properties and atlas reproduced.")


if __name__ == "__main__":
    main()
