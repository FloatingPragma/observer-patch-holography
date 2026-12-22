"""Mass-blind identity measurements on four preselected circular preparations."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, expm
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell
from model.experiments.mamenas_visser_family_measurements.assignments.leptons.helicity import (
    PAULI,
)
from model.experiments.mamenas_visser_family_measurements.gauge_symmetry.__main__ import (
    actions,
)
from model.experiments.mamenas_visser_defect_catalogue.particle_search.colour_and_nucleons import (
    pair_modes,
)
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as source,
)

HERE = Path(__file__).parent
SHOTS = 2**20
CAP = 32768
ERR_RATE = float(np.sqrt(np.log(2 * CAP / 0.01) / (2 * SHOTS)))
SEEDS = (937311, 937321)
CHARGES = (-1, 0, 1)
PHI = np.pi / 3
SLOTS = ("positive_circular", "axial_host", "negative_circular")


def interval(count):
    p = count / SHOTS
    return [p, max(0, p - ERR_RATE), min(1, p + ERR_RATE)]


def binary(p, rng):
    return int(rng.binomial(SHOTS, float(np.clip(p, 0, 1))))


def read_amplitude(z, rng):
    count = [binary((1 + t) / 2, rng) for t in (z.real, z.imag)]
    means = [2 * c / SHOTS - 1 for c in count]
    return {
        "positive_xy": count,
        "signed_X": [
            means[0],
            max(-1, means[0] - 2 * ERR_RATE),
            min(1, means[0] + 2 * ERR_RATE),
        ],
        "signed_Y": [
            means[1],
            max(-1, means[1] - 2 * ERR_RATE),
            min(1, means[1] + 2 * ERR_RATE),
        ],
    }


def archive_inputs():
    raw = sphere.EXCERPT.read_bytes()
    excerpt = json.loads(raw)
    tape = sphere.steps(excerpt)
    word = sphere.first_word(excerpt)
    first = source.source_ports(excerpt)
    effort = [sum(s < 0 and p in (a, b) for a, b, _, s in tape) for p in range(12)]
    ports = first + [
        p
        for p in range(12)
        if p not in first
        and word[p] == word[first[-1]]
        and effort[p] == effort[first[-1]]
    ]
    # Reproduce the stock calibrations alone. No rest or recoil response is read.
    rng = np.random.default_rng(source.SEED)
    bookings = {n: source.comparison_stock(n, rng)["contrast"] for n in source.MESHES}
    return raw, tape, word, ports, {n: bookings[n] for n in (1, 64)}


def checked_source(tape, word, p, contrast):
    sec = word[p]
    delivered = source.material(tape, p, sec, np.sqrt(2))[0] @ np.eye(3)[0]
    service, fired = source.material(tape, p, sec, contrast)
    host, circular, _ = source.modes(service)
    basis = np.column_stack([circular[:, 0], host, circular[:, 1]])
    return basis, abs(basis.conj().T @ delivered) ** 2, fired


def spatial_controls(port, sector, group, basis):
    # A5 actions also move the addressed source. All tested words bring it home.
    directions = law.port_vectors()[0]
    five = next(
        item
        for item in group
        if item[0][port] == port
        and abs(np.trace(item[1]) - (1 + np.sqrt(5)) / 2) < 1e-12
        and Rotation.from_matrix(item[1]).as_rotvec() @ directions[port] > 0
    )
    x, y = [
        next(item for item in group if np.allclose(item[1], target, atol=1e-12))
        for target in (np.diag([1, -1, -1]), np.diag([-1, 1, -1]))
    ]
    words = {
        "turn_2pi": [(five, 1)] * 5,
        "turn_4pi": [(five, 1)] * 10,
        "perpendicular_commutator": [(x, 1), (y, 1), (x, -1), (y, -1)],
    }

    def spinor(g):
        r = Rotation.from_matrix(g).as_rotvec()
        a = np.linalg.norm(r)
        return np.cos(a / 2) * np.eye(2) - 1j * np.sin(a / 2) * np.einsum(
            "i,ijk->jk", r / a, PAULI
        )

    order = basis[:, [0, 2, 1]]
    outputs = {}
    for label, operations in words.items():
        location = port
        accum = {
            k: np.eye(3, dtype=complex)
            for k in ("canonical_vector", "scalar_phase", "geometric_spinor")
        }
        for element, sign in operations:
            perm, physical, _ = element
            location = int((perm if sign == 1 else np.argsort(perm))[location])
            vect = element[sector + 1]
            steps = {
                "canonical_vector": vect,
                "scalar_phase": vect
                * (np.exp(1j * np.pi / 5) if element is five else 1),
                "geometric_spinor": order
                @ block_diag(spinor(physical), 1)
                @ order.conj().T,
            }
            for k, m in steps.items():
                accum[k] = (m if sign == 1 else m.conj().T) @ accum[k]
        if location != port:
            raise ValueError("Spatial word does not close")
        outputs[label] = accum
    return outputs


def spin_records(controls, basis, rng):
    data = {}
    for word, arms in controls.items():
        out = {}
        for k, u in arms.items():
            out[k] = [read_amplitude(np.vdot(v, u @ v), rng) for v in basis.T]
        out["dephased_paths"] = [read_amplitude(0j, rng) for _ in SLOTS]
        data[word] = out
    return data


def charge_pointer(q, polarity, neighbour_turn):
    # Both the calibration and the signal meter are actual three-level neighbour stocks.
    # The previously published turn is a common output frame for its two analysis settings.
    w = np.array(
        [np.exp(-0.5j * polarity * PHI * q), np.exp(0.5j * polarity * PHI * q), 0]
    ) / np.sqrt(2)
    delivered = neighbour_turn @ w
    in_frame = neighbour_turn.conj().T @ delivered
    return 2 * np.conj(in_frame[0]) * in_frame[1]


def charge_phase(banks):
    angles = []
    radii = []
    for bank in banks:
        z = bank["signed_X"][0] + 1j * bank["signed_Y"][0]
        angles.append(np.angle(z))
        radii.append(np.arcsin(2 * np.sqrt(2) * ERR_RATE / abs(z)))
    phase = (angles[1] - angles[0]) / 2
    uncertainty = sum(radii) / 2
    return [phase, phase - uncertainty, phase + uncertainty]


def normalized(phase, calibration):
    x, lo, hi = phase
    c, cl, ch = calibration
    if cl <= 0:
        raise ValueError("Unresolved positive reference")
    extrema = [a / b for a in (lo, hi) for b in (cl, ch)]
    return [x / c, min(extrema), max(extrema)]


def contacts(source_basis, edge, sector, rng):
    # The comparison bank is independent of the delivered carriers. Their two sectors
    # are opposite, hence unlike copies give AB-minus with probability 1/2.
    ops = law.seam_kraus(edge, np.sqrt(2))
    s = slice(3 * sector, 3 * sector + 3)
    r = slice(3 * (1 - sector), 3 * (1 - sector) + 3)
    src, ref = ops[sector][s, s], ops[1 - sector][r, r]
    dial = {}
    for q in (-1, 0, 1):
        pair = [read_amplitude(charge_pointer(q, pol, ref), rng) for pol in (-1, 1)]
        dial[str(q)] = {"banks": pair, "phase": charge_phase(pair)}
    charge = {}
    qop = source_basis @ np.diag(CHARGES) @ source_basis.conj().T
    for arm in ("product", "source_coupled"):
        rows = []
        for v in source_basis.T:
            left = np.zeros(6, dtype=complex)
            left[s] = v
            right = np.zeros(6, dtype=complex)
            right[r] = np.array([1, 1, 0]) / np.sqrt(2)
            joint = np.kron(left, right)
            fixed = law.channel(law.pair_kraus(ops), np.outer(joint, joint.conj()))
            pair = []
            for pol in (-1, 1):
                if arm == "source_coupled":
                    # Actual joint, post-service pointer coupling in the calibrated frames.
                    Q = np.zeros((6, 6), complex)
                    Q[s, s] = src @ qop @ src.conj().T
                    Z = np.zeros((6, 6), complex)
                    Z[r, r] = ref @ np.diag([1, -1, 0]) @ ref.conj().T
                    coupling = expm(-0.5j * pol * PHI * np.kron(Q, Z))
                    output = coupling @ fixed @ coupling.conj().T
                else:
                    output = fixed
                _, receiver = law.marginals(output)
                rho = ref.conj().T @ receiver[r, r] @ ref
                pair.append(read_amplitude(2 * rho[1, 0], rng))
            rows.append(
                {
                    "banks": pair,
                    "response_in_reference_units": normalized(
                        charge_phase(pair), dial["1"]["phase"]
                    ),
                }
            )
        charge[arm] = rows
    # Optional pulse on source and current reference. Orthogonal total-charge
    # blocks take a charged source to its axial partner with the compensating sign.
    pulse = np.eye(9, dtype=complex)
    for initial, final in ((1, 3), (7, 5)):
        pulse[np.ix_((initial, final), (initial, final))] = np.array(
            [[1, -1j], [-1j, 1]]
        ) / np.sqrt(2)
    weak = {}
    for arm, interaction in (("product", np.eye(9)), ("source_coupled", pulse)):
        measured = []
        for j, v in enumerate(source_basis.T):
            # Resolve both end-stocks in frames carried by the known conditional service.
            # The reference begins at index one (zero) in either arm.
            psi = np.kron(v, np.eye(3)[1])
            into_frame = np.kron(source_basis.conj().T, np.eye(3))
            delivered = (
                np.kron(src @ source_basis, ref) @ interaction @ into_frame @ psi
            )
            recovered = np.kron((src @ source_basis).conj().T, ref.conj().T) @ delivered
            prob = abs(recovered.reshape(3, 3)) ** 2
            count = rng.multinomial(SHOTS, (prob / prob.sum()).ravel()).reshape(3, 3)
            daughter_pointer = j if j != 1 else 1
            good = int(count[1, daughter_pointer]) if j != 1 else int(count[1, 1])
            wrong = (
                int(count[1, 2 - daughter_pointer])
                if j != 1
                else int(count.sum() - count[1, 1])
            )
            measured.append(
                {
                    "counts_slot_by_pointer": count.tolist(),
                    "tagged_daughter_or_host_survival": interval(good),
                    "wrong_sign_or_host_leakage": interval(wrong),
                }
            )
        weak[arm] = measured
    return {
        "neighbour": edge[1],
        "positive_analytic_reference": PHI,
        "reference_standards": dial,
        "charge": charge,
        "weak": weak,
    }


def colour_response(basis, sector, rng):
    # Calibrated first-sector SU(3) pulse menu from the RER colour frame.
    menu = {
        name: m.reshape(3, 3) for name, m in pair_modes().items() if name != "trace"
    }
    data = {}
    for name, T in sorted(menu.items()):
        U = block_diag(expm(-1j * (np.pi / 2) * T), np.eye(3))
        arms = {}
        for arm, material in (("returned", sector), ("first_sector_reference", 0)):
            bank = []
            for v in basis.T:
                ket = np.zeros(6, dtype=complex)
                ket[3 * material : 3 * material + 3] = v
                p = 1 - abs(np.vdot(ket, U @ ket)) ** 2
                count = binary(p, rng)
                bank.append({"changed": count, "change_interval": interval(count)})
            arms[arm] = bank
        data[name] = arms
    return data


def passes_charge(arm):
    return all(
        lo >= desired - 0.1 and hi <= desired + 0.1
        for (_, lo, hi), desired in zip(
            (x["response_in_reference_units"] for x in arm), CHARGES, strict=True
        )
    )


def passes_spin(spin, arm):
    return all(
        (
            row["signed_X"][1] > 0.95
            if word == "turn_4pi"
            else row["signed_X"][2] < -0.95
        )
        for word, arms in spin.items()
        for row in [arms[arm][0], arms[arm][2]]
    )


def passes_weak(rows):
    return (
        all(
            rows[i]["tagged_daughter_or_host_survival"][1] > 0.25
            and rows[i]["wrong_sign_or_host_leakage"][2] < 0.03
            for i in (0, 2)
        )
        and rows[1]["wrong_sign_or_host_leakage"][2] < 0.03
    )


def run():
    raw, tape, word, ports, bookings = archive_inputs()
    group = actions()
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        all_rows = []
        for mesh, contrast in bookings.items():
            for port in ports:
                sec = word[port]
                neighbour = next(j for j in cell().neighbours[port] if word[j] != sec)
                basis, weights, fired = checked_source(tape, word, port, contrast)
                enrollment = rng.multinomial(SHOTS, weights / weights.sum())
                contact = contacts(basis, (port, neighbour), sec, rng)
                spin = spin_records(
                    spatial_controls(port, sec, group, basis), basis, rng
                )
                nativeq = passes_charge(contact["charge"]["product"])
                nativew = passes_weak(contact["weak"]["product"])
                active = binary(0.5, rng)
                # Per slot: eight charge quadratures, two weak coincidences,
                # 24 spatial quadratures and eight same-sector colour measurements.
                accepted_per_slot = 42 * SHOTS
                herald_rng = np.random.default_rng(
                    np.random.SeedSequence([seed, mesh, port, 347])
                )
                attempts = [
                    {
                        "accepted": accepted_per_slot,
                        "refused": int(
                            herald_rng.negative_binomial(accepted_per_slot, p)
                        ),
                    }
                    for p in weights
                ]
                # Each bank uses an independently re-prepared stock conditioned on
                # an active, publicly frozen booking. The source survey retains all slots.
                all_rows.append(
                    {
                        "mesh": mesh,
                        "port": port,
                        "sector": sec,
                        "fired_word": fired,
                        "contrast": contrast,
                        "enrollment_counts": enrollment.tolist(),
                        "source_enrollments_all_terminal_settings": attempts,
                        "one_shot_AB_minus_plus_check": [active, SHOTS - active],
                        "neighbor_contact": contact,
                        "spatial_controls": spin,
                        "colour_pulses": colour_response(
                            basis,
                            sec,
                            np.random.default_rng(
                                np.random.SeedSequence([seed, mesh, port, 203])
                            ),
                        ),
                        "gates": {
                            "native_charge": nativeq,
                            "native_weak": nativew,
                            "native_coherent_spatial_loop": "unavailable",
                            "calibrated_charge_control": passes_charge(
                                contact["charge"]["source_coupled"]
                            ),
                            "calibrated_weak_control": passes_weak(
                                contact["weak"]["source_coupled"]
                            ),
                            "coherent_vector_parity": passes_spin(
                                spin, "canonical_vector"
                            ),
                            "scalar_rephase_parity": passes_spin(spin, "scalar_phase"),
                            "geometric_spinor_parity": passes_spin(
                                spin, "geometric_spinor"
                            ),
                            "native_candidate": False
                            if not (nativeq and nativew)
                            else None,
                        },
                    }
                )
        labs.append({"seed": seed, "rows": all_rows})
    return {
        "schema": "oph.mv.mass_blind_charged_lepton_identity.v1",
        "source_sha256": hashlib.sha256(raw).hexdigest(),
        "shots_per_bank": SHOTS,
        "simultaneous_confidence": 0.99,
        "max_scalar_intervals": CAP,
        "scalar_interval_count_upper_bound": 2752,
        "signed_radius": 2 * ERR_RATE,
        "level": 13,
        "cell": 0,
        "ports": ports,
        "slots": SLOTS,
        "labs": labs,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true")
    g.add_argument("--write", action="store_true")
    a = p.parse_args()
    f = HERE / "results.json"
    content = json.dumps(run(), indent=1, allow_nan=False) + "\n"
    if a.write:
        f.write_text(content)
    elif f.read_text() != content:
        raise SystemExit("Identity assay differs")
    else:
        print("Mass-blind identity records reproduced.")


if __name__ == "__main__":
    main()
