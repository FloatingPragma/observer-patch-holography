"""Paired delivery, sector-preserving alternatives, and two complementary return tests."""
import argparse
import json
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_04.independent_release.channel import (
    EDGES, reference_turn,
)
from model.candidate_laws.mamenas_visser.openwave.row_04.independent_release.flight import is_active
from model.experiments.mamenas_visser.__main__ import axes, rank_one, turn_reader


HERE = Path(__file__).resolve().parent
IDENTITY = np.eye(36)
TRACIAL = law.SECTORS[0] / 3
OCCUPIED = [6 * i + j for i in range(3) for j in range(3)]
OMEGA = law.SECTORS[0].ravel() / np.sqrt(3)
SINGLET = np.outer(OMEGA, OMEGA)
FOURIER = np.exp(2j * np.pi * np.outer(np.arange(3), np.arange(3)) / 3) / np.sqrt(3)


def phase_gate(angle):
    return IDENTITY + (np.exp(1j * angle) - 1) * SINGLET


def setting_phase(contrast):
    # Smooth alternative chosen specifically to test identifiability of the archived settings.
    squared = contrast**2
    return 3 * np.pi / 8 * squared * (squared - 2 / 3)


def port_readings(joint):
    return [(1 + np.trace(port @ port).real) / 2 for port in law.marginals(joint)]


def rotated(joint, gate):
    return gate @ joint @ gate.conj().T


def complementary_returns(isometry, ideal):
    """Joint success on each independently prepared pair of basis labels, with leakage counted."""
    result = []
    for local in (np.eye(3), FOURIER):
        basis = np.kron(local, local)
        overlap = (ideal @ basis).conj().T @ (isometry @ basis)
        result.append(np.abs(np.diag(overlap)) ** 2)
    return np.array(result)


def first_active_contact():
    source, _ = turn_reader(law.port_vectors()[0], EDGES[0])
    incident = [edge for edge in EDGES if EDGES[0][0] in edge]
    chance = Fraction()
    for edge in incident:
        a, b = (source, TRACIAL) if edge[0] == EDGES[0][0] else (TRACIAL, source)
        means = [(1 + law.probability(x, y)) / 2 for x, y in ((a, a), (b, b), (a, b))]
        plus = [Fraction(value).limit_denominator(100) for value in means]
        np.testing.assert_allclose(means, [float(value) for value in plus], atol=1e-12, rtol=0)
        for signs in product((0, 1), repeat=3):
            code = sum(bit * weight for bit, weight in zip(signs, (4, 2, 1), strict=True))
            if is_active(code):
                mass = Fraction(1, len(EDGES))
                for bit, prob in zip(signs, plus, strict=True):
                    mass *= prob if bit else 1 - prob
                chance += mass
    return chance


def catalogue_check():
    # Rebuild both signed preparations and the source / neighbour quadrature of the early catalogue.
    edge, contrast = (0, 1), np.sqrt(2 / 3)
    gamma, delta = law.cell_seam_terms(edge)
    _, modes = np.linalg.eigh((1j * contrast * gamma + contrast**2 * delta)[:3, :3])
    zero, upper = [np.pad(v, (0, 3)) for v in modes[:, 1:].T]
    quadrature = (zero + 1j * upper) / np.sqrt(2)
    effect = np.outer(quadrature, quadrature.conj())
    kraus = law.pair_kraus(law.seam_kraus(edge, contrast))
    archived = HERE.parents[4] / "experiments/mamenas_visser_defect_catalogue/catalogue.json"
    # The original catalogue records the single-contact probability to twelve decimal places.
    reference = json.loads(archived.read_text())["phase_transfer"]["cohorts"]
    readings = []
    for sign, prior in zip((1, -1), reference, strict=True):
        ray = (zero + sign * upper) / np.sqrt(2)
        native = law.channel(kraus, np.kron(np.outer(ray, ray.conj()), TRACIAL))
        row = {"launch_sign": sign}
        for name, angle in (("native", 0), ("reflection", np.pi), ("smooth", setting_phase(contrast))):
            row[name] = [round(law.probability(port, effect), 10)
                         for port in law.marginals(rotated(native, phase_gate(angle)))]
        stored = [prior[key]["probability"] for key in ("source_quadrature", "receiver_quadrature")]
        np.testing.assert_allclose(row["native"], stored, rtol=0, atol=1e-9)
        readings.append(row)
    return readings


def run():
    vectors = law.port_vectors()[0]
    reflection = phase_gate(np.pi)
    address_swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    np.testing.assert_allclose(reflection @ address_swap, address_swap @ reflection, atol=1e-12)
    np.testing.assert_allclose(reflection.conj().T @ reflection, IDENTITY, atol=1e-12)
    settings = []
    launch_checks = 0
    first_contacts = {"native": [], "reflection": []}
    for edge in EDGES:
        along, normal = axes(vectors, edge)
        pilot_stocks = [np.kron(rank_one(along), rank_one(normal)),
                        *(np.kron(a, b) / 9 for a in law.SECTORS for b in law.SECTORS)]
        for active in (False, True):
            contrast = np.sqrt(2) if active else 0.
            one = law.seam_kraus(edge, contrast)
            joint = law.pair_kraus(one)
            whole_turn = np.kron(sum(one), sum(one))
            np.testing.assert_allclose(whole_turn @ reflection, reflection @ whole_turn, atol=1e-12)
            for stock in pilot_stocks:
                native = law.channel(joint, stock)
                np.testing.assert_allclose(rotated(native, reflection), native, atol=1e-12)

            independent = reference_turn(edge, active)[:, :3]
            ideal = np.kron(independent, independent)
            output = joint[0][:, OCCUPIED]
            row = {"seam": list(edge), "active": active, "arms": {}}
            for name, gate in (("native", IDENTITY), ("reflection", reflection),
                               ("smooth", phase_gate(setting_phase(contrast)))):
                probe = gate @ output
                returns = complementary_returns(probe, ideal)
                process = abs(np.trace(ideal.conj().T @ probe) / 9) ** 2
                row["arms"][name] = {
                    "paired_basis_returns_Z_and_F": returns.round(10).tolist(),
                    "process_fidelity": round(float(process), 10),
                }
                if process + 1e-12 < returns.mean(axis=1).sum() - 1:
                    raise ArithmeticError("complementary basis bound")

            # All 60 historical launch polarizations against all their possible first incident contacts.
            for donor in EDGES:
                if donor[0] not in edge:
                    continue
                launch, _ = turn_reader(vectors, donor)
                home = edge.index(donor[0])
                sites = [TRACIAL, TRACIAL]
                sites[home] = launch
                native = law.channel(joint, np.kron(*sites))
                for arm, angle, expected in (("native", 0, (1, 2 / 3)),
                                             ("reflection", np.pi, (187 / 243, 178 / 243))):
                    probabilities = port_readings(rotated(native, phase_gate(angle)))
                    observed = [probabilities[home], probabilities[1 - home]]
                    np.testing.assert_allclose(observed, expected, rtol=0, atol=1e-12)
                    first_contacts[arm].append(observed)
                launch_checks += 1
            settings.append(row)
    return {
        "schema": "mv.row04.endpoint-witness.1",
        "acquisition": "Exact conditional model probabilities, rounded to ten decimal places; no detector draws.",
        "first_source_commit": "2b09a4b32adf80fc0da71e1bde102c001009fdea",
        "matched_settings": len(settings),
        "matched_launch_contact_settings": launch_checks,
        "computed_first_contact_ranges_home_neighbour": {
            arm: {"minimum": np.min(pairs, axis=0).round(10).tolist(),
                  "maximum": np.max(pairs, axis=0).round(10).tolist()}
            for arm, pairs in first_contacts.items()
        },
        "original_catalogue_source_neighbour_probabilities": catalogue_check(),
        "first_incident_contact_home_neighbour_background": {
            "native": ["1", "2/3", "2/3"], "reflection": ["187/243", "178/243", "2/3"],
            "smooth_inactive": ["1", "2/3", "2/3"], "smooth_active": ["187/243", "178/243", "2/3"],
        },
        "smooth_first_uniform_booking_unresolved_probability": str(first_active_contact()),
        "settings": settings,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write the diagnostic Born probabilities")
    args = parser.parse_args()
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    destination = HERE / "results.json"
    if args.write:
        destination.write_text(data)
    elif data != destination.read_text():
        raise SystemExit("The endpoint response differs from the saved calculation.")
    print("Verified 120 settings, 1,200 source/contact settings and both catalogue quadratures.")
