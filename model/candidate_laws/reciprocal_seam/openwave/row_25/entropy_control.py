"""Compare transverse records and local work in two fixed-charge preparations."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import sympy as sp

from ..row_02.common_port import DOUBLE, VACANT, strict_components
from ..row_02.herald import quiet_return, require
from ..row_02.tagged_energy import DOWN, UP, transducer


HERE = Path(__file__).resolve().parent
ROW2 = HERE.parent / "row_02"
X = sp.Matrix([[0, 1], [1, 0]])
Z = sp.diag(1, -1)


def detector_table(rho, axis):
    """Return the (++,+-,-+,--) counts per unit probability on aligned axes."""
    projectors = [(sp.eye(2) + sign * axis) / 2 for sign in (1, -1)]
    return [sp.trace(sp.kronecker_product(left, right) * rho)
            for left, right in product(projectors, repeat=2)]


def entropy_bits(distribution):
    return sp.simplify(-sum(p * sp.log(p, 2) for p in distribution if p))


def marginal_at_candidate(rho):
    return sp.Matrix(2, 2, lambda i, j: sum(rho[2*i+k, 2*j+k] for k in (0, 1)))


def assay(rho, exchange, blank, registered_work):
    xx, zz = detector_table(rho, X), detector_table(rho, Z)
    require(zz == [0, sp.S.Half, sp.S.Half, 0], "Lost opposite charge readings")
    coin = (UP + DOWN) / sp.sqrt(2)
    reservoir = UP * UP.H

    def spent(marginal):
        preparation = sp.diag(sp.zeros(1), sp.kronecker_product(coin*coin.H, marginal, reservoir))
        return (blank.H * exchange * preparation * exchange.H * blank)[0]

    marginal = marginal_at_candidate(rho)
    require(marginal == sp.eye(2)/2, "Local preparation changed")
    unconditioned = spent(marginal)
    by_herald = {}
    for sign, vector in (("upper", UP), ("lower", DOWN)):
        effect = sp.kronecker_product(sp.eye(2), vector*vector.H)
        projected = effect * rho * effect
        probability = sp.trace(projected)
        conditional = spent(marginal_at_candidate(projected) / probability)
        require(str(conditional) == registered_work[sign]["candidate_empty_reservoir_double"],
                "Conditional local work differs from calibration")
        by_herald[sign] = str(conditional)
    require(unconditioned == sp.Rational(1, 4), "Local work law changed")
    spectrum = [p for p, count in rho.eigenvals().items() for _ in range(count) if p]
    return {
        "Z_joint": list(map(str, zz)), "X_joint": list(map(str, xx)),
        "X_opposite_probability": str(xx[1]+xx[2]),
        "Z_joint_entropy_bits": str(entropy_bits(zz)), "X_joint_entropy_bits": str(entropy_bits(xx)),
        "weak_pair_von_Neumann_entropy_bits": str(entropy_bits(spectrum)),
        "local_weight_held_spent": [str(1-unconditioned), str(unconditioned)],
        "local_weight_spent_given_partner_Z": by_herald,
        "mean_weight_change_in_apparatus_gaps": str(-unconditioned),
    }


def run():
    files = ["core-bookings.json", "tagged-energy.json", "neutral-pair-threshold.json"]
    raw = {name: (ROW2/name).read_bytes() for name in files}
    hashes = {name: sha256(blob).hexdigest() for name, blob in raw.items()}
    core, work, spectator = (json.loads(raw[name]) for name in files)
    require(hashes[files[0]] == work["core_receipt_sha256"] == spectator["inputs_sha256"][files[0]],
            "Different formation receipts")
    require(spectator["three_times_stock_charge"] == [0, 1, 1, 1, 0, -3, -3],
            "Spectator or weak charge calibration differs")
    require(quiet_return() == 47, "Native quiet return differs")
    exchange, _, blank = transducer()
    phase_flip = sp.kronecker_product(Z, sp.eye(2))
    results = []
    for birth, local, prior in zip(core["selected_pairs"], work["births"], spectator["births"], strict=True):
        endpoints = birth["endpoints"]
        require(endpoints == local["native_offsets_candidate_then_herald"] == prior["candidate_and_partner"],
                "Different source or partner")
        require(all(c["decision"] == "quiet" and c["own_load"] == 1
                    for events in birth["later_contacts_by_endpoint"] for c in events),
                "Stock underwent another material change")
        loads = birth["formation_loads"]
        require(sorted(loads) == [0, 2], "No strict birth")
        column = strict_components(*(DOUBLE if q == 2 else VACANT for q in loads))
        singlet = sum((v*v.H for v in column.values()), sp.zeros(4))
        flipped = phase_flip * singlet * phase_flip.H
        mixed = (singlet + flipped)/2
        require(phase_flip * flipped * phase_flip.H == singlet, "Recorded reversal did not undo the phase")
        require(detector_table(flipped, X) == [sp.S.Half, 0, 0, sp.S.Half],
                "Transverse detector failed to distinguish the reversed phase")
        formed = assay(singlet, exchange, blank, local["readings_given_early_herald"])
        dephased = assay(mixed, exchange, blank, local["readings_given_early_herald"])
        require(formed["X_opposite_probability"] == "1" and dephased["X_opposite_probability"] == "1/2",
                "Wrong transverse comparison")
        results.append({"offsets_candidate_partner": endpoints, "formation_loads": loads,
                        "native_unheralded_pair": formed, "unread_random_Z_on_candidate": dephased})
    return {
        "law": "Reciprocal Seam v3", "level": core["level"], "release": core["release"],
        "source_hashes": hashes,
        "preparation": "Use the two registered native strict births without measuring either weak sign. Park the independently prepared three-colour singlet of code charge +1 outside both operations throughout. The initial determinant double has charge -1 and the vacancy zero. Add a fair idle-or-Z operation on the candidate in the comparison arm and ignore the choice. Both arms have one weak upper and one weak lower with certainty. The persistent spectator and the two weak charges always sum to zero.",
        "readers": "On separate matched replicas, record the two weak signs on aligned X or Z axes, in order ++,+-,-+,--. A positive Z is upper, with charge zero; a negative Z is lower, with charge -1. For the work panel use the row 2 added local inverse-repair transducer with a prepared upper reservoir and one preloaded weight gap. The conditional weight panels read the partner Z first. Keep the transverse panel unheralded. All probabilities are exact circuit predictions on the archived sharp histories.",
        "phase_control": "With the applied Z recorded, the flipped arm always gives equal X signs. Undoing the recorded Z restores the native pair. The entropy of the weak pair and its X detector readings is quoted after ignoring the randomizer; accounting for its record changes the entropy.",
        "births": results,
        "scope": "The charged spectator was present before formation. This control supplies a three-charge ledger without a neutron conversion, identified antineutrino or parity measurement. Agreement of the local weight distributions constrains only this meter. The preparation apparatus, total stress-energy and an independent gravitational readout are unmeasured.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        require(result == json.loads((HERE/"entropy-control.json").read_bytes()), "Receipt differs")
        print("Verified the fixed-charge entropy and local-work control on both births.")
    else:
        print(json.dumps(result, indent=2))
