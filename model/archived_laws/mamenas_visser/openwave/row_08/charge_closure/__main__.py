"""Test the conserved-charge attachment of the measured conjugate pair."""
from hashlib import sha256
from pathlib import Path
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import run_cli
from ...row_09.__main__ import frame

HERE = Path(__file__).resolve().parent
EDGE = (0, 1)


def swap_matrix():
    return np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)


def inventory_audit():
    swap = swap_matrix()
    n = np.kron(law.SECTORS[1], np.eye(6)) + np.kron(np.eye(6), law.SECTORS[1])
    worst = 0.0
    tested = 0
    for a, b in law.LABELLING:
        for edge in ((a, b), (b, a)):
            for s in (0, 0.5, math.sqrt(2)):
                for sign in (1, -1):
                    compare = (np.eye(36) + sign*swap)/2
                    for k in law.pair_kraus(law.seam_kraus(edge, s)):
                        branch = k @ compare
                        worst = max(worst, float(np.max(abs(n @ branch - branch @ n))))
                        tested += 1
    mutation = np.eye(6)[[3, 1, 2, 0, 4, 5]]
    changed = np.kron(mutation, np.eye(6))
    mutation_residual = float(np.max(abs(n @ changed - changed @ n)))
    if worst > 2e-13 or mutation_residual < 0.9:
        raise ArithmeticError("the total-sector branch identity or its integrity control failed")
    return {"branch_matrices_checked": tested, "max_inventory_commutator": worst,
            "sector_changing_control_residual": mutation_residual}


def run():
    """Exact observer laws for the same pair and its proposed signed meter."""
    rows = []
    supports = []
    for sector in (0, 1):
        modes = np.pad(frame(EDGE, sector), ((3*sector, 3*(1-sector)), (0, 0)))
        # Complete fixed detector: three local levels and the other material sector.
        other = law.SECTORS[1-sector]
        effects = [np.outer(v, v.conj()) for v in modes.T] + [other]
        for tag, column, initial in (("minus", 0, -1), ("plus", 2, 1)):
            v = modes[:, column]
            rho = np.outer(v, v.conj())
            supports.append({"sector": sector, "circular_tag": tag,
                "sector_probabilities": [law.probability(rho, p) for p in law.SECTORS]})
            for a, b in law.LABELLING:
                if 0 not in (a, b):
                    continue
                for edge in ((a, b), (b, a)):
                    for s in (0, 0.5, math.sqrt(2)):
                        out = law.channel(law.seam_kraus(edge, s), rho)
                        p = [law.probability(out, e) for e in effects]
                        if min(p) < -2e-13 or abs(sum(p)-1) > 2e-13:
                            raise ArithmeticError("incomplete signed-charge instrument")
                        mean = p[2]-p[0]
                        rows.append({"sector": sector, "source": tag, "edge": edge,
                            "contrast": s, "complete_level_probabilities": p,
                            "initial_signed_mean": initial, "served_signed_mean": mean,
                            "absolute_signed_charge_drift": abs(mean-initial)})
    worst = max(rows, key=lambda r:r["absolute_signed_charge_drift"])
    if worst["absolute_signed_charge_drift"] < 0.01:
        raise ArithmeticError("the nominated signed meter was not distinguished from a conserved charge")
    archive = HERE.parents[1] / "observer_metrology/conserved_charge/results.json"
    return {"schema":"oph.mv.conjugate_charge_closure.v1",
        "law_sha256":sha256(Path(law.__file__).read_bytes()).hexdigest(),
        "conserved_meter_receipt_sha256":sha256(archive.read_bytes()).hexdigest(),
        "protocol_sha256":sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest(),
        "summary":{"same_triplet_conjugates_have_equal_conserved_charge":True,
            "nonzero_opposite_charges_in_this_meter_family":False,
            "largest_signed_meter_drift":worst,
            "retained_inventory":inventory_audit()},
        "fixed_source_sector_records":supports,"signed_meter_all_settings":rows,
        "scope":"Universally conserved additive one-port meters on the registered service and this same-triplet pair. Collective field-carried and restricted-sector charge dictionaries require their own source tests."}


if __name__ == "__main__":
    run_cli(__file__, run)
