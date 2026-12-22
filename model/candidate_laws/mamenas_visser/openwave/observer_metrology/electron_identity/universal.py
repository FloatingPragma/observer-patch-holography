"""Finite matrix checks of the isolated rotations used in the cell fixed-point proof."""

import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law

HERE = Path(__file__).resolve().parent
CONTRASTS = (0.125, 0.5, 1.0, float(np.sqrt(2)))


def triplet(edge, sector, contrast):
    block = slice(3*sector, 3*sector + 3)
    u = law.seam_kraus(edge, contrast)[sector][block, block]
    np.testing.assert_allclose(u.imag, 0, atol=1e-13)
    np.testing.assert_allclose(u.real.T @ u.real, np.eye(3), atol=1e-13)
    return u.real


def commutator(u, v):
    return u @ v @ u.T @ v.T


def audit():
    checks = []
    for s in CONTRASTS:
        cases = []
        for p in range(12):
            edges = [e for e in law.LABELLING if p in e]
            incoming = [e for e in edges if e[1] == p]
            outgoing = [e for e in edges if e[0] == p]
            e, f = max((incoming, outgoing), key=len)[:2]
            for sector in (0, 1):
                u, v = [triplet(edge, sector, s) for edge in (e, f)]
                isolated = commutator(u, v)
                axis = Rotation.from_matrix(isolated).as_rotvec()
                angle = float(np.linalg.norm(axis))
                axis /= angle
                separation = [float(np.linalg.norm(np.cross(axis, g @ axis))) for g in (u, v)]
                which = int(np.argmax(separation))
                alpha, beta = [float(Rotation.from_matrix(g).magnitude()) for g in (u, v)]
                if not (0 < angle < 2 * min(alpha, beta) < np.pi and separation[which] > 0):
                    raise ArithmeticError("The proposed isolated pair of axes failed")
                # The other endpoints have arbitrary sharp sectors. Use the opposite
                # one here to check isolation even when the material turns differ.
                uq = triplet(e, 1-sector, s)
                vr = triplet(f, 1-sector, s)
                first = np.kron(np.kron(u, uq), np.eye(3))
                second = np.kron(np.kron(v, np.eye(3)), vr)
                residual = np.max(abs(commutator(first, second) - np.kron(isolated, np.eye(9))))
                if residual > 1e-12:
                    raise ArithmeticError("The two spectator rotations failed to cancel")
                cases.append({
                    "port": p, "sector": sector, "incident_edges": [e, f],
                    "edge_angles": [round(alpha, 12), round(beta, 12)],
                    "isolated_angle": round(angle, 12),
                    "conjugating_edge": (e, f)[which],
                    "sine_of_axis_separation": round(separation[which], 12),
                    "spectator_residual": round(float(residual), 14),
                })
        checks.append({"contrast": s, "cases": cases})
    return {
        "domain": "one twelve-port cell, individually selectable internal product services",
        "scope_of_numerics": "four specific positive contrasts, every port and both triplets",
        "analytic_upper_bound_on_any_single_native_angle": "pi*sqrt(3)/5 < pi/2",
        "sector_word_count": 2**12, "calculated_cases": checks,
    }


def replay(check, write):
    output = json.dumps(audit(), indent=1, allow_nan=False) + "\n"
    path = HERE / "algebra.json"
    if check and output != path.read_text():
        raise SystemExit("Isolated rotation checks differ from the saved finite matrices")
    if write:
        path.write_text(output)
    print("Both isolated axes reproduce on each triplet and each port at four contrasts.")
