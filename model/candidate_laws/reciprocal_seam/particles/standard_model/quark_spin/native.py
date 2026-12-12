"""Compare the original chart action, sharp cut and paired weak references."""

import functools
import json
import operator
from pathlib import Path

import numpy as np

from ....electric import repair_terms
from ....openwave.row_12.closed_components.measure import require

TOL = 1e-9


def strict_reference(exchange, matrices, vertices):
    path = Path(__file__).resolve().parent.parent / "quark_flavour/readings.json"
    records = json.loads(path.read_bytes())
    for key in ["wasm_sha256", "reader_sha256"]:
        require(records[key] == exchange[key], "different kinetic columns")
    require(
        records["level1_manifest_sha256"] == exchange["manifest_sha256"],
        "different sphere",
    )
    sources = {}
    for name, panel in exchange["panels"].items():
        q = records["preparations"][name]
        x, f = q["strict_seam"]
        y = q["twin_birth"]["first_tip_to_second"][-1]
        z, p = q["twin_birth"]["other_strict_seam"]
        require({x, y, z} == {r[2] for r in panel["regions"]}, "original three centres")
        require(
            {x, y, z, f, p}.isdisjoint(functools.reduce(operator.iadd, (r[:2] for r in panel["regions"]), [])),
            "tips",
        )
        require(
            q["twin_birth"]["first_tip_to_second"][0] == f
            and len({x, y, z, f, p}) == 5,
            "transfer",
        )
        sources[name] = [x, y, z, p]
    # Reconstruct the signed singlet on a fixed collar coin from the charged write.
    births = repair_terms(0, 6)
    require(len(births) == 4, "strict columns")
    for coin in (0, 1):
        by_label = {
            (t.left, t.right): float(t.amplitude) for t in births if t.collar[0] == coin
        }
        require(
            set(by_label) == {(4, 5), (5, 4)} and by_label[4, 5] == -by_label[5, 4],
            "connected weak orientation",
        )
    singlet = np.array([0, 1, -1, 0]) / np.sqrt(2)
    twin = np.kron(singlet, singlet)
    basis = np.kron(singlet.reshape((-1, 1)), np.eye(2))
    weak = matrices[:, 3:, 3:]
    for w in weak:
        pair = np.kron(w, w)
        whole = np.kron(pair, pair)
        core = np.kron(pair, w)
        require(np.max(abs(whole @ twin - twin)) < TOL, "co-turned reference")
        require(np.max(abs(core @ basis - basis @ w)) < TOL, "conditioned core")
    keep = np.flatnonzero(abs(weak[:, 0, 1]) < TOL)
    require(len(keep) == 4, "charge-preserving signed words")
    # The set of rotated charge analyzers spans the traceless Hermitian directions.
    z = np.diag([1, -1])
    orbit = weak @ z @ weak.conj().transpose(0, 2, 1)
    directions = np.stack(
        [orbit[:, 0, 1].real, -orbit[:, 0, 1].imag, orbit[:, 0, 0].real], axis=1
    )
    require(
        np.max(abs(directions.sum(axis=0))) < TOL
        and np.max(abs(directions.T @ directions - 40 * np.eye(3))) < TOL,
        "isotropic charge orbit",
    )
    require(np.max(abs(weak[1] + np.eye(2))) < TOL, "weak sign")
    # One original antisymmetric colour pair carries the conjugate, a three-vector
    # on the real proper maps. Use a Gram trace to compare all common lifts.
    colour = matrices[:, :3, :3]
    require(
        np.max(abs(colour.imag)) < TOL and np.max(abs(np.linalg.det(colour) - 1)) < TOL,
        "real proper rotations",
    )
    eps = np.zeros((3, 3, 3))
    for i in range(3):
        eps[i, (i + 1) % 3, (i + 2) % 3] = 1
        eps[i, (i + 2) % 3, (i + 1) % 3] = -1
    for u in colour:
        require(
            np.max(
                abs(
                    np.einsum("aij,ki,lj->akl", eps, u, u)
                    - np.einsum("bkl,ba->akl", eps, u)
                )
            )
            < TOL,
            "tip conjugate",
        )
        require(
            np.max(abs(np.einsum("abc,ia,jb,kc->ijk", eps, u, u, u) - eps)) < TOL,
            "singlet",
        )

    def mean_x(records):
        contrast = np.trace(records[vertices], axis1=1, axis2=2) / records.shape[-1]
        require(np.max(abs(contrast - contrast[0].real)) < TOL, "one conjugacy class")
        return round(float(contrast[0].real), 12)

    return {
        "source_order_two_pairs": sources,
        "all_signed_words": 120,
        "original_colour_pair_full_turn": 1,
        "original_colour_pair_72_x": mean_x(colour),
        "central_sign_by_original_cut": {"2": 1, "-1": -1},
        "sharp_cut_preserving_by_original_cut": {"2": 120, "-1": len(keep)},
        "twin_with_reference_common_full_turn": 1,
        "two_charge_core_full_turn": -1,
        "two_charge_core_72_x": mean_x(weak),
        "core_sharp_total_charge_preserving": len(keep),
        "charge_analyzer_frame_diagonal": [40, 40, 40],
    }
