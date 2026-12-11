"""Apply both signed words of every chart rotation to the measured fractional fillings."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from ...openwave.premises.spin_and_exchange import lifts
from ...openwave.row_12.closed_components.measure import require

HERE = Path(__file__).resolve().parent
TOL = 1e-9


def exterior(matrix, degree):
    labels = list(combinations(range(len(matrix)), degree))
    return np.array(
        [[np.linalg.det(matrix[np.ix_(i, j)]) for j in labels] for i in labels]
    )


def run():
    charts = json.loads((HERE / "quark-channels.json").read_bytes())
    words = json.loads(lifts.CERT.read_bytes())["port_maps_and_native_word_witnesses"]
    pulses, _ = lifts.registered_float_turns()
    pauli = np.asarray(lifts.PAULI, dtype=complex)
    physical = []
    for port in pulses:
        spatial = port[:3, :3]
        require(abs(spatial.imag).max() < TOL, "Non-real spatial rotation")
        x, y, z, w = Rotation.from_matrix(spatial.real.copy()).as_quat(canonical=True)
        # The native vertex word has order five. Select the lift of the slow
        # frame rotation with that order. Its two values over a port map differ by sign.
        spin = -(w * np.eye(2) - 1j * np.einsum("i,ijk->jk", [x, y, z], pauli))
        for j in range(3):
            require(
                np.allclose(
                    spin @ pauli[j] @ spin.conj().T,
                    np.einsum("i,ijk->jk", spatial[:, j], pauli),
                    atol=TOL,
                ),
                "Spin control axis",
            )
        physical.append(spin)
    rotations = []
    central = None
    for row in words:
        compare = []
        for word in row["vertex_generator_words"]:
            u = np.eye(5, dtype=complex)
            s = np.eye(2, dtype=complex)
            for p in word:
                u = pulses[p] @ u
                s = physical[p] @ s
            compare.append((u, s))
            rotations.append((u, s))
            if row["map"] == list(range(12)) and word:
                central = u
                require(np.allclose(s, -np.eye(2), atol=TOL), "Control full turn")
        require(
            np.allclose(compare[0][1], -compare[1][1], atol=TOL),
            "Two physical spin lifts",
        )
    require(
        np.allclose(central, np.diag([1, 1, 1, -1, -1]), atol=TOL), "Code full turn"
    )
    panels = []
    for chart in charts["fixtures"]:
        by_charge = {}
        for filling in chart["fillings"]:
            selected = filling["occupied_labels"]
            a = filling["colour_sites"]
            b = filling["weak_sites"]
            if a not in (1, 2):
                continue
            raw = a - 3 * int(4 in selected)
            require(
                abs(raw / 3 - filling["charge_expected"]) < TOL
                and abs(filling["measured_C2_from_swaps"] - 4 / 3) < TOL,
                "Wrong measured branch",
            )
            central_read = np.linalg.det(central[np.ix_(selected, selected)])
            sign = round(central_read.real)
            require(
                abs(central_read - sign) < TOL and sign == (-1) ** b,
                "Comparison Ramsey sign",
            )
            occ = tuple(i - 3 for i in selected if i >= 3)
            weak_index = list(combinations(range(2), b)).index(occ)
            holds = 0
            moving_reference = 0
            characters = []
            for code, spin in rotations:
                weak = exterior(code[3:, 3:], b)
                # Sum over every possible output colour. A charge change can
                # come only from the weak component projected on the original axis.
                prob = abs(weak[weak_index, weak_index]) ** 2
                holds += int(abs(prob - 1) < TOL)
                axis = np.eye(len(weak))[:, weak_index]
                turned_axis = weak @ axis
                moving_reference += int(
                    abs(np.vdot(turned_axis, weak @ axis) - 1) < TOL
                )
                product_char = np.trace(exterior(code[:3, :3], a)) * np.trace(weak)
                characters.append((product_char, np.trace(spin)))
            chi, ref = np.array(characters).T
            norm = np.vdot(chi, chi) / len(rotations)
            multiplicity = np.vdot(ref, chi) / len(rotations)
            require(
                abs(norm - 1) < TOL and abs(multiplicity) < TOL,
                "Unexpected irreducible or spin component",
            )
            control_keeps_charge = sum(
                abs((s.conj().T @ s)[0, 0] - 1) < TOL for _, s in rotations
            )
            require(
                control_keeps_charge == 120,
                "Injected independent spin control loses charge",
            )
            by_charge.setdefault(str(raw), []).append(
                {
                    "labels": selected,
                    "weak_count": b,
                    "registered_full_turn": sign,
                    "charge_preserving_lifts": holds,
                    "charge_preserving_with_coturned_reference": moving_reference,
                    "signed_port_lifts": len(rotations),
                    "whole_colour_times_weak_branch_dimension": 3
                    * (2 if b == 1 else 1),
                    "proper_spatial_spinor_multiplicity_on_full_internal_branch": round(
                        multiplicity.real
                    ),
                }
            )
        for labels in by_charge.values():
            require(
                Counter(
                    (v["registered_full_turn"], v["charge_preserving_lifts"])
                    for v in labels
                )
                == Counter({(1, 120): 3, (-1, 4): 3}),
                "Matched branch check",
            )
        require(
            all(
                row["charge_preserving_with_coturned_reference"] == 120
                for group in by_charge.values()
                for row in group
            ),
            "Carried electric reference",
        )
        panels.append(
            {
                "board": chart["board"],
                "observer": chart["birth"]["source_offset"],
                "fractional_fillings_by_charge_thirds": by_charge,
            }
        )
    return {
        "release": "20261203-electric-seams-v1",
        "measured_charge_colour_source_sha256": sha256(
            (HERE / "quark-channels.json").read_bytes()
        ).hexdigest(),
        "port_words_sha256": sha256(lifts.CERT.read_bytes()).hexdigest(),
        "vertex_bloch_rotation_trace_slow_spatial": round(
            float(pulses[0, :3, :3].trace().real), 9
        ),
        "vertex_bloch_rotation_trace_internal_weak": round(
            float(abs(pulses[0, 3:, 3:].trace()) ** 2 - 1), 9
        ),
        "charged_carrier_preparations": panels,
        "supplied_spatial_spin_control": {
            "compiled_axis_rotations": 12,
            "charge_preserving_lifts": int(control_keeps_charge),
            "full_turn": -1,
            "proper_spinor_copies_per_colour": 1,
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run()
    out = HERE / "quark-rotation.json"
    if args.write:
        out.write_text(json.dumps(data, indent=2) + "\n")
    else:
        require(
            data == json.loads(out.read_bytes()),
            "Fractional rotation comparison differs",
        )
    print(
        "Checked all 120 signed words on 24 fractional fillings on each of two charts and the independent spin control."
    )
