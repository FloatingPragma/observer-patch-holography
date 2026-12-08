"""The released mixed-axis comparison on a pair returned over its forming link."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.current_epoch import PAULI, oriented_cell_frames
from ....coupled.native import HERE as COUPLED, TABLE_HASH
from ....coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES, SPIN_SHAPE
from ....electric import CHARGE_THIRDS, DOUBLE, VACANT, repair_terms, swap_term
from .router import dressed_sector


RECEIPT = Path(__file__).with_name("native-readout.json")
CHART = 26
MANIFESTS = {
    "level3": "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135",
    "level8": "9d07963031855c80293882694d086fb310fa34ceefcdcb1ca84f551935cf57ce",
}
HELD_PAIR_CHART = (1238629, 1238650, 1238651, 1238649)


def weak_rotation():
    """Compile the raw chart's minimal signed word in the exact weak frame."""
    chart_file = COUPLED / "gauge" / "atomic-rechart.json"
    charts = json.loads(chart_file.read_bytes())["port_maps_and_native_word_witnesses"]
    word = min(charts[CHART // 2]["vertex_generator_words"], key=lambda w: (len(w), w))
    _, frame = oriented_cell_frames()
    root = sp.sqrt(5)
    rotation = sp.eye(3)
    for port in word:
        axis = frame[:, port]
        x, y, z = axis
        cross = sp.Matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        # The signed turn and its opposite in chart_operators rotate the Bloch
        # vector by 4π/5. In this unnormalised conjugate frame sin(4π/5)/|axis|=1/2.
        turn = -(1 + root) * sp.eye(3) / 4 + (3 + root) * axis * axis.T / 4 + cross / 2
        rotation = (turn * rotation).applyfunc(sp.expand)
    if rotation.T * sp.eye(3)[:, 2] != sp.eye(3)[:, 0]:
        raise ValueError("The registered raw chart no longer pulls Z back to X")
    return word, rotation


def terminal_effects(left, right, same_link=True):
    """Pull Z on the active stock and X on its held partner back to the birth.

    For fixed outgoing active sign the trace tests whether the incoming
    alternatives leave the same field. An identical chart on different
    forming and return links leaves a distinguishable incoming-charge record.
    """
    alternatives = sorted({(t.left, t.right, t.flux) for t in repair_terms(left, right)})
    if len(alternatives) != 2:
        raise ValueError("Expected two weak alternatives at the registered strict write")
    swap = sp.zeros(2)
    for j, label in enumerate(alternatives):
        moved = swap_term(*label)
        swap[alternatives.index((moved.left, moved.right, moved.flux)), j] = moved.amplitude
    outcomes = {}
    for active in (1, -1):
        active_read = (sp.eye(2) + active * PAULI[0]) / 2  # raw Z after chart 26
        final_charge = CHARGE_THIRDS[4 if active == 1 else 5]
        field_words = []
        for incoming, _, forming_flux in alternatives:
            transfer = final_charge - CHARGE_THIRDS[incoming]
            field_words.append((forming_flux + transfer,) if same_link else (forming_flux, transfer))
        for held in (1, -1):
            held_read = (sp.eye(2) + held * PAULI[0]) / 2
            effect = sp.zeros(2)
            for i, (a, b, _) in enumerate(alternatives):
                for j, (c, d, _) in enumerate(alternatives):
                    if field_words[i] == field_words[j]:
                        effect[i, j] = active_read[a - 4, c - 4] * held_read[b - 4, d - 4]
            target = (sp.eye(2) + active * held * swap) / 4 if same_link else sp.eye(2) / 4
            if effect != target:
                raise ValueError("An individual terminal sign-pair effect differs from its prediction")
            outcomes[active, held] = effect
    if sum(outcomes.values(), sp.zeros(2)) != sp.eye(2):
        raise ValueError("An outcome is missing")
    return outcomes


def spin_table():
    raw = gzip.decompress((COUPLED / "tables.bin.gz").read_bytes())
    if hashlib.sha256(raw).hexdigest() != TABLE_HASH:
        raise ValueError("Detector table digest differs from the production release")
    return np.frombuffer(raw, "<f8", offset=NUMERIC_OFFSET + 8 * PROBABILITIES).reshape(SPIN_SHAPE)


def cross_reader_records():
    """Joint first and second readings on a sharp A opening of this four-owner chart."""
    words, (ca, ab, bd), _ = dressed_sector(VACANT, DOUBLE)
    basis = sp.eye(4)
    routed = basis
    for s, z in ((ca, sp.I), (bd, sp.I), (ab, -1), (bd, -sp.I),
                 (ca, -sp.I), (ca, -1), (ab, -1), (ca, -1)):
        routed = (((basis+s) + z*(basis-s)) * routed / 2).applyfunc(sp.expand)
    # Match each terminal index to its actual stock-and-flux word. The terminal
    # reader sorts by active stock; the four-site router sorts by charge location.
    alternatives = sorted({(t.left, t.right, t.flux) for t in repair_terms(VACANT, DOUBLE)})
    columns = [words.index(((4, a, b, 4), (0, flux, 0))) for a, b, flux in alternatives]
    pair = basis[:, columns]
    effects = [pair * e * pair.H for e in terminal_effects(VACANT, DOUBLE).values()]
    outside = basis - pair * pair.H
    effects.append(outside)
    if sum(effects, sp.zeros(4)) != basis:
        raise ValueError("Follow-up terminal settings do not count the entire return")
    flip_a = sp.diag(1, -1, 1, 1)
    charge_at_a = basis[:, 1]
    result = {}
    for mode, groups in (("coarse_link_only", ((0, 1), (2, 3))),
                         ("fine_charge_location", ((0,), (1,), (2,), (3,)))):
        rows = []
        totals = dict.fromkeys(("quiet", "phase_reversal_at_A", "unread_A_charge"), sp.S.Zero)
        for sites in groups:
            pointer = sp.diag(*(int(i in sites) for i in range(4)))
            returned = routed.H * pointer * routed * charge_at_a
            rho = (returned * returned.H).applyfunc(sp.expand)
            changed = flip_a * rho * flip_a
            first = sp.trace(rho)
            parity = "even" if sites[0] < 2 else "odd"
            row = {"first_parity": parity, "first_middle_flux_at_A_thirds": int(words[sites[0]][1][1]),
                   "first_probability": str(first), "later_joint_probabilities": {}}
            if mode == "fine_charge_location":
                row["first_charge_owner"] = HELD_PAIR_CHART[sites[0]]
            for action, state in (("quiet", rho), ("phase_reversal_at_A", changed),
                                  ("unread_A_charge", (rho + changed) / 2)):
                values = [sp.trace(effect * state) for effect in effects]
                if sum(values) != first:
                    raise ValueError("Missing later outcome for this first reading")
                # A model that measures the endpoints separately retains this
                # fraction outside the source sector even if its bit repeated.
                if values[-1] != (0 if mode == "coarse_link_only" else first/2):
                    raise ValueError("Outside-pair control lost its diagnostic power")
                accepted = first - values[-1]
                opposite = values[1] + values[2]
                expected = {"quiet": int(parity == "odd"), "phase_reversal_at_A": int(parity == "even"),
                            "unread_A_charge": sp.S.Half}
                if opposite != accepted * expected[action]:
                    raise ValueError("Later independently compiled sign correlation is wrong")
                row["later_joint_probabilities"][action] = list(map(str, values))
                totals[action] += sum(values)
            rows.append(row)
        if any(total != 1 for total in totals.values()):
            raise ValueError("First-read ensemble does not close")
        result[mode] = rows
    return {"site_order_CABD": list(HELD_PAIR_CHART), "opening": "A vacancy, B double before birth; charge at A heralded after birth",
            "second_outcomes_in_order": ["++", "+-", "-+", "--", "outside_original_pair"],
            "second_scope": "Rebook raw chart 26 with idle trial and Z/X on the returned pair; independently compiled terminal effects. Probabilities include both first and second readings, unconditioned on return.",
            "rows": result}


def run():
    word, rotation = weak_rotation()
    for preparation in ((DOUBLE, VACANT), (VACANT, DOUBLE)):
        effects = terminal_effects(*preparation)
        opposite = effects[1, -1] + effects[-1, 1]
        alternatives = sorted({(t.left, t.right, t.flux) for t in repair_terms(*preparation)})
        by_collar = {}
        for term in repair_terms(*preparation):
            amplitudes = by_collar.setdefault(term.collar, sp.zeros(2, 1))
            amplitudes[alternatives.index((term.left, term.right, term.flux))] += term.amplitude
        intact = sum((v * v.H for v in by_collar.values()), sp.zeros(2))
        sign_reverse = sp.diag(1, -1)
        reversed_birth = sign_reverse * intact * sign_reverse
        unread_copy = sp.diag(*intact.diagonal())
        controls = tuple(sp.trace(opposite * rho) for rho in (intact, reversed_birth, unread_copy))
        if controls != (1, 0, sp.Rational(1, 2)):
            raise ValueError("The source amplitudes do not give the three predicted controls")
        terminal_effects(*preparation, same_link=False)
    calibration = float(spin_table()[CHART, 0, 2, 0, 0])
    if abs(calibration + 1) > 1e-12:
        raise ValueError("The deposited raw terminal correlation differs from the analytic result")
    return {
        "chart": CHART, "word": word, "trial": "idle (0)", "arm": "raw",
        "active_axis": "Z", "held_axis": "X",
        "weak_bloch_rotation": [[int(value) for value in row] for row in rotation.tolist()],
        "born_effect_for_signs_s_t": "(I + s*t*S)/4 on the two birth alternatives",
        "distinct_links_effect_for_each_sign_pair": "I/4",
        "opposite_probability_intact_reversed_unread_branch_copy": list(map(str, controls)),
        "exact_intact_correlation": -1, "release_table_sha256": TABLE_HASH,
        "release_table_intact_correlation": calibration,
        "release_table_equal_probability_intact": (1 + calibration) / 2,
        "equal_ballots_out_of_2_to_53_on_intact": math.ceil((1 + calibration) * 2**52),
        "conditional_router_then_terminal_forecast": cross_reader_records(),
    }


def local_witness(arrays, center):
    rows = arrays["rows.u8"]
    graph = arrays["neighbors.u32"]
    reverse = arrays["reverse.u8"]
    ports = arrays["ports.u8"]
    electric = arrays["electric.i8"]
    b = int(graph[center, rows[center, 3]])

    def outer_neighbor(owner):
        eligible = []
        for slot, neighbor in enumerate(graph[owner]):
            neighbor = int(neighbor)
            back = int(reverse[owner, slot])
            if (rows[neighbor, 2] == 1 and rows[owner, 7] & (1 << slot)
                    and rows[neighbor, 7] & (1 << back)):
                eligible.append(neighbor)
        return min(eligible)

    chain = (outer_neighbor(center), center, b, outer_neighbor(b))
    if len(set(chain)) != 4:
        raise ValueError("The two source and two reference owners must be distinct")
    for i, site in enumerate(chain):
        expected = {other for j, other in enumerate(chain) if abs(j-i) == 1}
        if set(graph[site]) & set(chain) != expected:
            raise ValueError("This preparation requires a path without an extra internal link")
    edges = []
    for left, right in zip(chain, chain[1:]):
        sl = list(graph[left]).index(right)
        sr = int(reverse[left, sl])
        if int(graph[right, sr]) != left or int(reverse[right, sr]) != sl:
            raise ValueError("Nonreciprocal path slots")
        ends = ((left, sl), (right, sr))
        receipts = [int(rows[i, 4+s]) for i, s in ends]
        depths = [int.from_bytes(rows[i, 8+2*s:10+2*s], "little") for i, s in ends]
        fluxes = [int(electric[i, s]) for i, s in ends]
        if (any(not (rows[i, 7] & (1 << s)) for i, s in ends) or depths[0] != depths[1]
                or not 0 < depths[0] < 65535 or fluxes[0] != -fluxes[1]):
            raise ValueError("Unenrolled or inconsistent two-ended path receipt")
        edges.append({"endpoints": [left, right], "slots": [sl, sr],
                      "native_ports": [int(ports[i, s]) for i, s in ends],
                      "primary_receipt_bytes": receipts, "booking_depth": depths[0],
                      "separate_sharp_outward_changes_thirds": fluxes})
    if edges[1]["primary_receipt_bytes"] != [24, 18] or rows[center, 22:25].tolist() != [1, rows[center, 3], 26]:
        raise ValueError("The matched reader needs the original vacancy/double and granted return")
    spectators = (chain[0], chain[3])
    both_up = all(rows[i, 0] == 1 and electric[i, 5] == 0 for i in spectators)
    if (center == HELD_PAIR_CHART[1]) and (chain != HELD_PAIR_CHART or not both_up):
        raise ValueError("The matched simulator forecast lacks its named, heraldable chart")
    return {"owners_CABD": list(chain), "matched_replay_parks_exterior_contacts": True,
            "native_initial_and_settled_loads": [[int(rows[i, 0]), int(rows[i, 1])] for i in chain],
            "separate_sharp_initial_and_settled_charge_thirds":
                [[int(electric[i, 5]), int(electric[i, 6])] for i in chain],
            "two_neutral_single_spectator_heralds_in_sharp_cohort": bool(both_up),
            "edges": edges}


def verify_archive(archive):
    """Read only two complete small archives, pinning inputs before using shot values."""
    result = {}
    table = spin_table()
    for level, digest in MANIFESTS.items():
        base = archive / level
        manifest_bytes = (base / "manifest.json").read_bytes()
        if hashlib.sha256(manifest_bytes).hexdigest() != digest:
            raise ValueError(f"Unexpected {level} run manifest")
        manifest = json.loads(manifest_bytes)
        if manifest["run"] != level or manifest["release"] != "20261203-electric-seams-v1":
            raise ValueError("Wrong release or preparation")
        arrays = {}
        files = [("rows.u8", "u1", 48), ("neighbors.u32", "<u4", 3)]
        if level == "level8":
            files.extend([("reverse.u8", "u1", 3), ("ports.u8", "u1", 3), ("electric.i8", "i1", 8)])
        for name, dtype, width in files:
            blob = (base / "material" / name).read_bytes()
            expected = manifest["files"][f"{level}/material/{name}"]
            if hashlib.sha256(blob).hexdigest() != expected["sha256"] or len(blob) != expected["bytes"]:
                raise ValueError(f"Unexpected {level} {name}")
            arrays[name] = np.frombuffer(blob, dtype).reshape(-1, width)
        rows = arrays["rows.u8"]
        same = (rows[:, 22] == 1) & (rows[:, 2] == 2) & (rows[:, 3] == rows[:, 23])
        observed = np.flatnonzero(same & (rows[:, 34] % 4 == 2) & (rows[:, 34] // 4 < 2))
        settings = rows[observed]
        correlations = table[settings[:, 24], settings[:, 29], 2, settings[:, 34] // 4, 0]
        maximum = float(np.max(np.abs(correlations)))
        strongest = observed[np.abs(correlations) == maximum]
        report = {"manifest_sha256": digest, "same_link_granted": int(same.sum()),
                  "raw_Z_held_X_or_Y": len(observed),
                  "greatest_absolute_raw_phase_contrast": round(maximum, 12),
                  "strongest_archived_reads": []}
        for owner in strongest:
            row = rows[owner]
            partner = int(arrays["neighbors.u32"][owner, row[3]])
            report["strongest_archived_reads"].append({
                "owner": int(owner), "partner": partner, "chart": int(row[24]),
                "trial": int(row[29]), "held_axis": "XY"[row[34] // 4],
                "raw_sign_bits": [int(row[35] & 1), int(row[35] >> 1)],
                "expected_intact_raw_correlation": round(float(table[row[24], row[29], 2, row[34] // 4, 0]), 12),
            })
        report["eligible_chart26_rebookings"] = []
        for owner in np.flatnonzero(same & (rows[:, 24] == CHART)):
            row = rows[owner]
            partner = int(arrays["neighbors.u32"][owner, row[3]])
            report["eligible_chart26_rebookings"].append({
                "owner": int(owner), "partner": partner, "original_trial": int(row[29]),
                "original_axes": ["XYZ"[row[34] % 4], "XYZ"[row[34] // 4]],
                "original_raw_sign_bits": [int(row[35] & 1), int(row[35] >> 1)],
                "local_four_owner_chart": local_witness(arrays, int(owner)),
            })
        result[level] = report
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="release observations directory")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = {"exact_and_table": run()}
    if args.archive:
        result["original_archive"] = verify_archive(args.archive)
    if args.verify:
        stored = json.loads(RECEIPT.read_bytes())
        if any(stored[key] != value for key, value in result.items()):
            raise SystemExit("Native readout differs from the shipped comparison")
    print(json.dumps(result, indent=2))
