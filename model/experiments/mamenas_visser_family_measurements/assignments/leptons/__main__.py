"""Two-station weak-partner and transport test at the five seams of an Osika port."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.neutrinos.__main__ import (
    tag_basis,
)
from model.experiments.mamenas_visser_family_measurements.assignments.leptons.helicity import (
    PAULI,
    measure as measure_helicity,
)

HERE = Path(__file__).parent
EDGES = tuple(edge for edge in law.LABELLING if 0 in edge)
ARMS = ("native", "native_exchange", "lift", "lift_exchange", "lift_exchange_unmixed")
N = 2**18
ALPHA = 0.01
SEEDS = (571029, 571030)
# The reported intervals use at most 4096 conditional proportions across both readers.
CAP = 4096


def native_turn(edge, sector):
    sl = slice(3 * sector, 3 * sector + 3)
    k = law.seam_kraus(edge, np.sqrt(2))[sector][sl, sl]
    assert np.max(abs(k.imag)) < 1e-14
    return k.real


def compare_lift(rotation):
    axis_angle = Rotation.from_matrix(rotation).as_rotvec()
    angle = np.linalg.norm(axis_angle)
    axis = axis_angle / angle
    turn = np.eye(3, dtype=complex)
    turn[:2, :2] = np.cos(angle / 2) * np.eye(2) - 1j * np.sin(angle / 2) * np.einsum(
        "i,ijk->jk", axis, PAULI
    )
    return turn


def sector_at_cut(edge, sector, exchange):
    # The original two-station service has product Kraus operators. Evaluate both
    # marginals and let the location reader find its sharp sector after optional exchange.
    delivered = []
    for label in (sector, 1 - sector):
        v = np.eye(6)[3 * label]
        delivered.append(law.channel(law.seam_kraus(edge, np.sqrt(2)), np.outer(v, v)))
    if exchange:
        delivered.reverse()
    probabilities = [law.probability(r, law.SECTORS[sector]) for r in delivered]
    if not np.allclose(sorted(probabilities), [0, 1], atol=2e-14):
        raise ArithmeticError("The source sector does not identify a unique station")
    return int(np.argmax(probabilities))


def obstruction(turns):
    basis = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        v = np.outer(np.eye(3)[i], np.eye(3)[j]) / np.sqrt(2)
        basis.extend((v + v.T, 1j * (v - v.T)))
    basis.extend((np.diag([1, -1, 0]) / np.sqrt(2), np.diag([1, 1, -2]) / np.sqrt(6)))
    B = np.array(basis)
    action = sum(
        np.einsum("aij,bij->ab", B.conj(), u @ B @ u.conj().T).real for u in turns
    ) / len(turns)
    highest = np.linalg.eigvalsh((action + action.T) / 2)[-1]
    return max(0.0, float((2 / 3) * (1 - highest)))


def current_pointer(turn, sector):
    # An explicit reference coupling for the supplied lift. Total charge mod 5
    # is conserved. A single appointment needs only signed pointer values -1,0,1.
    charges = np.array([0, -1, -1]) * (1 - 2 * sector)
    dilation = np.zeros((15, 15), dtype=complex)
    for final, initial in np.ndindex(3, 3):
        shift = charges[initial] - charges[final]
        sl_in = slice(5 * initial, 5 * initial + 5)
        sl_out = slice(5 * final, 5 * final + 5)
        dilation[sl_out, sl_in] = turn[final, initial] * np.roll(
            np.eye(5), shift, axis=0
        )
    return dilation


def joint_probabilities(turn, sector, slot, label, family, *, pointer):
    # Nine possible terminal labels and three reference-pointer outcomes.
    # The extra family stock and all its analyzers are supplied in every arm.
    frames = (np.eye(3), family, family)
    if pointer:
        raw = current_pointer(turn, sector)[:, 5 * slot].reshape(3, 5)
        ref = abs(raw[:, [-1, 0, 1]]) ** 2
    else:
        ref = np.zeros((3, 3))
        ref[:, 1] = abs(turn[:, slot]) ** 2
    probabilities = np.zeros((3, 3, 3))
    for final, frame in enumerate(frames):
        family_prob = abs(frame.conj().T @ frames[slot][:, label]) ** 2
        probabilities[final] = np.outer(family_prob, ref[final])
    if abs(probabilities.sum() - 1) > 2e-14:
        raise ArithmeticError("Terminal, pointer and family outcomes fail completeness")
    return probabilities / probabilities.sum()


def measured_interval(successes, total):
    # Hoeffding conditional on nonzero sample size. Multinomial thinning makes the
    # labelled outcomes binomial given the number retained in the specified pool.
    if total == 0:
        raise ArithmeticError("The reader has no eligible records")
    point = successes / total
    radius = np.sqrt(np.log(2 * CAP / ALPHA) / (2 * total))
    return [point, max(0.0, point - radius), min(1.0, point + radius)]


def collect(rng):
    rows = []
    for sector in (0, 1):
        frame = tag_basis() if sector == 0 else tag_basis().conj()
        for edge in EDGES:
            rotation = native_turn(edge, sector)
            for arm in ARMS:
                lifted = arm.startswith("lift")
                exchange = "exchange" in arm
                turn = compare_lift(rotation) if lifted else rotation
                family = np.eye(3) if arm.endswith("unmixed") else frame
                cut = sector_at_cut(edge, sector, exchange)
                for slot, label in np.ndindex(3, 3):
                    # Pure opposite-sector calibration stocks give AA=BB=+, AB- with
                    # probability 1/2, independent of both input labels.
                    active = int(rng.binomial(N, 0.5))
                    probs = joint_probabilities(
                        turn, sector, slot, label, family, pointer=lifted
                    )
                    counts = rng.multinomial(active, probs.ravel()).reshape(3, 3, 3)
                    rows.append(
                        {
                            "sector": sector,
                            "receiver_port": int(edge[1]),
                            "arm": arm,
                            "launch_slot_family": [slot, label],
                            "active_ab_minus": active,
                            "idle_ab_plus_stayed_at_source": N - active,
                            "active_detector_station": cut * int(edge[1]),
                            "active_counts_outslot_family_pointer": counts.tolist(),
                        }
                    )
    return rows


def read(rows):
    output = {}
    for sector in (0, 1):
        for arm in ARMS:
            selected = [r for r in rows if r["sector"] == sector and r["arm"] == arm]
            total = arrived = singlet_trials = escaped = unmatched = 0
            pointer_counts = np.zeros(3, dtype=int)
            family_counts = np.zeros((3, 3), dtype=int)
            by_pair = np.zeros((3, 3), dtype=int)
            geometry_trials = {}
            for row in selected:
                counts = np.asarray(row["active_counts_outslot_family_pointer"])
                slot, label = row["launch_slot_family"]
                active = row["active_ab_minus"]
                if counts.sum() != active:
                    raise ArithmeticError("Unreported detector outcomes")
                total += active
                if row["active_detector_station"] != 0:
                    arrived += active
                final_counts = counts.sum(axis=(1, 2))
                by_pair[slot] += final_counts
                if slot == 0:
                    b = row["receiver_port"]
                    geometry_trials[b] = geometry_trials.get(b, 0) + active
                if slot == 2:
                    singlet_trials += active
                    escaped += sum(final_counts[:2])
                if slot < 2 and row["active_detector_station"] != 0:
                    conversions = counts[1 - slot]
                    pointer_counts += conversions.sum(axis=0)
                    charged_unit = (1 - 2 * sector) * (1 if slot == 0 else -1)
                    unmatched += int(
                        conversions.sum() - conversions[:, 1 + charged_unit].sum()
                    )
                    if slot == 0:
                        family_counts[label] += conversions.sum(axis=1)
            family_bounds = (
                [
                    [measured_interval(int(n), int(row.sum())) for n in row]
                    for row in family_counts
                ]
                if family_counts.sum()
                else []
            )
            output[f"{sector}_{arm}"] = {
                "active_source_detected_at_far": measured_interval(arrived, total),
                "singlet_leakage": measured_interval(escaped, singlet_trials),
                "slot_transition_counts": by_pair.tolist(),
                "charged_to_neutral_fraction": measured_interval(
                    int(by_pair[1, 0]), int(by_pair[1].sum())
                ),
                "neutral_to_charged_fraction": measured_interval(
                    int(by_pair[0, 1]), int(by_pair[0].sum())
                ),
                "far_converted_neutral_family_to_charged_intervals": family_bounds,
                "far_pointer_counts_minus_zero_plus_on_conversions": pointer_counts.tolist(),
                "far_wrong_pointer_given_conversion": measured_interval(
                    unmatched, int(pointer_counts.sum())
                )
                if pointer_counts.sum()
                else None,
            }
            if arm.startswith("lift"):
                axes = [
                    Rotation.from_matrix(native_turn(e, sector)).as_rotvec()
                    for e in EDGES
                ]
                angle = np.linalg.norm(axes[0])
                geometry = sum(
                    geometry_trials[e[1]] * (1 - (vec[2] / angle) ** 2)
                    for e, vec in zip(EDGES, axes, strict=True)
                ) / sum(geometry_trials.values())
                rates = output[f"{sector}_{arm}"]["neutral_to_charged_fraction"]
                output[f"{sector}_{arm}"][
                    "rotation_strength_in_enrolled_angle_units"
                ] = [
                    2 * np.arcsin(np.sqrt(min(1, prob / geometry))) / angle
                    for prob in rates
                ]
    return output


def run():
    exact = {}
    for s in (0, 1):
        turns = [native_turn(e, s) for e in EDGES]
        rotations = [Rotation.from_matrix(r).as_rotvec() for r in turns]
        axes = np.array([r / np.linalg.norm(r) for r in rotations])
        exact[str(s)] = {
            "turn_angle": np.linalg.norm(rotations[0]),
            "largest_absolute_dot_distinct_axes": max(
                abs(axes[i] @ axes[j]) for i in range(5) for j in range(i)
            ),
            "native_all_singlet_planes_mean_leakage_lower_bound": obstruction(turns),
            "lift_bound": obstruction([compare_lift(r) for r in turns]),
            "native_nominated_singlet_exact_mean_leakage": np.mean(
                [1 - abs(r[2, 2]) ** 2 for r in turns]
            ),
        }
    labs = []
    for seed in SEEDS:
        rows = collect(np.random.default_rng(seed))
        spin_rng = np.random.default_rng(np.random.SeedSequence([seed, 1]))
        spin = measure_helicity(
            spin_rng, EDGES, native_turn, compare_lift, N, measured_interval
        )
        labs.append({"seed": seed, "reads": read(rows), "raw": rows, "spin": spin})
    return {
        "schema": "oph.mv.lepton_weak_assignment.v1",
        "starts_per_condition": N,
        "controlled_booking": "one pure opposite-sector SWAP: AA and BB plus, AB-minus activates sqrt(2), idle retained",
        "source_port": 0,
        "edges": EDGES,
        "arms": ARMS,
        "axis_audit": exact,
        "confidence": 1 - ALPHA,
        "max_primary_bounds": CAP,
        "primary_bounds": 2 * (2 * (5 * 4 + 3 * (9 + 1)) + 2 * 4 * 2),
        "detector_axes": [
            "terminal slot upper/lower/singlet",
            "anonymous family 0/1/2",
            "reference -/0/+",
        ],
        "scope": "native Q=0, family reference is a spectator; optional supplied doublet and current pointer, one supplied site exchange",
        "labs": labs,
    }


def compact(obj):
    if isinstance(obj, (float, np.floating)):
        return round(float(obj), 12)
    if isinstance(obj, dict):
        return {k: compact(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [compact(v) for v in obj]
    return obj


def main():
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true")
    g.add_argument("--write", action="store_true")
    args = p.parse_args()
    target = HERE / "results.json"
    encoded = json.dumps(compact(run()), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        target.write_text(encoded)
    elif target.read_text() != encoded:
        raise SystemExit("Lepton assignment record differs")
    else:
        print("Lepton weak-partner records reproduced.")


if __name__ == "__main__":
    main()
