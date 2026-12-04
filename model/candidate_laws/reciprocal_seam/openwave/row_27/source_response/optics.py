"""Compare sign-reversed electric tours at four reciprocal seam receivers."""

import argparse
from copy import deepcopy
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from sympy import Matrix, eye, zeros

from ....electric import swap_term
from ...receipts import matches
from ...row_04.phase_domain import HERE as CAMERA_DIR
from ...row_26.neutral_field_source.experiment import balanced_source, HUB
from ...row_29.finite_pulse import STEP, edge, sides
from ...row_29.layer2_receiver.native_line import choose_layout, MANIFEST, RELEASE, RUN, require
from ...row_29.spatial_carrier import DONOR, HOME, prepare_wave, source


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "optics.json"
PRIOR = HERE.parents[1] / "row_26" / "neutral_field_source" / "receipt.json"
LAST = 24
MIDDLE_LEFT, MIDDLE_RIGHT, FAR = 1, 2, 3


def acquire(field, heads, *, pause=False, seams_first=False):
    """Each enrolled pair compares both endpoints before its next booked update."""
    field = deepcopy(field)
    rows = []
    for appointment in range(LAST + 1):
        readings = tuple(Q(field.read(a, b)) for a, b in heads)
        require(all(field.read(b, a) == -e for (a, b), e in zip(heads, readings, strict=True)),
                "The two endpoint reports disagree")
        rows.append(readings)
        if appointment < LAST:
            step = 0 if pause and appointment == 0 else STEP
            if seams_first:
                # The inverse at -h performs the same two positive kicks in reverse order.
                field.step(-step, inverse=True)
            else:
                field.step(step)
    return rows


def contrasts(sham, positive, negative):
    """Reduce three separately prepared runs before applying an arrival rule."""
    signed, one_sided, even, odd = [], [], [], []
    for blank, plus, minus in zip(sham, positive, negative, strict=True):
        rows = [[], [], [], []]
        for b, p, m in zip(blank, plus, minus, strict=True):
            u0, up, um = (e**2 / 2 for e in (b, p, m))
            s = (p - m) / 2
            balanced = (up + um) / 2 - u0
            interference = (up - um) / 2
            require(p - b == b - m == s and balanced == s**2 / 2
                    and interference == b*s, "Sign-reversed readouts violate polarization")
            for row, value in zip(rows, (s, up - u0, balanced, interference), strict=True):
                row.append(value)
        for table, row in zip((signed, one_sided, even, odd), rows, strict=True):
            table.append(tuple(row))
    return signed, one_sided, even, odd


def first_positive(rows, head, threshold=0):
    return next((t for t, row in enumerate(rows) if row[head] > threshold), None)


def disturbed_stocks(field, matter, booking, sign):
    """Execute the overlapping material tour and retain the actual changed stock reports."""
    field, stocks = deepcopy(field), matter.copy()
    approach, ring = booking
    ring = ring if sign > 0 else (ring[0], *reversed(ring[1:]))
    tour = [*approach, *ring[1:], ring[0], *reversed(approach[:-1])]
    for a, b in zip(tour, tour[1:]):
        term = swap_term(stocks[a], stocks[b], field.read(a, b))
        field.apply_term(a, b, term)
        stocks[a], stocks[b] = term.left, term.right
    changes = [[a, matter[a], stocks[a]] for a in sorted(matter) if matter[a] != stocks[a]]
    require(changes, "The overlapping tour restored its material after all")
    return changes


def far_recurrence(chart, keys, calibration, records):
    """Recover a minimal scalar recurrence and compare its independent geometric prediction."""
    order = 2 * len(keys)
    far = [row[FAR] for row in calibration]
    h = Matrix([[far[i + j] for j in range(order)] for i in range(order)])
    require(h.det() != 0, "The far receiver cannot distinguish six transfer coordinates")
    coeff = list(h.inv() * Matrix(far[order : 2*order]))

    # For launched tours E=Cq relative to the sham. Each face gives one signed
    # column of C. The native free booking maps b' = b - h C^T C q, q' = q + h b'.
    columns = [{edge(a, b): 1 if a < b else -1 for a, b in sides(chart.faces[k])}
               for k in keys]
    support = sorted(set().union(*columns))
    incidence = Matrix([[col.get(e, 0) for col in columns] for e in support])
    gram = incidence.T * incidence
    identity = eye(len(keys))
    kick = identity.row_join(zeros(len(keys))).col_join((-STEP * gram).row_join(identity))
    drift = identity.row_join(STEP * identity).col_join(zeros(len(keys)).row_join(identity))
    geometric = (drift * kick).charpoly().all_coeffs()
    require([1, *[-c for c in reversed(coeff)]] == geometric,
            "The local receiver recurrence disagrees with the booked face geometry")
    checks = 0
    for trace in records:
        for head in range(len(trace[0])):
            # Seed each channel only with its first six readings, then forecast recursively.
            history = [row[head] for row in trace[:order]]
            for row in trace[order:]:
                prediction = sum(c*x for c, x in zip(coeff, history[-order:], strict=True))
                require(prediction == row[head], "Held receiver forecast differs")
                history.append(prediction)
                checks += 1
    return {
        "calibration": "ordinary, left positive tour, far seam, appointments 0 through 11",
        "incidence_gram": [list(map(int, row)) for row in gram.tolist()],
        "hankel_determinant": str(h.det()),
        "next_sample_coefficients_oldest_first": list(map(str, coeff)),
        "held_far_appointments_12_through_24": list(map(str, far[2*order:])),
        "recursive_sample_comparisons_including_training_window": checks,
    }


def experiment():
    chart, keys, inner, rims, wiring = choose_layout(HERE.parents[2] / "runs")
    camera_bytes = (CAMERA_DIR / "phase-aperture.json").read_bytes()
    camera = json.loads(camera_bytes)
    birth, = [g for g in camera["gateways"] if g[:2] == [HOME, DONOR]]
    require(birth[2:] == [49, 24, 18, -3], "The emitter differs from the enrolled birth")
    old_bytes = PRIOR.read_bytes()
    old = json.loads(old_bytes)
    require((old["manifest_sha256"], old["wiring_sha256"]) == (MANIFEST, wiring),
            "The source receipt names different wiring")
    heads = ((HOME, DONOR), *inner[:2], rims[1])
    require(list(map(list, heads)) == old["observed_seams"], "The detector addresses changed")
    parked, stocks, routes, refs = source(chart)
    leaves = old["source_leaves"]
    require(old["source_hub"] == HUB and
            set(leaves) == {b if a == HUB else a for a, b in chart.edges if HUB in (a, b)},
            "The weighed source no longer has the registered three ports")
    ports = {HUB: dict(enumerate(leaves))}
    loaded, material = balanced_source(parked, stocks, [HUB], ports.__getitem__)
    backgrounds = {"ordinary": (parked, stocks), "neutral_star": (loaded, material)}
    for side, key in (("left", keys[0]), ("right", keys[2])):
        for sign, phase in ((1, "plus"), (-1, "minus")):
            seeded = prepare_wave(chart, parked, stocks, routes, {key: sign})
            backgrounds[f"{side}_{phase}"] = (seeded, stocks)

    signed_traces, summary, references = [], {}, {}
    for name, (field, matter) in backgrounds.items():
        sham = acquire(field, heads)
        for side, key in (("left", keys[0]), ("right", keys[2])):
            arms, rejected = [], {}
            for sign in (1, -1):
                if name == "neutral_star" and side == "right":
                    rejected[str(sign)] = disturbed_stocks(field, matter, routes[key], sign)
                else:
                    launch = prepare_wave(chart, field, matter, routes, {key: sign})
                    arms.append(acquire(launch, heads))
            if rejected:
                summary[f"{name}/{side}"] = {
                    "unrestored_owner_stock_before_after_by_sign": rejected,
                    "source_owners_on_rim": sorted(set(chart.faces[key]) & {HUB, *leaves}),
                }
                continue
            plus, minus = arms
            signed, raw, even, odd = contrasts(sham, plus, minus)
            signed_traces.append(signed)
            if name == "ordinary":
                references[side] = signed
            require(signed == references[side], "A source changed the signed propagation")
            central = slice(MIDDLE_LEFT, MIDDLE_RIGHT + 1)
            summary[f"{name}/{side}"] = {
                "first_positive_right_head_raw": first_positive(raw, MIDDLE_RIGHT),
                "first_positive_right_head_even": first_positive(even, MIDDLE_RIGHT),
                "appointment_1_central_raw": list(map(str, raw[1][central])),
                "appointment_1_central_even": list(map(str, even[1][central])),
                "appointment_1_central_odd": list(map(str, odd[1][central])),
            }
            if name == "ordinary" and side == "left":
                prior_tag = old["full_tag_records_both_preparations"]
                require([list(map(str, row)) for row in signed[:len(prior_tag)]]
                        == [row[:4] for row in prior_tag], "Reference tag differs from the prior experiment")
                ordinary = sham
            if name == "right_plus" and side == "left":
                prior_source = old["freely_released_crossing_control"]["source_only_raw_changes"]
                delta = [[str(x-y) for x, y in zip(s, b, strict=True)]
                         for s, b in zip(sham[:len(prior_source)], ordinary[:len(prior_source)], strict=True)]
                require(delta == [row[:4] for row in prior_source], "Released source differs from the prior experiment")
                snapshot = {arm: [str(e**2 / 2) for e in row[central]]
                            for arm, row in (("sham", sham[1]), ("plus", plus[1]), ("minus", minus[1]))}
            if name in ("ordinary", "right_plus") and side == "left":
                # Set a robust alarm halfway up the first blank-calibration pulse.
                threshold = references["left"][1][MIDDLE_RIGHT]**2 / 4
                summary[f"{name}/{side}"]["right_alarm_calibration"] = {
                    "threshold": str(threshold),
                    "raw_excess_0_to_2": [str(row[MIDDLE_RIGHT]) for row in raw[:3]],
                    "even_excess_0_to_2": [str(row[MIDDLE_RIGHT]) for row in even[:3]],
                    "raw_first_above_threshold": first_positive(raw, MIDDLE_RIGHT, threshold),
                    "even_first_above_threshold": first_positive(even, MIDDLE_RIGHT, threshold),
                }

    # An actual common pause holds all three faces before reopening them.
    controls = {}
    for label, kwargs in (("park_first_booking", {"pause": True}),
                          ("seams_first_law", {"seams_first": True})):
        arms = [acquire(prepare_wave(chart, parked, stocks, routes, {keys[0]: sign}), heads, **kwargs)
                for sign in (0, 1, -1)]
        delayed, _, delayed_even, _ = contrasts(*arms)
        require(delayed == [references["left"][0], *references["left"][:-1]],
                f"The calibrated one-appointment shift failed in {label}")
        controls[label] = first_positive(delayed_even, MIDDLE_RIGHT)
    templates = Matrix([[references[side][1][head]**2 / 2 for side in ("left", "right")]
                        for head in (MIDDLE_LEFT, MIDDLE_RIGHT)])
    require(templates.det() != 0, "Middle readers lost the mirror launch distinction")
    spectrum = far_recurrence(chart, keys, references["left"], signed_traces)
    return {
        "release": RELEASE, "run": RUN, "manifest_sha256": MANIFEST, "wiring_sha256": wiring,
        "camera_sha256": sha256(camera_bytes).hexdigest(), "enrolled_emitter_record": birth,
        "prior_source_receipt_sha256": sha256(old_bytes).hexdigest(),
        "face_keys_left_centre_right": list(map(list, keys)),
        "heads_home_middle_left_middle_right_far": list(map(list, heads)),
        "charge_reference_owners": list(refs), "conditional_source_branch_probability": "1/2",
        "free_bookings": LAST, "free_step": str(STEP),
        "arms_per_background": ["sham", "left+", "left-", "right+", "right-"],
        "source_and_launch": summary, "right_plus_left_launch_energies_at_1": snapshot,
        "middle_energy_template_determinant": str(templates.det()),
        "timing_controls_even_right_arrival": controls,
        "single_seam_transfer": spectrum,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    record = experiment()
    if args.verify:
        require(matches(RECEIPT, record), "Electric receiver records differ from the receipt")
        print("Verified the sign-reversed energy readings and the held three-face transfer.")
    else:
        print(json.dumps(record, indent=2))
