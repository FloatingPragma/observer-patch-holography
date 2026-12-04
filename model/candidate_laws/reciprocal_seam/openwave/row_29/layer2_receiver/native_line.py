"""Measure a matched cadence line and discriminate mirror sources in exact electric records."""

import argparse
from copy import deepcopy
from dataclasses import replace
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import acos
from pathlib import Path

from ..finite_pulse import STEP, edge, sides
from ..spatial_carrier import camera_charts, prepare_wave, source
from ...row_30.collective_response import HERE as WORK_CHART, geometry

HERE = Path(__file__).resolve().parent
RUN = "level202-r7904"
RELEASE = "20261203-electric-seams-v1"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
UPDATES = 12
REPEATED = {1: (1, 0), 3: (0, -1), 6: (1, 1), 9: (-1, 1)}


def require(holds, problem):
    if not holds:
        raise ValueError(problem)


def read_checked(path):
    data = path.read_bytes()
    return json.loads(data), sha256(data).hexdigest()


def choose_layout(archive):
    manifest, sha = read_checked(archive / RUN / "manifest.json")
    require((sha, manifest["release"], manifest["run"]) == (MANIFEST, RELEASE, RUN),
            "The three-face preparation needs the registered electric release")
    wiring, wiring_sha = read_checked(WORK_CHART / "collective-wiring.json")
    require(wiring["manifestSHA256"] == MANIFEST and wiring["run"] == RUN,
            "Wiring does not belong to the registered run")
    edges, rims, _, _, _ = geometry(wiring)
    camera, charts = camera_charts()
    require(camera["manifest_sha256"] == MANIFEST, "Wrong camera")
    base = charts["archived_enrollment"]
    require(set(edges) <= set(base.edges), "Some work seams were not enrolled")
    keys = [next(key for key, face in base.faces.items() if set(face) == set(rim)) for rim in rims]
    chart = replace(base, faces={key: base.faces[key] for key in keys})
    left, centre, right = [tuple(sides(chart.faces[k])) for k in keys]
    left_keys, right_keys = ({edge(*each) for each in rim} for rim in (left, right))
    L, = [e for e in centre if edge(*e) in left_keys]
    R, = [e for e in centre if edge(*e) in right_keys]
    C = min(e for e in centre if edge(*e) not in left_keys | right_keys)
    A = min(e for e in left if edge(*e) != edge(*L) and edge(*e) not in right_keys)
    B = min(e for e in right if edge(*e) != edge(*R) and edge(*e) not in left_keys)
    return chart, keys, (L, R, C), (A, B), wiring_sha


def measure(state, chart, keys, receiver, source_rims, plan):
    parked, stocks, paths, _ = state
    field = deepcopy(parked)
    raw = []
    for k in range(1, UPDATES + 1):
        weights = plan.get(k, (0, 0))
        before = [field.read(*e) for e in source_rims]
        if any(weights):
            field = prepare_wave(chart, field, stocks, paths, {keys[0]: weights[0], keys[2]: weights[1]})
        after = [field.read(*e) for e in source_rims]
        given = tuple((r - p) / 3 for p, r in zip(before, after, strict=True))
        require(given == weights, "Source's observed write differs from the booked arm")
        old = [field.read(*e) for e in receiver]
        field.step(STEP)
        new = [field.read(*e) for e in receiver]
        raw.append({"k": k, "source_before_after": (before, after),
                    "source_write": given, "centre_seams_before_after": (old, new),
                    "observer_increments": tuple(r - p for p, r in zip(old, new, strict=True))})
    require(field.divergence() == parked.divergence(), "Free field changed divergence")
    return raw


def derive_trace(weights):
    # Independent face recurrence from the signed incidence, not the seam
    # detector or ElectricField. First kick sees -h Cᵀ(3C weights).
    a, b = map(Q, weights)
    prior = (Q(0),) * 3
    now = (-6 * a, a + b, -6 * b)
    out = []
    for _ in range(UPDATES):
        l, c, r = now
        out.append(((c - l) * STEP, (c - r) * STEP, c * STEP))
        mix = (l * Q(4, 3) + c / 9, c * Q(4, 3) + (l + r) / 9,
               r * Q(4, 3) + c / 9)
        prior, now = now, tuple(y - x for x, y in zip(prior, mix, strict=True))
    return out


def add_plan(plan):
    return [tuple(sum(derive_trace(weights)[t - launch][piece]
                      for launch, weights in plan.items() if launch <= t)
                  for piece in range(3))
            for t in range(1, UPDATES + 1)]


def values(records, parked):
    return [tuple(x - y for x, y in zip(r["observer_increments"], p["observer_increments"], strict=True))
            for r, p in zip(records, parked, strict=True)]


def odd(xs):
    return [l - r for l, r, _ in xs]


def decode_source_marks(observed):
    """Infer the source choices from the two receiver seams alone."""
    decoded = {}
    for k, (left, right, _) in enumerate(observed, 1):
        old = add_plan(decoded)[k - 1]
        al, ar = left - old[0], right - old[1]
        a, b = (7 * al - ar) / 16, (7 * ar - al) / 16
        if a or b:
            decoded[k] = (a, b)
    return decoded


def repeat_prediction(plan, impulse):
    # Receiver forecast from one calibrated launch and the two-seam reflection.
    return [sum((a - b) * impulse[t - start] for start, (a, b) in plan.items() if start <= t)
            for t in range(1, UPDATES + 1)]


def run(archive):
    chart, faces, receiver, source_rims, wiring_sha = choose_layout(archive)
    state = source(chart)
    parked = measure(state, chart, faces, receiver, source_rims, {})
    left = measure(state, chart, faces, receiver, source_rims, {1: (1, 0)})
    x = values(left, parked)
    require(not any(any(r["source_write"]) for r in parked), "Parked arm wrote a source mark")
    require(x == derive_trace((1, 0)) and x[0] == (Q(7, 3), Q(1, 3), Q(1, 3)),
            "The registered calibration did not resolve the left source")
    d0, d1, d2 = odd(x)[:3]
    twice_cos = (d2 + d0) / d1
    require(twice_cos == Q(4, 3), "Not the expected odd channel")
    sequence = [d0, d1]
    while len(sequence) < UPDATES:
        sequence.append(twice_cos * sequence[-1] - sequence[-2])
    require(odd(x) == sequence, "Measured line misses a later reading of the calibration run")
    # Freeze all held predictions before running any held acquisition.
    plans = {"held_right": {1: (0, 1)}, "held_equal_pair": {1: (1, 1)},
             "held_opposite_pair": {1: (1, -1)}, "held_repeats": REPEATED}
    held_forecasts = {name: {"all_three": add_plan(plan), "line": repeat_prediction(plan, sequence)}
                      for name, plan in plans.items()}
    held = {}
    for label, plan in plans.items():
        rec = measure(state, chart, faces, receiver, source_rims, plan)
        xs = values(rec, parked)
        pred = held_forecasts[label]
        require(xs == pred["all_three"] and odd(xs) == pred["line"], f"Held receiver failed: {label}")
        decoded = decode_source_marks(xs)
        observed_source = {r["k"]: r["source_write"] for r in rec if any(r["source_write"])}
        require(decoded == observed_source, f"Receiver did not recover the booked marks: {label}")
        held[label] = {"raw": rec, "forecast": pred, "receiver_only_decoded_source_marks": decoded,
                       "compared_seam_increments": UPDATES * len(receiver)}
        if label == "held_right":
            require([a[2] for a in xs] == [a[2] for a in x], "Scalar mirror comparison changed")
        elif label == "held_equal_pair":
            require(not any(odd(xs)) and any(a[2] for a in xs), "Non-detection does not isolate the right line")
        elif label == "held_opposite_pair":
            require(odd(xs) == [2 * q for q in sequence] and not any(a[2] for a in xs),
                    "Scalar control missed the antisymmetric line")
    return {"release": RELEASE, "manifest_sha256": MANIFEST, "work_aperture_sha256": wiring_sha,
            "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "scoped_instrument": "Only three authenticated camera faces opened. Same law; source bookings are "
                                 "commissioned swaps returning one stock; no independent emitters or optical metric.",
            "open_faces_left_centre_right": [chart.faces[k] for k in faces],
            "receiver_seams_left_right_exclusive": receiver, "source_mark_seams": source_rims,
            "signed_line_cosine_per_booked_field_step": twice_cos / 2,
            "line_radians_per_booked_field_step": round(acos(float(twice_cos / 2)), 12),
            "first_centre_reads_left": x[0],
            "first_centre_reads_held_right": held_forecasts["held_right"]["all_three"][0],
            "scalar_mirror_all_waits_on_this_fixture": True,
            "parked_is_reset_but_not_assumed_field_free": True,
            "physical_bearing": None, "proper_clock_line_wavelength_ratio": None,
            "calibration_parked": parked, "calibration_left": left, "held_sets": held}


def encode(value):
    if isinstance(value, Q):
        return str(value)
    raise TypeError(type(value))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    out = json.dumps(run(args.archive), indent=2, default=encode, allow_nan=False) + "\n"
    path = HERE / "native-line.json"
    if args.verify:
        require(out == path.read_text(), "Different native instrument receipt")
        print("Verified all 144 held flux increments and their signed line comparisons.")
    else:
        path.write_text(out)
