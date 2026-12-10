"""Signed incident pulses and a far, quadratic calorimeter in the three-face Level 202 chamber."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

from ....electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ...row_04.released_phase import WIRING, WIRING_SHA256, load_chart, prepare
from ...row_08.radiative_readout import FarMeter
from ...row_30.collective_response import PROBE, geometry

HERE = Path(__file__).resolve().parent
PREPARATION_WAIT = 4
BOOKING_TICK = 4


def require(test, message):
    if not test:
        raise ValueError(message)


def source(chart, arm):
    if arm == "vacancy":
        field = ElectricField(chart.edges, faces=chart.faces)
        return dict.fromkeys(chart.sites, 0), field
    label = 5 if arm == "charged" else 4
    alternatives = [t for t in prepare(chart, False) if t.left_at_birth == label]
    require(
        sum(t.amplitude**2 for t in alternatives) == Fraction(1, 2),
        "Wrong probability of a heralded source sector",
    )
    left, right = alternatives
    require(
        all(left.field.read(*e) == right.field.read(*e) for e in chart.edges) and left.stocks == right.stocks,
        "Retained electrical pointers depend on the collar coin",
    )
    return left.stocks, left.field


def observe(chart, arm, sign, boundary, divergence, meter, book=False):
    stocks, field = source(chart, arm)
    for _ in range(PREPARATION_WAIT):
        field.step()
    before = field
    # Commission a circulation on the third (remote) hexagon. The original
    # magnetic, electric and material data otherwise carry over unchanged.
    seed = {edge: before.read(*edge) + int(boundary[i, 2]) * 3 * sign for i, edge in enumerate(chart.edges)}
    field = ElectricField(chart.edges, seed, faces=chart.faces)
    field._magnetic.update(before._magnetic)
    a, b = chart.source
    require(a not in chart.faces[2] and b not in chart.faces[2], "Pulse launched on target")
    target_edge = chart.edges[chart.edges.index((a, b))]
    ears, target, pointers = [], [], []
    for tick in range(BOOKING_TICK + meter.samples):
        if book and tick == BOOKING_TICK:
            require((stocks[a], stocks[b]) == (5, 4), "Booking control requires the tagged source")
            transfer = swap_term(stocks[a], stocks[b], field.read(a, b))
            field.apply_term(a, b, transfer)
            stocks[a], stocks[b] = transfer.left, transfer.right
            require(transfer.flux - transfer.prior_flux == 3, "Control lost the charge")
        # Verify identity including the electric word for every ordinary contact at this appointment.
        for x, y in chart.edges:
            (term,) = repair_terms(stocks[x], stocks[y], field.read(x, y))
            require(
                (term.left, term.right, term.amplitude, term.flux)
                == (stocks[x], stocks[y], 1, field.read(x, y)),
                "An unbooked contact moved charge",
            )
        charge = sp.Matrix([CHARGE_THIRDS[stocks[x]] for x in chart.sites])
        require(divergence * sp.Matrix([field.read(*e) for e in chart.edges]) == charge, "Gauss budget fails")
        target.append(sp.Rational(field.read(*target_edge), 3))
        ears.append(sp.Rational(field.read(*PROBE), 3))
        pointers.append([stocks[a], stocks[b]])
        field.step()
    return {"target": target, "far": ears, "pointers": pointers}


def subtract(left, right):
    return [a - b for a, b in zip(left, right, strict=True)]


def report():
    chart = load_chart()
    wiring = json.loads(WIRING.read_text())
    require(sha256(WIRING.read_bytes()).hexdigest() == WIRING_SHA256, "Different source geometry")
    manifest = HERE.parents[2] / "runs/level202-r7904/manifest.json"
    digest = sha256(manifest.read_bytes()).hexdigest()
    require(digest == wiring["manifestSHA256"], "Different Level 202 run")
    edges, _, _, divergence, boundary = geometry(wiring)
    meter = FarMeter(boundary, edges.index(PROBE))
    trials = {}
    reference = None
    for arm in ("vacancy", "neutral", "charged"):
        banks = {k: observe(chart, arm, k, boundary, divergence, meter) for k in (0, 1, -1, 2, -2)}
        blank = banks[0]
        packet = {k: meter.energy(r["far"][-meter.samples :]) for k, r in banks.items()}
        change = {k: subtract(r["far"], blank["far"]) for k, r in banks.items()}
        if reference is None:
            reference = change
        require(change == reference, "The target scattered the incremental field")
        target = subtract(banks[1]["target"], blank["target"])
        arrived = next(n for n, x in enumerate(target) if x)
        require(0 < arrived < BOOKING_TICK, "No pulse reached the settled target before the control")
        outputs = {}
        for gain in (1, 2):
            even = (packet[gain] + packet[-gain]) / 2 - packet[0]
            odd = (packet[gain] - packet[-gain]) / 2
            energy_from_wave = meter.energy(change[gain][-meter.samples :])
            require(
                even == energy_from_wave == 3 * gain**2,
                "Even energy differs from the independently calibrated six-seam circulation",
            )
            outputs[str(gain)] = {
                "positive_minus_idle": str(packet[gain] - packet[0]),
                "negative_minus_idle": str(packet[-gain] - packet[0]),
                "even_energy_increment": str(even),
                "interference_odd_in_pulse": str(odd),
            }
        trials[arm] = {
            "initial_endpoint_labels": blank["pointers"][0],
            "idle_radiative_energy": str(packet[0]),
            "first_incident_tick": arrived,
            "first_target_increment_e": str(target[arrived]),
            "probes": outputs,
            "far_idle_last_seven": list(map(str, blank["far"][-meter.samples :])),
            "far_positive_last_seven": list(map(str, banks[1]["far"][-meter.samples :])),
        }
    booked = observe(chart, "charged", 1, boundary, divergence, meter, book=True)
    base = observe(chart, "charged", 1, boundary, divergence, meter)
    transmitted = subtract(booked["far"], base["far"])[BOOKING_TICK:]
    seen = next(n for n, x in enumerate(transmitted) if x)
    transfer_energy = meter.energy(transmitted)
    require(transfer_energy > 0 and booked["pointers"][-1] == [4, 5], "Undetectable transfer control")
    return {
        "release": "20261203-electric-seams-v1",
        "run": wiring["run"],
        "manifest_sha256": digest,
        "wiring_sha256": WIRING_SHA256,
        "birth_owners": chart.source,
        "far_receivers": PROBE,
        "launch_face": chart.faces[2],
        "birth_to_launch_field_updates": PREPARATION_WAIT,
        "time_unit": "one common booked field update per continuing observer appointment",
        "arms": trials,
        "booked_displacement_control": {
            "booking_tick": BOOKING_TICK,
            "additional_far_flux_after_booking_e": list(map(str, transmitted)),
            "first_additional_far_read_after_booking": seen,
            "energy_of_change_in_return_wave": str(transfer_energy),
            "terminal_labels": booked["pointers"][-1],
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    out = json.dumps(report(), indent=2) + "\n"
    if args.verify:
        require(out == (HERE / "readings.json").read_text(), "Radiation balance changed")
        print("Verified three matched sources, both signed drives and the held far-transfer control.")
    else:
        print(out, end="")
