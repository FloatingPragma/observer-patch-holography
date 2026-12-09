"""Count a released stock on one exterior contact of the weighed six-owner chamber."""

import argparse
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction as Q
import json
from math import ceil, floor
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext

from ....electric import ElectricField, swap_term
from ...gravity_submissions.receiver_ports import experiment as ports

HERE = Path(__file__).resolve().parent
SEAM = (249, 254)
DONOR = 251
MARKS = (0, 1, 2, 3, 6, 8)
IV = MPIntervalContext()
IV.dps = 45


def number(value):
    value = Q(value)
    return IV.mpf(value.numerator) / value.denominator


def bounds(value):
    scale = 10**16
    lo = floor(float((value * scale).a)) - 1
    hi = ceil(float((value * scale).b)) + 1
    assert number(Q(lo, scale)) <= value and value <= number(Q(hi, scale))
    return [format(Decimal(endpoint).scaleb(-16), "f") for endpoint in (lo, hi)]


def fields(chart, nodes, edges, words, rows):
    faces, _, initial = ports.bench(rows, chart)
    assert 254 in rows["249"]["neighbors"] and DONOR in rows["249"]["neighbors"]
    for owner, load, charge in ((249, 1, 1), (254, 0, 0), (DONOR, 1, 0)):
        row = rows[str(owner)]
        assert (row["load"], row["electric"][6]) == (load, charge)
    readings = {mark: [] for mark in MARKS}
    for _, values in words:
        raw = initial.copy()
        for (i, j), value in zip(edges, values, strict=True):
            a, b = nodes[i], nodes[j]
            raw[min(a, b), max(a, b)] = value if a < b else -value
        field = ElectricField(raw, raw, faces=chart["faces"] + [faces[0]])
        parked = ElectricField(raw, raw, faces=chart["faces"])
        for mark in range(max(MARKS) + 1):
            if mark in readings:
                f = field.read(*SEAM)
                assert parked.read(*SEAM) == 0
                assert field.read(*reversed(SEAM)) == -f
                readings[mark].append(f)
                if mark == max(MARKS):
                    field.apply_term(
                        DONOR, 249, swap_term(4, 1, field.read(DONOR, 249))
                    )
                    assert field.read(*SEAM) == f
            if mark < max(MARKS):
                field.step()
                parked.step()
    return readings


def measure(values, contrast, quarter_turns=1):
    by_flux = defaultdict(Q)
    for value, weight in zip(values, contrast, strict=True):
        by_flux[value] += Q(weight)
    assert sum(by_flux.values()) == sum(f * w for f, w in by_flux.items()) == 0
    second_moment = sum(f**2 * w for f, w in by_flux.items())
    crossing = number(0)
    even_parity = number(0)
    for f, weight in by_flux.items():
        current = swap_term(1, 0, f)
        assert current.flux == f - 1 and swap_term(4, 0, f).flux == f
        assert swap_term(current.left, current.right, current.flux).flux == f
        bias = (current.flux**2 - f**2) / 18
        gap2 = number(1 + bias**2)
        # Matched local reference reads a changed neutral load with probability 1/2.
        p = (1 - IV.cos(quarter_turns * IV.pi * IV.sqrt(gap2) / 2)) / (2 * gap2)
        crossing += number(weight) * p
        even_parity += number(2 * weight * bias) * p
    return second_moment, crossing, even_parity


def run(archive=None):
    if not __debug__:
        raise ValueError("Run with assertions enabled.")
    source = ports.original
    chart, nodes, edges, words, h, _, selectors = source.meter.chamber(archive)
    rows = json.loads((ports.HERE / "three_incident_faces.json").read_text())
    assert chart["manifest_sha256"] == ports.PIN
    if archive is not None:
        run_dir = archive / chart["release"] / "observations" / chart["run"]
        assert ports.acquire(run_dir) == rows
    readings = fields(chart, nodes, edges, words, rows)
    held, equal, energy, paired_directions, energies = source.source_mixtures(
        h, selectors
    )
    data = {}
    for mark, values in readings.items():
        variance, crossing, polarity = measure(values, held[0] - held[1])
        coefficient = variance / Q(energy)
        for pair, e in zip(paired_directions, energies, strict=True):
            v, _, _ = measure(values, pair[0] - pair[1])
            assert v == coefficient * Q(e)
        v_equal, p_equal, z_equal = measure(values, equal[0] - equal[1])
        assert v_equal == 0
        if mark < 3:
            assert set(values) == {0}
        if mark == 3:
            assert coefficient == Q(7, 59049)
        if mark in (6, 8):
            assert crossing < 0 if mark == 6 else crossing > 0
            assert p_equal > 0 or p_equal < 0
        data[str(mark)] = {
            "distinct_incident_fluxes": len(set(values)),
            "flux_second_moment_contrast_per_energy": str(coefficient),
            "crossing_coefficient_of_reference_probability_squared_per_energy": str(
                -coefficient / 243
            ),
            "crossing_difference_at_half_reference": bounds(crossing),
            "even_parity_position_difference_at_half_reference": bounds(polarity),
            "equal_energy_crossing_difference_at_half_reference": bounds(p_equal),
            "equal_energy_even_parity_position_difference_at_half_reference": bounds(
                z_equal
            ),
        }
    _, accumulated, _ = measure(readings[6], held[0] - held[1], quarter_turns=256)
    _, same_energy, _ = measure(readings[6], equal[0] - equal[1], quarter_turns=256)
    assert accumulated > number(Q(1, 1000))
    return {
        "long_dwell_at_sixth_advance": {
            "calibrated_quarter_turns": 256,
            "held_crossing_difference": bounds(accumulated),
            "equal_energy_crossing_difference": bounds(same_energy),
        },
        "release": chart["release"],
        "run": chart["run"],
        "manifest_sha256": ports.PIN,
        "receiver": list(SEAM),
        "neutral_calibration_donor": DONOR,
        "source_words": len(words),
        "held_energy_contrast_contact_units": bounds(number(energy)),
        "field_advances": data,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.archive)
    if args.verify:
        if result != json.loads((HERE / "result.json").read_text()):
            raise ValueError("Stored and replayed results differ")
        print(
            "Verified both source directions, neutral reference and remote stock comparisons."
        )
    else:
        print(json.dumps(result, indent=2))
