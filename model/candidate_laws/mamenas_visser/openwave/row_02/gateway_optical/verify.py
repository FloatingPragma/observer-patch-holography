"""Recover whole-release optical recoil from saved detector counts."""

from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import asin, atan2, cos, hypot, log, pi, sin, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
STAGES = ((128, 512), (2048, 32), (32768, 1))
INCIDENCE = 16384
WIDTH = 13
BANDS = {"lower": -1, "upper": 1}
ROUNDING = 2e-12


def digest(raw):
    return sha256(raw).hexdigest()


def raw_json(path):
    return gzip.decompress(path.read_bytes())


def checked_counts(counts, width, starts):
    assert len(counts) == width
    assert all(type(cell) is int and cell >= 0 for cell in counts)
    assert sum(counts) == starts


def covered(value, interval):
    return interval[0] - ROUNDING <= value <= interval[1] + ROUNDING


def overlap(a, b):
    return a[0] <= b[1] + ROUNDING and b[0] <= a[1] + ROUNDING


def intersection(intervals):
    intervals = list(intervals)
    result = max(part[0] for part in intervals), min(part[1] for part in intervals)
    assert result[0] <= result[1]
    return result


def difference(a, b):
    return a[0] - b[1], a[1] - b[0]


def signed_magnitude(interval, sign):
    return interval if sign == 1 else (-interval[1], -interval[0])


def unit_radius(n, family):
    assert n > 0
    return sqrt(log(2 * family / 0.01) / (2 * n))


def sign_read(counts, starts, family):
    checked_counts(counts, 3, starts)
    _, positive, negative = counts
    kept = positive + negative
    error = 2 * unit_radius(kept, family)
    return (positive - negative) / kept, error


def admission_interval(n, starts, family):
    error = unit_radius(starts, family)
    return max(0, n / starts - error), min(1, n / starts + error)


def wavelength(record, starts, family, sites):
    residue = 0
    rows = record["translation_counts"]
    assert len(rows) == sites.bit_length() - 1
    for bit, row in enumerate(rows, start=1):
        modulus = 2**bit
        separation, earlier, *counts = row
        assert (separation, earlier) == (sites // modulus, residue)
        value, error = sign_read(counts, starts, family)
        assert abs(value) > error and abs(value) >= 1 - error
        if value < 0:
            residue += modulus // 2
    if residue >= sites // 2:
        residue -= sites
    assert record["winding"] == residue
    return residue, len(rows)


def clock_admissions(record, starts, family):
    for hold in ("short", "long"):
        for miss, positive, negative in record[hold][
            "counts_refused_positive_negative_XY"
        ]:
            assert miss + positive + negative == starts
            yield admission_interval(positive + negative, starts, family)


def wavelength_admissions(record, starts, family):
    for _, _, miss, positive, negative in record["translation_counts"]:
        assert miss + positive + negative == starts
        yield admission_interval(positive + negative, starts, family)


def phase(entry, starts, family):
    x, y = entry["counts_refused_positive_negative_XY"]
    x_value, x_error = sign_read(x, starts, family)
    y_value, y_error = sign_read(y, starts, family)
    vector = hypot(x_value, y_value)
    diameter = hypot(x_error, y_error)
    assert diameter < vector
    radius = asin(diameter / vector)
    angle = atan2(y_value, x_value)
    assert abs(entry["phase"] - angle) <= ROUNDING
    assert abs(entry["radius"] - radius) <= ROUNDING
    return angle, radius


def frequency(record, starts, family):
    a, x = phase(record["short"], starts, family)
    b, y = phase(record["long"], starts, family)
    turn = round((16 * a - b) / (2 * pi))
    assert 16 * x + y < pi and record["long_turns"] == turn
    long_centre = (b + 2 * pi * turn) / 16
    interval = intersection(
        ((a - x, a + x), (long_centre - y / 16, long_centre + y / 16))
    )
    point, low, high = record["chart_frequency"]
    assert covered(point, interval)
    assert abs(interval[0] - low) <= ROUNDING and abs(interval[1] - high) <= ROUNDING
    return interval


def reflected(counts, line):
    final = 1 if line == "upper" else 0
    # Exclude the central (axial) rung but keep both circular rungs.
    return counts[7 + final] + counts[11 + final]


def scan_winner(grids, incident, line, starts):
    assert len(grids) == len(STAGES)
    last = None
    budget = 0
    for stage, (grid, (duration, spacing)) in enumerate(
        zip(grids, STAGES, strict=True)
    ):
        del duration
        search = 2 * STAGES[stage - 1][1] if stage else 0
        low = max(last - search, 0) if stage else 0
        high = min(last + search, 3 * incident) if stage else 3 * incident
        assert [row[0] for row in grid] == list(range(low, high + 1, spacing))
        scores = []
        for offered, *counts in grid:
            checked_counts(counts, WIDTH, starts)
            enrolment = starts - counts[0]
            assert enrolment > 0
            scores.append((Fraction(reflected(counts, line), enrolment), -offered))
        _, neg_winner = max(scores)
        last = -neg_winner
        budget += len(grid)
    return last, budget


def count_histories(rows, history, starts):
    assert len(rows) == len(history)
    for row, event in zip(rows, history, strict=True):
        checked_counts(row, WIDTH, sum(row))
        if event[-1] == "arrival":
            assert row[0] == 0
        else:
            assert not any(row[1:])
    totals = tuple(map(sum, zip(*rows, strict=True)))
    assert sum(totals) == starts and totals[0] < starts
    return totals


def calibrate_speed(stations, starts):
    assert len(stations) == 2
    for station in stations:
        assert set(station) == {"-1", "1"}
        for label, record in station.items():
            assert record["ticks"] == 32 and record["from"] == 64
            assert record["to"] == record["from"] + int(label) * record["ticks"]
            assert record["counts"] == starts
            assert record["speed_in_chart_units"] == 1


def mass_finite(p, transfer, mesh):
    delta = 2 * transfer / mesh
    return mesh * atan2(cos(delta) - cos(2 * p / mesh), sin(delta)) / 2


def mass_continuum(p, transfer):
    return (p**2 - transfer**2) / (2 * transfer)


def detuning_bound(entry, mesh, p_reflected, turn_magnitude, light_magnitude):
    """Bound detuning after accounting for the other rest line of the unfiltered source."""
    eta = entry["eta"]
    assert abs(eta - pi / (STAGES[-1][0] * mesh)) <= ROUNDING
    pulse_budget = 4 * sin(eta / 2)
    separation = 2 * turn_magnitude[0] - light_magnitude
    assert 0 < separation < mesh * pi / 2
    chord_other = 2 * sin(separation / mesh)
    matching_amplitude = sqrt(p_reflected) - pulse_budget / chord_other
    assert matching_amplitude > 0
    sine = pulse_budget / (2 * matching_amplitude)
    assert sine < 1
    return mesh * asin(sine)


def decode_line(entry, band, incident, winner, history, data, routed):
    assert entry["winning"] == winner
    starts, phase_shots, family = (
        data[key] for key in ("shots", "phase_shots", "family")
    )
    sites = data["mesh"] * data["length"]
    frequency_unit = 2 * pi / data["length"]
    quantities = []
    budget = 0
    for name in ("incoming_wavelength", "outgoing_wavelength", "material_wavelength"):
        value, cost = wavelength(entry[name], starts, family, sites)
        quantities.append(value)
        budget += cost
    q_in, q_out, q_material = quantities
    assert q_in == incident and q_out == (-1 if incident > 0 else 1) * winner
    assert q_material == q_in - q_out
    assert q_material * incident > 0
    p = abs(q_material) * frequency_unit
    clocks = {
        name: frequency(entry[f"{name}_clock"], phase_shots, family)
        for name in ("incoming", "outgoing", "standing", "moving")
    }
    budget += 16
    assert covered(abs(q_in) * frequency_unit, clocks["incoming"])
    assert covered(abs(q_out) * frequency_unit, clocks["outgoing"])
    totals = count_histories(entry["history_counts"], history, starts)
    far = starts - totals[0]
    bright = reflected(totals, band)
    return_lower = bright / far - unit_radius(far, family)
    assert return_lower > 0
    # The photons and released material use separate banks. Verify shared
    # enrolment rates before comparing the phases of those records.
    for count, rulers, clock_names in (
        (far, ("incoming",), ("incoming",)),
        (bright, ("outgoing", "material"), ("outgoing", "moving")),
        (None, (), ("standing",)),
    ):
        admissions = (
            [] if count is None else [admission_interval(count, starts, family)]
        )
        for name in rulers:
            admissions.extend(
                wavelength_admissions(entry[f"{name}_wavelength"], starts, family)
            )
        for name in clock_names:
            admissions.extend(
                clock_admissions(entry[f"{name}_clock"], phase_shots, family)
            )
        intersection(admissions)
        budget += len(admissions)

    optical = difference(clocks["incoming"], clocks["outgoing"])
    material = difference(clocks["moving"], clocks["standing"])
    sign = BANDS[band]
    rest_magnitude = signed_magnitude(clocks["standing"], sign)
    moving_magnitude = signed_magnitude(clocks["moving"], sign)
    assert rest_magnitude[0] > 0 and moving_magnitude[0] > 0
    width = detuning_bound(
        entry, data["mesh"], return_lower, rest_magnitude, max(map(abs, optical))
    )
    assert overlap((optical[0] - width, optical[1] + width), material)
    result = {
        "optical": optical,
        "material": material,
        "standing": rest_magnitude,
        "reflection_conditional_lower": return_lower,
        "reflection_original_lower": max(
            0.0, bright / starts - unit_radius(starts, family)
        ),
        "detuning": width,
        "far": far,
        "windings": [q_in, q_out, q_material],
    }
    if routed:
        transfer = signed_magnitude(optical, sign)
        assert transfer[0] > 0 and signed_magnitude(material, sign)[0] > 0
        low, high = transfer[0] - width, transfer[1] + width
        assert 0 < low < high < p
        m_finite = [mass_finite(p, t, data["mesh"]) for t in (high, low)]
        expected = [
            data["mesh"] * 0.5 * acos_cos_product(g, p, data["mesh"])
            for g in rest_magnitude
        ]
        assert overlap(expected, moving_magnitude)
        assert overlap(m_finite, rest_magnitude)
        result["finite_mass"] = m_finite
        result["continuum_mass"] = [mass_continuum(p, t) for t in (high, low)]
    else:
        assert abs(winner - abs(incident)) * frequency_unit <= width
        assert covered(0.0, optical) and covered(0.0, material)
    return result, budget + 2


def acos_cos_product(standing, p, mesh):
    value = cos(2 * standing / mesh) * cos(2 * p / mesh)
    return atan2(sqrt(max(0.0, 1 - value**2)), value)


def decode_arm(arm, incident, history, data, routed):
    bands = set(BANDS) if routed else {"upper"}
    assert arm["incident"] == incident
    assert set(arm["scans"]) == set(arm["lines"]) == bands
    results = {}
    budget = 0
    for band in sorted(bands):
        winner, cost = scan_winner(
            arm["scans"][band], abs(incident), band, data["shots"]
        )
        decoded, read_cost = decode_line(
            arm["lines"][band], band, incident, winner, history, data, routed
        )
        results[band] = decoded
        budget += cost + read_cost
    return results, budget


def sources(data):
    formation = HERE.parent.parent / "row_11/held_daughter_order/sources.json.gz"
    route = HERE.parent / "charged_gateway_phase/gateway_sources.json.gz"
    exit_receipt = HERE.parent / "gateway_exit_fringe/records.json.gz"
    earlier = exit_receipt.read_bytes()
    assert data["formation_excerpt_sha256"] == digest(raw_json(formation))
    assert data["gateway_sources_sha256"] == digest(route.read_bytes())
    assert data["earlier_exit_sha256"] == digest(earlier)
    assert data["design_sha256"] == digest((HERE / "DESIGN.md").read_bytes())
    eligible = [
        row
        for row in json.loads(gzip.decompress(earlier))["donors"]
        if "exit_port" in row
    ]
    selected = [
        min(
            (row for row in eligible if row["source"][0] == level),
            key=lambda row: row["source"][1:],
        )
        for level in ("12", "13")
    ]
    assert len(data["donors"]) == len(selected)
    for donor, prior in zip(data["donors"], selected, strict=True):
        assert donor["source"] == prior["source"]
        assert (
            donor["seam"] == prior["exit_seam"] and donor["history"] == prior["history"]
        )


def read():
    data = json.loads(raw_json(HERE / "records.json.gz"))
    starts, phase_shots, family, mesh, length, incidence = (
        data[key]
        for key in ("shots", "phase_shots", "family", "mesh", "length", "incidence")
    )
    assert (starts, phase_shots, family, mesh, length, incidence) == (
        2**20,
        2**28,
        100_000,
        64,
        2**20,
        INCIDENCE,
    )
    assert tuple(map(tuple, data["stages"])) == STAGES
    assert data["seeds"] == [226081, 226099]
    sources(data)
    calibrate_speed(data["speed_calibrations"], starts)
    report = []
    budget = 4
    for donor in data["donors"]:
        history = donor["history"]
        assert len(donor["stations"]) == 2
        moving = {name: [] for name in BANDS}
        parked = []
        for lab in donor["stations"]:
            assert len(lab) == 2
            for launch in lab:
                winding, cost = wavelength(
                    launch["initial_wavelength"], starts, family, mesh * length
                )
                assert winding == 0
                budget += cost
                assert len(launch["moving"]) == 2
                for arm, direction in zip(launch["moving"], (-1, 1), strict=True):
                    results, cost = decode_arm(
                        arm, direction * incidence, history, data, True
                    )
                    for band, line in results.items():
                        moving[band].append(line)
                    budget += cost
                results, cost = decode_arm(
                    launch["parked"], incidence, history, data, False
                )
                parked.append(results["upper"])
                budget += cost
                cut = count_histories(launch["cut"], history, starts)
                assert not any(cut[7:])
        lines = moving["lower"] + moving["upper"]
        all_optical_masses = [line["finite_mass"] for line in lines]
        all_standing = [line["standing"] for line in lines]
        report.append(
            {
                "source": donor["source"],
                "seam": donor["seam"],
                "common_finite_optical_mass": intersection(all_optical_masses),
                "common_standing_energy": intersection(all_standing),
                "common_finite_mass_and_standing": intersection(
                    all_optical_masses + all_standing
                ),
                "common_continuum_shell_mass": intersection(
                    line["continuum_mass"] for line in lines
                ),
                "moving": {
                    band: summarize_band(readings) for band, readings in moving.items()
                },
                "parked": summarize_band(parked),
            }
        )
    assert budget <= family
    return {"reports": report, "checked_scalar_budget": budget, "family": family}


def summarize_band(lines):
    return {
        "reads": len(lines),
        "optical_energy_span": [
            min(line["optical"][0] for line in lines),
            max(line["optical"][1] for line in lines),
        ],
        "free_material_energy_span": [
            min(line["material"][0] for line in lines),
            max(line["material"][1] for line in lines),
        ],
        "minimum_joint_bright_given_far": min(
            line["reflection_conditional_lower"] for line in lines
        ),
        "minimum_joint_bright_original_starts": min(
            line["reflection_original_lower"] for line in lines
        ),
        "maximum_detuning": max(line["detuning"] for line in lines),
        "minimum_far": min(line["far"] for line in lines),
        "signed_windings": sorted(set(tuple(line["windings"]) for line in lines)),
    }


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
