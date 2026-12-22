"""Decode the folded optical recoil from detector counts without the acquisition code."""

from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import acos, asin, atan2, ceil, cos, floor, hypot, log, pi, sin, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
K = 1024
LENGTH = 5 * K
CAP = 16
STAGES = ((32, 32), (128, 4), (1024, 1))
SHOTS = 2**24
CLOCK_SHOTS = 2**28
FAMILY = 2**18
LOG_FAMILY = log(2 * FAMILY / 0.01)
ROUNDING = 2e-12
WIDTH = 14
TRANSFER_UNIT = 2 * pi / 5
WAVELENGTH_UNIT = 2 * pi / LENGTH


def checked_sum(row, width):
    assert len(row) == width
    assert all(type(i) is int and i >= 0 for i in row)
    return sum(row)


def coverage(n, width=1):
    assert n > 0
    return width * sqrt(LOG_FAMILY / (2 * n))


def interval(value, width):
    return value - width, value + width


def difference(a, b):
    return a[0] - b[1], a[1] - b[0]


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def intersects(a, b):
    assert max(a[0], b[0]) <= min(a[1], b[1]) + ROUNDING


def contains(bounds, number):
    intersects(bounds, (number, number))


def span(intervals):
    items = list(intervals)
    return min(a for a, _ in items), max(b for _, b in items)


def common(intervals):
    items = list(intervals)
    lower, upper = max(i[0] for i in items), min(i[1] for i in items)
    assert lower <= upper
    return lower, upper


def signed_count(row, starts):
    assert checked_sum(row, 3) == starts
    _, positive, negative = row
    n = positive + negative
    error = coverage(n, 2)
    return (positive - negative) / n, error


def amplitude(rows, starts):
    assert len(rows) == 2
    (x, xerr), (y, yerr) = (signed_count(row, starts) for row in rows)
    ratio = hypot(xerr, yerr) / hypot(x, y)
    assert ratio < 1
    return atan2(y, x), asin(ratio)


def wavelength(record):
    prior = 0
    rows = record["translation_counts"]
    assert len(rows) == 14
    for bit, row in enumerate(rows, start=1):
        m = 2**bit
        modulus, previous, *counts = row
        assert (modulus, previous) == (m, prior)
        mean, error = signed_count(counts, SHOTS)
        assert abs(mean) > error and abs(mean) + error >= 1 - ROUNDING
        if mean < 0:
            prior += m // 2
    if prior >= 2**13:
        prior -= 2**14
    assert prior == record["winding"]
    return prior


def material_wavelength(record, cells=5):
    angle, error = amplitude(record["quadratures"], SHOTS)
    step = 2 * pi / cells
    # Nearest cyclic Fourier index, with a unique interval inside its Voronoi cell.
    nearest = round(angle / step)
    half = cells // 2
    m = (nearest + half) % cells - half
    assert abs(angle - nearest * step) + error < step / 2
    bounds = interval(angle + step * (m - nearest), error)
    contains(bounds, m * step)
    assert record["winding"] == m
    return m, bounds


def clock(record):
    assert set(record["reads"]) == {"1", "16"}
    short, a = amplitude(record["reads"]["1"], CLOCK_SHOTS)
    long, b = amplitude(record["reads"]["16"], CLOCK_SHOTS)
    assert 16 * a + b < pi
    turns = round((16 * short - long) / (2 * pi))
    long_lifted = (long + 2 * pi * turns) / 16
    return common((interval(short, a), interval(long_lifted, b / 16)))


def admission_interval(count, starts):
    return interval(count / starts, coverage(starts))


def enrollment_rates(rows, starts):
    for _, positive, negative in rows:
        yield admission_interval(positive + negative, starts)


def same_exposure(entry, complete, bright):
    """Check the denominators of the independent optical and material readers."""
    cost = 0
    fields = entry["winding"]
    clocks = entry["clocks"]
    for count, optical, material, meters in (
        (complete, "incoming", "initial_material", ("incoming",)),
        (bright, "outgoing", "material", ("outgoing", "moving")),
    ):
        limits = [
            admission_interval(count, SHOTS),
            *enrollment_rates(
                (r[2:] for r in fields[optical]["translation_counts"]), SHOTS
            ),
            *enrollment_rates(fields[material]["quadratures"], SHOTS),
        ]
        for name in meters:
            limits.extend(
                enrollment_rates(
                    (r for bank in clocks[name]["reads"].values() for r in bank),
                    CLOCK_SHOTS,
                )
            )
        common(limits)
        cost += len(limits)
    return cost


def ruler(item):
    assert item["loop_steps"] == LENGTH
    records = item["records"]
    assert len(records) == 8
    assert {(r["direction"], r["elapsed"]) for r in records} == {
        (direction, elapsed) for direction in (-1, 1) for elapsed in (1, 7, 19, LENGTH)
    }
    for row in records:
        start, finish = row["launch"], row["receive"]
        elapsed = row["elapsed"]
        assert type(elapsed) is int
        assert 0 <= start < LENGTH and 0 <= finish < LENGTH
        assert (start + row["direction"] * elapsed) % LENGTH == finish
        assert row["counts"] == SHOTS
    return len(records) * SHOTS


def reflected_high(row):
    return row[9] + row[13]


def completion(rows, duration, period_bookings=10):
    available = SHOTS - rows[0]
    completed = available - rows[1]
    expected = (1 - 2.0**-CAP) ** (period_bookings * duration)
    contains(interval(completed / available, coverage(available)), expected)
    return completed


def search(scans, magnitude, period_bookings=10):
    assert len(scans) == len(STAGES)
    maximum = K * magnitude - 1
    winner = None
    budget = 0
    for i, (rows, (duration, stride)) in enumerate(zip(scans, STAGES, strict=True)):
        if i == 0:
            settings = sorted({*range(1, maximum + 1, stride), maximum})
        else:
            reach = 2 * STAGES[i - 1][1]
            low, high = max(1, winner - reach), min(maximum, winner + reach)
            settings = list(range(low, high + 1, stride))
        assert [row[0] for row in rows] == settings
        best = []
        for a, *counts in rows:
            assert checked_sum(counts, WIDTH) == SHOTS
            completed = completion(counts, duration, period_bookings)
            best.append((Fraction(reflected_high(counts), completed), -a))
            budget += 2
        _, opposite = max(best)
        winner = -opposite
    return winner, budget


def history_counts(rows, history, period_bookings=10):
    assert len(rows) == len(history)
    for row, past in zip(rows, history, strict=True):
        checked_sum(row, WIDTH)
        if past[-1] == "arrival":
            assert row[0] == 0
        else:
            assert not any(row[1:])
    totals = tuple(map(sum, zip(*rows, strict=True)))
    assert sum(totals) == SHOTS
    completed = completion(totals, STAGES[-1][0], period_bookings)
    return totals, completed


def phase_chord_minimum(bounds):
    a, b = bounds
    assert ceil(a / (2 * pi)) > floor(b / (2 * pi))
    return 2 * min(abs(sin(a / 2)), abs(sin(b / 2)))


def detuning(eta, probability, wrong_gap):
    assert abs(eta - pi / (2 * STAGES[-1][0])) <= ROUNDING
    pulse = 4 * sin(eta / 2)
    chord = phase_chord_minimum(wrong_gap)
    amplitude_lower = sqrt(probability) - pulse / chord
    assert amplitude_lower > 0
    ratio = pulse / (2 * amplitude_lower)
    assert ratio < 1
    return 2 * asin(ratio), chord


def finite_inverse(q, transfer):
    return atan2(cos(transfer) - cos(q), sin(transfer))


def continuum_inverse(q, transfer):
    return (q**2 - transfer**2) / (2 * transfer)


def recoil_inference(
    arm, history, parked, *, subdivisions=1, cells=5, period_bookings=10
):
    assert subdivisions in (1, 2)
    magnitude, orientation = arm["magnitude"], arm["orientation"]
    assert magnitude in (1, 2) and orientation in (-1, 1)
    a, cost = search(arm["scans"], magnitude, period_bookings)
    entry = arm["winner"]
    b = K * magnitude - a
    assert (entry["a"], entry["b"]) == (a, b) and 0 < a and 0 < b
    bank, completed = history_counts(entry["history_counts"], history, period_bookings)
    bright = reflected_high(bank)
    reflection_lower = bright / completed - coverage(completed)
    assert reflection_lower > 0
    fields = entry["winding"]
    assert set(fields) == {"incoming", "outgoing", "initial_material", "material"}
    incoming, outgoing = (wavelength(fields[name]) for name in ("incoming", "outgoing"))
    initial, _ = material_wavelength(fields["initial_material"], cells)
    final, phase_bounds = material_wavelength(fields["material"], cells)
    phase_bounds = tuple(a * (cells / 5) for a in phase_bounds)
    assert initial == 0
    assert (incoming, outgoing, final) == (
        orientation * a,
        -orientation * b,
        orientation * magnitude,
    )
    assert incoming + K * initial == outgoing + K * final
    assert set(entry["clocks"]) == {
        "incoming",
        "outgoing",
        "standing",
        "standing_minus",
        "moving",
    }
    clocks = {name: clock(payload) for name, payload in entry["clocks"].items()}
    cost += same_exposure(entry, completed, bright)
    for name, signed in (("incoming", incoming), ("outgoing", outgoing)):
        contains(clocks[name], abs(signed) * WAVELENGTH_UNIT)
    standing = clocks["standing"]
    negative = clocks["standing_minus"]
    moving = clocks["moving"]
    assert standing[0] > 0 and negative[1] < 0 and moving[0] > 0
    intersects(standing, (-negative[1], -negative[0]))
    photons = difference(clocks["incoming"], clocks["outgoing"])
    material = difference(moving, standing)
    width, wrong_chord = detuning(
        entry["eta"],
        reflection_lower,
        difference(difference(moving, negative), photons),
    )
    allowed = add(photons, (-width, width))
    intersects(allowed, material)
    out = {
        "windings": (incoming, outgoing, final),
        "material_phase": phase_bounds,
        "optical_energy": photons,
        "material_energy": material,
        "moving": moving,
        "standing": standing,
        "detuning": width,
        "wrong_phase_chord": wrong_chord,
        "reflection_lower": reflection_lower,
        "minimum_complete": completed,
    }
    if parked:
        contains(allowed, 0.0)
        contains(material, 0.0)
    else:
        q = phase_bounds if orientation == 1 else (-phase_bounds[1], -phase_bounds[0])
        assert 0 < allowed[0] < allowed[1] < q[0] < q[1] < pi and material[0] > 0
        corners = ((q[0], allowed[1]), (q[1], allowed[0]))
        out["finite_rest"] = tuple(
            subdivisions * finite_inverse(p / subdivisions, t / subdivisions)
            for p, t in corners
        )
        out["continuum_rest"] = tuple(continuum_inverse(*item) for item in corners)
        intersects(standing, out["finite_rest"])
        forecast = sorted(
            subdivisions * acos(cos(g / subdivisions) * cos(qi / subdivisions))
            for g in standing
            for qi in q
        )
        intersects(moving, (forecast[0], forecast[-1]))
    return out, cost + 55


def alias_control(record):
    a, b = (wavelength(record[name]) for name in ("incoming", "outgoing"))
    material, _ = material_wavelength(record["material"])
    assert a > 0 > b and a - b == 3 * K
    assert material == -2 and a - b - material * K == LENGTH
    return a, b, material


def source_checks(data):
    previous_file = HERE.parent / "gateway_cyclic_clock/records.json.gz"
    previous = previous_file.read_bytes()
    assert data["prior_sha256"] == sha256(gzip.decompress(previous)).hexdigest()
    old = json.loads(gzip.decompress(previous))
    for key in (
        "formation_excerpt_sha256",
        "gateway_sources_sha256",
        "earlier_exit_sha256",
    ):
        assert data[key] == old[key]
    previous_donors = {tuple(row["source"]): row for row in old["donors"]}
    assert len(data["donors"]) == len(previous_donors) == 2
    assert set(previous_donors) == {tuple(row["source"]) for row in data["donors"]}
    for donor in data["donors"]:
        original = previous_donors[tuple(donor["source"])]
        assert donor["cycle"] == original["cycle"]
        assert len(set(donor["cycle"])) == len(donor["cycle"]) == 10
        assert len(donor["history"]) == 46
        assert donor["history"] == original["history"]
    return old


def summarize(lines):
    return {
        "pairs": len(lines),
        "windings": sorted(set(row["windings"] for row in lines)),
        "optical_energy": span(row["optical_energy"] for row in lines),
        "material_energy": span(row["material_energy"] for row in lines),
        "material_phase": span(row["material_phase"] for row in lines),
        "max_detuning": max(row["detuning"] for row in lines),
        "min_wrong_phase_chord": min(row["wrong_phase_chord"] for row in lines),
        "min_joint_transferred_upper_line_lower": min(
            row["reflection_lower"] for row in lines
        ),
        "min_completed": min(row["minimum_complete"] for row in lines),
    }


def read():
    data = json.loads(gzip.decompress((HERE / "records.json.gz").read_bytes()))
    expected = K, LENGTH, CAP, SHOTS, CLOCK_SHOTS, FAMILY
    actual = tuple(
        data[key] for key in ("K", "length", "cap", "shots", "clock_shots", "family")
    )
    assert actual == expected and tuple(map(tuple, data["stages"])) == STAGES
    assert data["seeds"] == [226673, 226699]
    assert (
        data["design_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    source_checks(data)
    checked = []
    budget = 0
    for donor in data["donors"]:
        assert len(donor["stations"]) == 2
        active = {1: [], 2: []}
        parked = []
        aliases = []
        timed = 0
        for station in donor["stations"]:
            timed += ruler(station["ruler"])
            budget += len(station["ruler"]["records"])
            assert len(station["launches"]) == 2
            for launch in station["launches"]:
                arms = launch["active"]
                assert len(arms) == 4
                assert {(arm["magnitude"], arm["orientation"]) for arm in arms} == {
                    (m, s) for m in (1, 2) for s in (-1, 1)
                }
                for arm in arms:
                    fields, cost = recoil_inference(arm, donor["history"], False)
                    active[arm["magnitude"]].append(fields)
                    budget += cost
                assert (
                    launch["parked"]["magnitude"],
                    launch["parked"]["orientation"],
                ) == (2, 1)
                fields, cost = recoil_inference(
                    launch["parked"], donor["history"], True
                )
                parked.append(fields)
                budget += cost
                cut, _ = history_counts(launch["cut"], donor["history"])
                assert not any(cut[8:])
                budget += 1
                aliases.append(alias_control(launch["alias"]))
                budget += 30
        lines = [line for band in active.values() for line in band]
        finite = common(row["finite_rest"] for row in lines)
        standing = common(row["standing"] for row in lines)
        agreement = common((finite, standing))
        continuum = {
            m: common(row["continuum_rest"] for row in group)
            for m, group in active.items()
        }
        all_continuum = {
            m: span(row["continuum_rest"] for row in group)
            for m, group in active.items()
        }
        assert all_continuum[1][1] < all_continuum[2][0]
        assert continuum[1][1] < continuum[2][0]
        checked.append(
            {
                "source": donor["source"],
                "verified_pulse_starts": timed,
                "active": {m: summarize(group) for m, group in active.items()},
                "parked": summarize(parked),
                "off_guard_alias": sorted(set(aliases)),
                "finite_recoil_common_rest": finite,
                "standing_common_rest": standing,
                "finite_and_standing_agreement": agreement,
                "continuum_rest": continuum,
                "continuum_rest_envelopes": all_continuum,
            }
        )
    assert budget <= FAMILY
    return {"donors": checked, "checked_scalar_budget": budget, "family": FAMILY}


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
