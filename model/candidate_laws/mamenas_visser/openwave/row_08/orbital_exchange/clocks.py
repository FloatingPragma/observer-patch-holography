"""Read the one-end placement gap and two native orbital spacings from observer counts."""

import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import radius
from ...row_02.charge_sector_floor.shelf_drive import EXCHANGE, forward_pulse
from ..conserved_readings.cold_offers import source_frame
from ..observer_time.__main__ import registered_generator
from ..particle_hole.__main__ import SOURCE, branches


ATOL = 3e-12
DIGEST = "c9374563b7fcb6c16cbd0e8c83a35dff02678a85abb54a6b43f8308988a0542a"
SOURCES = ("13/185/1", "13/1642/1")
RECEIPT = Path(__file__).resolve().parents[2] / "row_02/charge_sector_floor/records.json.gz"
SHOTS = 2**20
DWELL = 1.25


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=ATOL, equal_nan=False)


def seam():
    """Source-frame energy and actual signed branches restricted to the two cold orders."""
    basis, levels = source_frame()
    generator = registered_generator()
    phi = (1 + math.sqrt(5)) / 2
    scale = math.pi * math.sqrt(3) / 10
    spacings = np.array([scale * phi, scale / phi])
    close(basis.conj().T @ generator @ basis, np.diag(np.outer(spacings, [-1, 0, 1]).ravel()))
    close(levels, np.outer(spacings, [0, 1, 2]).ravel())
    slots = np.column_stack((np.kron(basis[:, 0], basis[:, 3]), np.kron(basis[:, 3], basis[:, 0])))
    held = np.kron(generator, np.eye(6))
    energies = -spacings
    close(held @ slots, slots * energies)
    close(energies[1] - energies[0], scale)
    native = []
    two_stocks = np.kron(basis, basis)
    rungs = np.arange(6) % 3
    clear = np.where(np.arange(6) < 3, rungs, 0)
    marked = rungs - clear
    rung_totals = [np.add.outer(r, r).ravel() for r in (clear, marked)]
    for operators in branches(SOURCE):
        compressed = []
        for k in operators:
            in_frame = two_stocks.conj().T @ k @ two_stocks
            for total in rung_totals:
                close(in_frame * (total[:, None] - total), 0)
            reduced = slots.conj().T @ k @ slots
            close(k @ slots, slots @ reduced)
            compressed.append(reduced)
        native.append(compressed)
    return spacings, scale, native


def verify_shelf_pulse(forward, ordered_columns):
    """Compare both complex pulse directions with the commissioned resonant drive."""
    embed = np.eye(len(forward))[:, ordered_columns]
    # work_meter uses H,marked-middle before L,clear-middle and uses the
    # adjoint for its charge-in/work-out leg. The energy origin is common.
    reference = forward_pulse(0.)
    close(forward @ embed, embed @ reference)
    close(forward.conj().T @ embed, embed @ reference.conj().T)


def phase_interval(bank, expected, duration):
    """Simultaneous quadrature disk in a non-wrapping chart of the registered generator."""
    hits = bank["quadrature_hits"]
    shots = SHOTS
    if len(hits) != 2 or any(type(n) is not int or not 0 <= n <= shots for n in hits):
        raise ValueError("Invalid pair of raw phase counts")
    if not math.isfinite(duration) or duration <= 0:
        raise ValueError("Invalid exposure")
    z = complex(*(2 * n / shots - 1 for n in hits))
    width = 2 * radius(shots) + 2e-13
    if expected is not None and (not math.isfinite(expected) or abs(expected * duration) >= math.pi):
        raise ValueError("Clock outside its calibrated phase branch")
    target = 0j if expected is None else np.exp(1j * expected * duration)
    if max(abs((z - target).real), abs((z - target).imag)) > width:
        raise ValueError("Phase counts disagree with the calibrated instrument")
    if expected is None:
        return None
    if abs(z) <= math.sqrt(2) * width:
        raise ValueError("Unresolved phase")
    center = math.atan2(z.imag, z.real)
    half = math.asin(math.sqrt(2) * width / abs(z))
    if abs(center) + half >= math.pi:
        raise ValueError("Phase interval crosses the clock branch")
    return (center - half) / duration, (center + half) / duration


def read_clocks(spacings, delta):
    raw = RECEIPT.read_bytes()
    if hashlib.sha256(raw).hexdigest() != DIGEST:
        raise ValueError("Unrecognized cold placement acquisition")
    result = read_acquisition(json.loads(gzip.decompress(raw)), spacings, delta)
    return {**result, "receipt_sha256": DIGEST}


def partition(values, size):
    if (len(values) != size or any(type(n) is not int or n < 0 for n in values)
            or sum(values) != SHOTS):
        raise ValueError("Invalid acquisition counts or denominator")
    return values


def shelf_controls(meters, delta, spacings):
    if set(meters) != {"matched", "upper_clear"}:
        raise ValueError("Both matched and detuned work shelves are required")
    matched_transfers, switches = [], []
    for label, lift in (("matched", 1), ("upper_clear", 2)):
        meter = meters[label]
        gap = lift * spacings[0] - spacings[1]
        detuning = gap - delta
        if type(meter["clear_rungs_at_work_exit"]) is not int or meter["clear_rungs_at_work_exit"] != lift:
            raise ValueError("Wrong shelf transition")
        close(meter["work_gap"], gap)
        close(meter["degree_of_detuning"], detuning)
        if set(meter["legs"]) != {"charge_out_work_in", "charge_in_work_out"}:
            raise ValueError("Both directed work bookings are required")
        if partition(meter["reverse_complete_cycle"], 2) != [SHOTS, 0]:
            raise ValueError("The reverse shelf cycle failed to restore the preparation")
        forward = forward_pulse(detuning)
        for leg, arriving in (("charge_out_work_in", 1), ("charge_in_work_out", 0)):
            report = meter["legs"][leg]
            bins = partition(report["joint_cold_slots_and_work_counts"], 2)
            rate = bins[arriving] / SHOTS
            pulse = forward if arriving else forward.conj().T
            expected = abs(pulse[arriving, 1 - arriving])**2
            if abs(rate - expected) > radius(SHOTS) or (lift == 1 and bins[arriving] != SHOTS):
                raise ValueError("Observed transfer disagrees with the commissioned shelf pulse")
            switch = report["switching_work"]
            hit = switch["hits"]
            if type(hit) is not int or not 0 <= hit <= SHOTS:
                raise ValueError("Invalid switch meter count")
            reading = EXCHANGE * (2 * hit / SHOTS - 1)
            close(switch["reading"], reading)
            # The switch and the output-rung reader use separate copies.
            if abs(reading - (2 * arriving - 1) * detuning * expected) > 2 * EXCHANGE * radius(SHOTS):
                raise ValueError("Switch meter disagrees with the expected mean work")
            if lift == 1:
                matched_transfers.append(bins[arriving])
                switches.append({"hits": hit, "mean": reading, "radius_99": 2 * EXCHANGE * radius(SHOTS)})
    return matched_transfers, switches


def read_acquisition(data, spacings, delta):
    if (tuple(data["sources"]) != SOURCES or len(data["stations"]) != 2
            or data["starts_per_counter"] != SHOTS or data["dwell_exposure"] != DWELL
            or data["pulse_exposure"] != 2):
        raise ValueError("Cold placement acquisition has different inputs")
    lines = [[], []]
    placements = []
    pulse_bookings = []
    switch_counters = []
    controls = {"spectator_clear": delta, "spectator_marked": delta, "return_held": -delta,
                "both_held": 0., "intermediate_address": None}
    for station in data["stations"]:
        if (len(station["native_source_clocks"]) != len(SOURCES)
                or len(station["held_cold_heralds"]) != len(SOURCES)
                or set(station["comparisons"]) != set(SOURCES)):
            raise ValueError("Missing or repeated source clock or cold preparation")
        for herald in station["held_cold_heralds"]:
            if herald["herald_order"] != ["mark_fail_clear_fail", "mark_fail_clear_pass",
                                         "mark_pass_clear_fail", "mark_pass_clear_pass"]:
                raise ValueError("Unexpected cold-herald outcome order")
            if partition(herald["hits"], 4)[-1] == 0:
                raise ValueError("No successful cold double herald")
        native = partition(station["native_only_charge_move_and_work_raise"], 4)
        if any(native[2:]) or abs(native[0] / SHOTS - .5) > radius(SHOTS):
            raise ValueError("Unexpected native-only shelf counts")
        for clocks in [station["work_reference_clocks"], *station["native_source_clocks"]]:
            for gaps, clock, spacing in zip(lines, clocks, spacings, strict=True):
                if len(clock["lines"]) != 2:
                    raise ValueError("Missing adjacent clock line")
                gaps.extend(phase_interval(row, spacing, 1.) for row in clock["lines"])
        for source in SOURCES:
            comparison = station["comparisons"][source]
            transfers, counters = shelf_controls(comparison["work_meter"], delta, spacings)
            pulse_bookings.extend(transfers)
            switch_counters.extend(counters)
            arms = comparison["native_placement"]
            if arms.keys() != controls.keys():
                raise ValueError("Incomplete hold and address controls")
            for name, gap in controls.items():
                plus, _ = partition(arms[name]["initial_sign_hits"], 2)
                if abs(plus / SHOTS - .5) > radius(SHOTS):
                    raise ValueError("The native placement sign is inconsistent with the booked preparation")
                phases = arms[name]["held_phase_by_sign"]
                if len(phases) != 2:
                    raise ValueError("Missing a comparison sign")
                for bank in phases:
                    bounds = phase_interval(bank, gap, DWELL)
                    if name in ("spectator_clear", "spectator_marked"):
                        placements.append(bounds)
                    elif name == "return_held":
                        placements.append((-bounds[1], -bounds[0]))
    # Enclose every station, source, sign and line individually. No selection
    # or pooling of preparations is needed for the cold energy exclusion.
    def envelope(bounds):
        return min(lo for lo, _ in bounds), max(hi for _, hi in bounds)
    a, b = map(envelope, lines)
    d = envelope(placements)
    margin = min(d[0] - b[1], 2 * b[0] - d[1], a[0] - d[1], d[0])
    return {"clear": a, "marked": b, "placement": d, "minimum_cold_detuning_lower_99": margin,
            "placement_intervals": len(placements), "orbital_intervals": list(map(len, lines)),
            "starts_per_separate_counter": SHOTS,
            "matched_transfers_per_separate_booking": pulse_bookings,
            "matched_switch_work_counters": switch_counters}
