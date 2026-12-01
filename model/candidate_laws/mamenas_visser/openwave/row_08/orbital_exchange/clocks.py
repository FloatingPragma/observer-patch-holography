"""Read the one-end placement gap and two native orbital spacings from observer counts."""

import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import radius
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
    for operators in branches(SOURCE):
        compressed = []
        for k in operators:
            reduced = slots.conj().T @ k @ slots
            close(k @ slots, slots @ reduced)
            compressed.append(reduced)
        native.append(compressed)
    return spacings, scale, native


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
    data = json.loads(gzip.decompress(raw))
    if (tuple(data["sources"]) != SOURCES or len(data["stations"]) != 2
            or data["starts_per_counter"] != SHOTS or data["dwell_exposure"] != DWELL
            or data["pulse_exposure"] != 2):
        raise ValueError("Cold placement acquisition has different inputs")
    lines = [[], []]
    placements = []
    pulse_bookings = []
    controls = {"spectator_clear": delta, "spectator_marked": delta, "return_held": -delta,
                "both_held": 0., "intermediate_address": None}
    for station in data["stations"]:
        for clocks in [station["work_reference_clocks"], *station["native_source_clocks"]]:
            for gaps, clock, spacing in zip(lines, clocks, spacings, strict=True):
                if len(clock["lines"]) != 2:
                    raise ValueError("Missing adjacent clock line")
                gaps.extend(phase_interval(row, spacing, 1.) for row in clock["lines"])
        for source in SOURCES:
            comparison = station["comparisons"][source]
            matched = comparison["work_meter"]["matched"]
            close(matched["work_gap"], delta)
            if matched["clear_rungs_at_work_exit"] != 1 or matched["degree_of_detuning"] != 0:
                raise ValueError("The matched shelf uses a different orbital transition")
            for leg, arriving in (("charge_out_work_in", 1), ("charge_in_work_out", 0)):
                counts = matched["legs"][leg]["joint_cold_slots_and_work_counts"]
                if (len(counts) != 2 or any(type(n) is not int or n < 0 for n in counts)
                        or sum(counts) != SHOTS or counts[arriving] != SHOTS):
                    raise ValueError("Incomplete transfer on the commissioned first-rung pulse")
                pulse_bookings.append(counts[arriving])
            arms = comparison["native_placement"]
            if arms.keys() != controls.keys():
                raise ValueError("Incomplete hold and address controls")
            for name, gap in controls.items():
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
            "matched_transfers_per_separate_booking": pulse_bookings, "receipt_sha256": DIGEST}
