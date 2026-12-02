"""Transfer a cold placement-clock measurement to the retained collision's input."""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as law
from ...observer_atlas.smart_batch.records import radius
from ...row_02.singleton_removal.measure import instrument
from ..observer_time.__main__ import EDGE, SETTING, registered_generator
from ..particle_hole.__main__ import SOURCE, branches, references
from .order_information import visibility_bound


ATOL = 3e-12
RECEIPT_SHA256 = "c9374563b7fcb6c16cbd0e8c83a35dff02678a85abb54a6b43f8308988a0542a"
SOURCES = ("13/185/1", "13/1642/1")
RECEIPT = Path(__file__).resolve().parents[2] / "row_02/charge_sector_floor/records.json.gz"
DWELL = 1.25
PULSE = 2.
SHOTS = 2**20


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=ATOL, equal_nan=False)


def balance_floor(gap, width, wrong_even=0., wrong_odd=0.):
    """Lower bound on the larger of the two absolute mean-balance errors."""
    if not math.isfinite(gap) or not math.isfinite(width) or width < 0:
        raise ValueError("A finite gap and a finite nonnegative energy range are required")
    visibility = visibility_bound(wrong_even, wrong_odd)
    return max(0., (abs(gap) - width * visibility) / 2)


def cold_calibration():
    if SOURCE != EDGE or EDGE != (0, 1) or law.CONTRAST_RANGE[1] != SETTING:
        raise ValueError("The cold work clock and collision require the same directed contact and setting")
    # This is the sector clock actually consumed by the cold-placement apparatus.
    rails, turns = instrument(EDGE, "native")
    generator = registered_generator()
    close(expm(-1j*generator), turns[1])
    hold = expm(-1j*DWELL*generator)
    clear = np.pad(rails[0][0][:, 0], (0, 3))
    marked = np.pad(rails[1][0][:, 0], (3, 0))
    slots = np.column_stack((np.kron(marked, clear), np.kron(clear, marked)))
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    modes, _, _ = references()
    # Each archived double herald prepares a rank-one stock in the registered
    # generator frame. A change of eigenvector phase is immaterial.
    ordered = np.kron(modes[1][:, 0], modes[0][:, 0])
    reversed_pair = np.kron(modes[0][:, 0], modes[1][:, 0])
    for archived, target in zip(slots.T, (ordered, reversed_pair), strict=True):
        close(np.outer(archived, archived.conj()), np.outer(target, target.conj()))
    restricted_swap = slots.conj().T @ swap @ slots
    close(restricted_swap, [[0, 1], [1, 0]])
    identity = np.eye(6)
    left = np.kron(generator, identity)
    right = np.kron(identity, generator)
    one = np.kron(hold, identity)
    two = np.kron(identity, hold)
    contrasts = {}
    by_sign = branches(SOURCE)
    for name, energy, flight in (("source_held", left, one), ("return_held", right, two),
                                 ("both_held", left + right, one @ two)):
        energy_code = slots.conj().T @ energy @ slots
        gap = float((energy_code[0, 0] - energy_code[1, 1]).real)
        residuals = []
        for sign, turn, ks in zip((1, -1), turns, by_sign, strict=True):
            wave = np.kron(turn, turn) @ (np.eye(36) + sign * swap) @ ordered / 2
            amps = slots.conj().T @ flight @ wave
            fringe = sign * 2 * amps[0].conj() * amps[1] / np.vdot(wave, wave).real
            close(fringe, np.exp(1j * DWELL * gap))
            # The archived fringe delays the address reading. The retained
            # collision instead commits both sectors before a continuation.
            committed = [slots.conj().T @ flight @ k @ ordered for k in ks]
            close(sum(v[0].conj() * v[1] for v in committed), 0)
            # Enlarge the after-meter to the whole sign dilation. On this
            # two-dimensional input even this optimal output cannot do better.
            v = np.vstack([k @ slots for k in ks])
            parity = (np.eye(2) + sign * restricted_swap) / 2
            close(v.conj().T @ v, parity)
            residual = np.linalg.norm(v @ energy_code @ parity - v @ energy_code, ord=2)
            close(residual, abs(gap)/2)
            residuals.append(float(residual))
        contrasts[name] = {"placement_gap": gap, "optimal_flux_defect_per_sign": residuals}
    spacing_difference = rails[0][1] - rails[1][1]
    close(contrasts["source_held"]["placement_gap"], spacing_difference)
    close(contrasts["return_held"]["placement_gap"], -spacing_difference)
    close(contrasts["both_held"]["placement_gap"], 0)
    return contrasts, [spacing for _, spacing in rails]


def valid_counts(values, length, *, partition):
    if (len(values) != length or any(type(v) is not int or not 0 <= v <= SHOTS for v in values)
            or (partition and sum(values) != SHOTS)):
        raise ValueError("Invalid original-start counts")
    return values


def cold_herald(herald):
    order = ["mark_fail_clear_fail", "mark_fail_clear_pass", "mark_pass_clear_fail", "mark_pass_clear_pass"]
    if herald["herald_order"] != order:
        raise ValueError("The four cold herald outcomes have the wrong labels or order")
    enrollment = valid_counts(herald["hits"], 4, partition=True)
    if enrollment[-1] == 0:
        raise ValueError("No cold preparation passed both heralds")
    return enrollment


def check_sign_hits(hits):
    plus, _ = valid_counts(hits, 2, partition=True)
    if abs(plus / SHOTS - 0.5) > radius(SHOTS):
        raise ValueError("The initial sign counts disagree with a fair native sign")


def read_phase(record, gap, dwell=DWELL):
    if not math.isfinite(dwell) or dwell <= 0:
        raise ValueError("The clock requires a finite positive exposure")
    if gap is not None and (not math.isfinite(gap) or abs(dwell * gap) >= math.pi):
        raise ValueError("The supplied gap must lie on the principal clock branch")
    hits = valid_counts(record["quadrature_hits"], 2, partition=False)
    axes = 2*np.array(hits) / SHOTS - 1
    # Each archived Bernoulli probability was rounded to 13 decimals before
    # drawing. Allow another 2e-13 in its signed (twice-probability) reading.
    error = 2*radius(SHOTS) + 2e-13
    expected = 0j if gap is None else np.exp(1j * dwell * gap)
    if np.max(abs(axes - (expected.real, expected.imag))) > error:
        raise ValueError("Independent count quadratures disagree with the source clock")
    if gap is None:
        return None
    disk = math.sqrt(2)*error
    if np.linalg.norm(axes) <= disk:
        raise ValueError("The count bank cannot resolve a signed phase")
    center = math.atan2(axes[1], axes[0]) / dwell
    half_width = math.asin(disk / np.linalg.norm(axes)) / dwell
    if (abs(center) + half_width)*dwell >= math.pi:
        raise ValueError("The cold phase interval crosses the principal clock branch")
    return [center - half_width, center + half_width]


def rung_clocks(banks, spacings):
    """Two independent adjacent lines per sector, each exposed for one unit."""
    intervals = []
    for bank, spacing in zip(banks, spacings, strict=True):
        if len(bank["lines"]) != 2:
            raise ValueError("Both adjacent rung clocks are required")
        intervals.append([read_phase(line, spacing, 1.) for line in bank["lines"]])
    return intervals


def work_controls(meters, spacings):
    """Read the real two-level control, including its drive and reverse leg."""
    if set(meters) != {"matched", "upper_clear"}:
        raise ValueError("Both reference shelf spacings are required")
    controls = {}
    drive_scale = math.pi / (2 * PULSE)
    for name, entry in meters.items():
        lift = 1 if name == "matched" else 2
        if type(entry["clear_rungs_at_work_exit"]) is not int or entry["clear_rungs_at_work_exit"] != lift:
            raise ValueError("Wrong shelf exit rung")
        shelf_gap = lift * spacings[0] - spacings[1]
        close(entry["work_gap"], shelf_gap)
        detuning = shelf_gap - (spacings[0] - spacings[1])
        close(entry["degree_of_detuning"], detuning)
        # Off-diagonal transition probability for the registered square pulse
        # on [[0, drive_scale], [drive_scale, detuning]], in either direction.
        frequency = math.hypot(drive_scale, detuning / 2)
        transfer = (drive_scale * math.sin(PULSE * frequency) / frequency)**2
        legs = {}
        for label, outgoing in (("charge_out_work_in", 1), ("charge_in_work_out", 0)):
            leg = entry["legs"][label]
            bins = valid_counts(leg["joint_cold_slots_and_work_counts"], 2, partition=True)
            rate = bins[outgoing] / SHOTS
            if abs(rate - transfer) > radius(SHOTS):
                raise ValueError("The observed transfer disagrees with the shelf pulse")
            [hits] = valid_counts([leg["switching_work"]["hits"]], 1, partition=False)
            drive = drive_scale * (2 * hits / SHOTS - 1)
            close(drive, leg["switching_work"]["reading"])
            predicted_drive = (2 * outgoing - 1) * rate * detuning
            if abs(drive - predicted_drive) > (2 * drive_scale + abs(detuning)) * radius(SHOTS):
                raise ValueError("Metered switch work does not account for the detuned transfer")
            if (rate == 1) != (name == "matched"):
                raise ValueError("The matched and detuned shelf controls coincide")
            legs[label] = {"joint_counts": bins, "switching_work": drive}
        returned = valid_counts(entry["reverse_complete_cycle"], 2, partition=True)
        if returned[1]:
            raise ValueError("The supplied pulse and reverse failed to refund the shelf")
        controls[name] = {"legs": legs, "cycle_counts": returned}
    return controls


def run():
    calibration, spacings = cold_calibration()
    raw = RECEIPT.read_bytes()
    if hashlib.sha256(raw).hexdigest() != RECEIPT_SHA256:
        raise ValueError("Cold placement receipt has a different content digest")
    archive = json.loads(gzip.decompress(raw))
    if (archive["starts_per_counter"] != SHOTS or archive["dwell_exposure"] != DWELL or archive["pulse_exposure"] != PULSE
            or tuple(archive["sources"]) != SOURCES or len(archive["stations"]) != 2):
        raise ValueError("Unexpected clock, stations or scope of the cold placement experiment")
    stations, floors = [], []
    for lab in archive["stations"]:
        native_shelf = valid_counts(lab["native_only_charge_move_and_work_raise"], 4, partition=True)
        if sum(native_shelf[2:]) or not all(native_shelf[:2]):
            raise ValueError("The native placement-only control or work shelf changed")
        observed = {}
        for source, herald, clocks in zip(SOURCES, lab["held_cold_heralds"], lab["native_source_clocks"], strict=True):
            enrollment = cold_herald(herald)
            case = lab["comparisons"][source]
            arms = case["native_placement"]
            holds = {"spectator_clear":"source_held", "spectator_marked":"source_held",
                     "return_held":"return_held", "both_held":"both_held", "intermediate_address":None}
            if arms.keys() != holds.keys():
                raise ValueError("Missing or additional archived hold")
            intervals = {}
            for name, held in holds.items():
                arm = arms[name]
                check_sign_hits(arm["initial_sign_hits"])
                gap = None if held is None else calibration[held]["placement_gap"]
                readings = [read_phase(r, gap) for r in arm["held_phase_by_sign"]]
                if len(readings) != 2:
                    raise ValueError("Missing a retained sign")
                intervals[name] = readings
                if held in ("source_held", "return_held"):
                    for lo, hi in readings:
                        floors.append(max(lo, -hi, 0.)/2)
            observed[source] = {"cold_herald_counts": enrollment, "intervals": intervals,
                                "independent_rung_intervals": rung_clocks(clocks, spacings),
                                "supplied_work_pulse": work_controls(case["work_meter"], spacings)}
        stations.append({"native_placement_and_shelf_counts": native_shelf, "sources": observed,
                         "shelf_rung_intervals": rung_clocks(lab["work_reference_clocks"], spacings)})
    return {"receipt_sha256": RECEIPT_SHA256, "shots_per_separate_counter": SHOTS,
            "dwell_in_native_exposures": DWELL, "input_order": ["marked clear", "clear marked"],
            "calibration": calibration, "stations": stations,
            "simultaneous_99_one_end_residual_floor": min(floors)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="include archived controls and sign intervals")
    args = parser.parse_args()
    result = run()
    if not args.full:
        del result["stations"]
    print(json.dumps(result, indent=2, allow_nan=False))
