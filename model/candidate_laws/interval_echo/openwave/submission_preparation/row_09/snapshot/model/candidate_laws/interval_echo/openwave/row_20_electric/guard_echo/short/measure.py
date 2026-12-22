"""Joint aperture records, ordinary energy and wave clocks on the short echo."""

import argparse
from hashlib import sha256
import json
from math import atan2, cos, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ....row_09_neutral.critical_emission import apparatus, emitter
from ....row_09_neutral.critical_emission.charge_open_tag import measure as charge
from ....row_09_neutral.critical_emission.link_aperture import measure as release
from ... import experiment, schedule
from .. import energy_audit, recurrence, verify
from . import calendar, parity, validate


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[6]
FRACTION = 0.1
SEED = 98233
GAUGE_WAIT = pi / 64


def evolve(guide, stock, kind, packet_site):
    start = parity.start_covariance(stock, kind, packet_site)
    motion = np.linalg.matrix_power(guide.r, 4 * guide.n)
    return start, motion @ start @ motion.T


def scalar_response(probabilities, degree_word, width=2):
    """Independent reference wait on the actual parent/clock/charge trajectory."""
    # All degree-five dimers keep one double except the affected inside dimer.
    # The opposite amount is on a degree-six dimer with no private phase.
    assert degree_word[-2 * width] == degree_word[-2 * width + 1] == 5
    assert degree_word[-2 * width - 2] == degree_word[-2 * width - 1] == 6
    output = {}
    for row, q in zip(probabilities, charge.SIGNS, strict=True):
        phase = -calendar.REFERENCE * GAUGE_WAIT * (q / 2)
        # Each quadrature uses its own mutually exclusive two-port read.
        fringe = np.array([cos(phase), sin(phase)])
        output[str(q)] = {
            "relative_phase": phase,
            "unconditional_clock_then_ramsey_probabilities": [
                np.outer(row, (1 + k * fringe) / 2).tolist() for k in (1, -1)
            ],
        }
    return output


def arm(guide, stock, degree_word, p, kind, cut, label, cutoff,
        packet_site, preparation_error, analyzer_error):
    length = guide.n
    start, evolved = evolve(stock if cut else guide, stock, kind, packet_site)
    expected_parity = 1 if kind == "sham" else -1
    assert parity.orientation_parity(start) == parity.orientation_parity(evolved) == expected_parity
    vector, bright, light, energies = charge.clock_row(
        guide, label / guide.period, cutoff / guide.period
    )
    clock_analyzer = emitter.absorber(guide, label / guide.period)
    signed_clocks = {
        q: release.frozen_neighbor_clock(2, -q // 2, p.inter, label)
        for q in (-2, 2)
    }
    eps = p.open_error + preparation_error
    cut_end = 2 * abs(atan2(p.g.imag, p.g.real))
    if cut:
        # Removing the first link leaves two extra end phases. The spectral
        # formula is used for the comparator, with the complete flight bounded.
        eps += 4 * length * cut_end
    rows = []
    for sign in (1, -1, None):
        prob, c = (1.0, evolved) if sign is None else emitter.selected_parent(evolved, sign)
        records = np.zeros((3, 2))
        if c is not None:
            records[1, 0] = prob * charge.neutral_tag(c, vector, p.survival)[0]
            for pos, q in ((0, -2), (2, 2)):
                op, _ = signed_clocks[q]
                branch = prob * p.exchange**2 * charge.signed_probe_stock(c, -q // 2)
                hit = np.trace(op @ branch @ op.conj().T).real
                records[pos] = hit, np.trace(branch).real - hit
            records[1, 1] = prob - records.sum()
        assert records.min() > -2e-12
        positive = max(0.0, float(records[1, 0]))
        excluded = sqrt(prob) * (bright + light * (1 - p.survival)) + eps
        vac = parity.vacuum_record(
            guide, kind, c, prob, label, cutoff, clock_analyzer, p.survival, eps, analyzer_error,
        )
        tag = charge.overlap_interval(positive, eps)
        v_lo, v_hi = vac["physically_opened_zero_charge_clock_vacuum_interval"]
        vac["physically_opened_zero_charge_clock_nonvacuum_interval"] = [
            max(0, tag[0] - v_hi), max(0, tag[1] - v_lo)
        ]
        rows.append({
            "parent_read": sign,
            "charge_and_clock_law_per_original": records.tolist(),
            "max_tag_amplitude_difference_from_native_opening": eps,
            "before_opening_light_probability_interval":
                charge.overlap_interval(positive, excluded) if len(energies) else [0, 0],
            "pre_opening_light_absent_tag_upper": excluded**2,
            "native_signed_scalar_read": scalar_response(records, degree_word),
            "complete_postclock_vacuum_record": vac,
        })
    assert abs(sum(sum(map(sum, row["charge_and_clock_law_per_original"])) for row in rows[:2]) - 1) < 2e-12
    if not len(energies):
        assert all(
            row["charge_and_clock_law_per_original"][1][0]
            <= row["pre_opening_light_absent_tag_upper"] for row in rows
        )
    left = np.arange(0, 2 * length, 2)
    exchange_change = -0.5 * (evolved - start)[left, left + 1]
    work = float(exchange_change.sum())
    return {
        "source": kind,
        "source_cut": cut,
        "complete_guide_orientation_parity_at_launch_and_before_aperture": expected_parity,
        "end_exchange_plus_at_launch_and_before_aperture": [
            float((1 + c[-2, -1]) / 2) for c in (start, evolved)
        ],
        "eligible_positive_phase_frequencies": (energies * guide.period / p.period).tolist(),
        "signed_clock_calibrations": {
            str(q): dict(summary, positive_signed_line=summary["positive_signed_line"] *
                         guide.period / p.period)
            for q, (_, summary) in signed_clocks.items()
        },
        "parent_and_aperture_rows": rows,
        "ordinary_exchange_reference_on_unopened_fresh_copies": {
            "parent_energy_change": float(exchange_change[0]),
            "bath_energy_change": float(exchange_change[1:].sum()),
            "net_mean_control_work": work,
            "source_cut_reference": "ideal disconnected branch" if cut else "full connected arm",
        },
    }


def exposure_contrast(flight, cold, disconnected, selector):
    intervals = []
    for i in (0, 2):
        limits = [
            selector(row["parent_and_aperture_rows"][i])
            for row in (flight, cold, disconnected)
        ]
        intervals.append(limits[0][0] - max(limits[1][1], limits[2][1]))
    return intervals


def ordinary_mode(degrees, duty, p, parent):
    inherited = energy_audit.mode_energy(degrees, duty)
    g = apparatus.Guide(len(degrees) // 2, "native" if duty == 1 else "half", 1)
    integral = inherited["elapsed_integral_short_and_echoed_ordering"]
    value = integral / p.period
    return {
        "lowest_phase_frequency": float(g.phi[0] / p.period),
        "ordinary_one_mode_minus_vacuum": value,
        "ordinary_one_mode_to_isolated_parent": integral / parent,
        "isolated_parent_mean_energy": parent / p.period,
        "ordinary_light_cutoff": FRACTION * parent / p.period,
    }


def wave_records(length, p, angles, original):
    a, b = angles
    tape = recurrence.tape(length, a, b)
    error, displacement = recurrence.recurrence_error(tape, a, b)
    wrong = recurrence.recurrence_error(tape, *original)[0]
    assert error < 1e-10 and displacement > 1e-3
    return {
        "period": p.period,
        "all_two_sign_probabilities": tape.tolist(),
        "own_recurrence_error": error,
        "full_duty_recurrence_error": wrong,
        "nonzero_displacement_contrast": displacement,
        "rest_phase_frequency": abs(a - b) / p.period,
        "small_wave_squared_speed": sin(a) * sin(b) / p.period**2 *
        (1 if a == b else abs(a - b) / sin(abs(a - b))),
    }


def run():
    rng = np.random.default_rng(SEED)
    saved = json.loads((charge.SOURCE / "emitter.json").read_bytes())
    panels = {}
    full_angles = None
    for duty in (1, 0.5):
        p = calendar.calibrated(duty)
        parent_phase, angles, physical_checks = validate.check(p)
        bench = experiment.phase_reader(parent_phase, rng, schedule.CYCLES)
        cutoff = FRACTION * (bench["energy"] - bench["simultaneous_error"])
        if full_angles is None:
            full_angles = angles
        runs = {}
        for n in (23, 45):
            board, rails, degrees, pins = calendar.geometry(n)
            prep = parity.source_pulse(board, rails, degrees, pins)
            drive = "native" if duty == 1 else "half"
            guide = apparatus.Guide(n, drive, 1)
            stock = apparatus.Guide(n, drive, 0)
            analyzer = parity.analyzer(guide, rails, degrees, board)
            reservoir = parity.analyzer(stock, rails, degrees, board)
            label = next(x["target"] for x in saved["panels"]
                         if x["dimers"] == n and x["source_link_fraction"] == 0.5)
            label *= schedule.DELTA * (1 + 2 / 65)
            hot, cold, cut, injected = [
                arm(
                    guide, stock, degrees, p, state, shutter, label, cutoff,
                    prep["packet_site"], reservoir["inverse_operator_rounding_allowance"],
                    analyzer["forward_operator_rounding_allowance"],
                )
                for state, shutter in (("parent", False), ("sham", False),
                                       ("parent", True), ("packet", True))
            ]
            excess = exposure_contrast(
                hot, cold, cut, lambda row: row["before_opening_light_probability_interval"]
            )
            one_mode = exposure_contrast(
                hot, cold, cut, lambda row: row["complete_postclock_vacuum_record"][
                    "isolated_single_light_mode_tag_interval"
                ]
            )
            mode = ordinary_mode(degrees, duty, p, parent_phase)
            if duty == 1:
                assert excess[0] > 0 and one_mode[0] > 0
                assert 0 < mode["ordinary_one_mode_minus_vacuum"] < mode["ordinary_light_cutoff"]
                assert len(hot["eligible_positive_phase_frequencies"]) == 1
            else:
                assert not hot["eligible_positive_phase_frequencies"]
                assert mode["ordinary_one_mode_minus_vacuum"] > mode["ordinary_light_cutoff"]
            aperture = release.apertures(board, rails, 2)
            assert all(not set(pin["pointer_ports"]) & set(pins)
                       for pin in aperture["pointer_routes"].values())
            wave = wave_records(n, p, angles, full_angles)
            if duty != 1:
                assert wave["full_duty_recurrence_error"] > 1e-3
            runs[str(n)] = {
                "physical_guide_rails": rails,
                "end_calibration_pin_ports": pins,
                "source_and_injected_packet_pulse": prep,
                "joined_charge_clock_aperture": aperture,
                "terminal_phase_angle": label,
                "terminal_phase_frequency": label / p.period,
                "ordinary_energy": mode,
                "arms": dict(parent=hot, cold=cold, source_cut=cut, injected=injected),
                "pre_opening_light_excess_lower_with_and_without_parent_read": excess,
                "one_mode_light_excess_lower_with_and_without_parent_read": one_mode,
                "physical_terminal_vacuum_analyzer": analyzer,
                "physical_separate_parent_and_cold_reservoir_preparation": reservoir,
                "wave": wave,
            }
        panels[str(duty)] = {
            "physical_bench_full_elapsed_period": p.period,
            "physical_source_link_duration": p.inter,
            "physical_waits_in_main_and_end_pulses": [p.wait, p.tip_wait],
            "actual_return_phase_per_double": atan2(p.g.imag, p.g.real),
            "end_calibration_link_duration": p.tip,
            "calibrated_two_layer_angles": angles,
            "source_clock_counts": bench,
            "direct_native_pulse_and_clock_audit": physical_checks,
            "finite_guide_records": runs,
        }
    paths = (Path(__file__), HERE / "PROTOCOL.md", Path(calendar.__file__),
             Path(parity.__file__), Path(parity.mode_reader.__file__),
             Path(validate.__file__), Path(verify.__file__), Path(energy_audit.__file__),
             Path(charge.__file__), Path(release.__file__), charge.SOURCE / "emitter.json")
    return {
        "scope": "Computed joint observer laws and a seeded isolated parent clock",
        "source_sha256": {p.relative_to(ROOT).as_posix(): sha256(p.read_bytes()).hexdigest()
                          for p in paths},
        "clock_seed": SEED,
        "outcomes": ["frequency_port", "clock_complement"],
        "opening_charge_rows": charge.SIGNS,
        "scalar_phase_wait": GAUGE_WAIT,
        "panels": panels,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "results.json"
    if args.write:
        with path.open("x") as f:
            f.write(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        verify.compare(json.loads(path.read_bytes()), result)
    for name, panels in result["panels"].items():
        for n, row in panels["finite_guide_records"].items():
            energy = row["ordinary_energy"]["ordinary_one_mode_minus_vacuum"]
            cut = row["ordinary_energy"]["ordinary_light_cutoff"]
            excess = row["pre_opening_light_excess_lower_with_and_without_parent_read"][0]
            print(f"{n} dimers, duty {name}: ordinary energy {energy:.9f}, "
                  f"cutoff {cut:.9f}, pre-opening excess lower {excess:.9g}")


if __name__ == "__main__":
    main()
