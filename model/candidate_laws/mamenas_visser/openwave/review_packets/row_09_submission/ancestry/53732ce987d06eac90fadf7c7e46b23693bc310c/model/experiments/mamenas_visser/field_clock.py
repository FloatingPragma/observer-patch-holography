"""Time the protected Interval Echo scalar with a Mamenas-Visser phase hand."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from model.candidate_laws.mamenas_visser.candidate import CONTRAST_RANGE, seam_kraus
from model.executable_model import EMITTER_SEAM
from model.experiments.seam_program.blind_chart import terminal
from model.experiments.seam_program.clocked_apparatus import clock_laws, patches
from model.experiments.seam_program.clocked_field import eigenphase, scalar_kernel
from model.experiments.seam_program.clocked_pins import verify_sources
from model.experiments.seam_program.clocked_run import HERE, step_columns
from model.experiments.seam_program.compiler import Compiler

from .__main__ import read
from .clock_bridge import follow_bits, phase_probe

EDGE = EMITTER_SEAM["cell"]
FIELD_SHOTS = 2_000_000
PHASE_SHOTS = 16_000_000
MESH_SIZES = (16, 32, 64, 128)
MODES = ((1, 0, 0, 0), (1, -1, 2, 1), (0, 0, 0, -2))


def phase_records(contrast, ticks, rng):
    _, _, detectors, step = phase_probe(EDGE, contrast)
    readings = follow_bits(seam_kraus(EDGE, contrast), [1] * ticks,
                           detectors[0], detectors, step)
    counts = [read(rng, PHASE_SHOTS, round(p, 14)) for p in readings]
    cos_phase, sin_phase = [2 * data["yes"] / PHASE_SHOTS - 1 for data in counts]
    return {"quadratures": counts, "angle": float(np.arctan2(sin_phase, cos_phase))}


def native_field(rng):
    verify_sources()
    spec = json.loads((HERE / "clocked_protocol.json").read_text())["fixture"]
    host, data, _, front, bank = patches(spec["level"])
    stops, clock = clock_laws(host, front, bank, spec)
    compiler = Compiler(data, spec["marker"], spec["shape"])
    word = compiler.build("nominal")
    step_columns(compiler, word)
    step = compiler.columns(word)[compiler.slots]
    shape = tuple(spec["shape"])
    sites = list(np.ndindex(shape[:3]))
    orders = spec["private_orders"]
    waves = np.column_stack([np.repeat(np.exp(2j * np.pi * s * np.arange(shape[3]) / shape[3]), 8)
                             / np.sqrt(8 * shape[3]) for s in orders])
    state = np.zeros((len(compiler.slots), len(orders)), dtype=complex)
    state[:len(waves)] = waves
    waits = np.arange(stops.shape[1])
    panels = []
    for period in waits:
        routed = state.reshape(len(sites), len(waves), len(orders))
        panels.append(abs(np.einsum("wk,swk->ks", waves.conj(), routed))**2)
        if period < waits[-1]:
            state = step @ state
    panels = np.asarray(panels)
    prediction = np.array([[abs(scalar_kernel(shape, s, site, waits))**2 for site in sites]
                           for s in orders]).transpose(2, 0, 1)
    if np.max(abs(panels - prediction)) > 1e-10:
        raise ArithmeticError("the programmed scalar and the independent kernel disagree")

    anchor = phase_records(np.sqrt(2 / 3), 1, rng)
    rows = []
    for ticks in spec["thresholds"][1:]:
        every_opportunity = stops[ticks]
        on_accepted = np.zeros_like(every_opportunity)
        on_accepted[2 * ticks] = every_opportunity.sum()
        old = terminal(panels, every_opportunity)
        synced = terminal(panels, on_accepted)
        phase = phase_records(np.sqrt(2 / 3), ticks, rng)
        decoded = float(phase["angle"] / anchor["angle"])

        def count(distributions):
            return [rng.multinomial(FIELD_SHOTS, row / row.sum()).tolist() for row in distributions]

        rows.append({
            "accepted_counter": ticks, "phase_ticks": decoded, "phase": phase,
            "field_opportunities_probability": every_opportunity.tolist(),
            "synchronized_periods_if_stopped": 2 * ticks,
            "every_opportunity_counts": count(old),
            "on_accepted_counts": count(synced),
            "largest_probability_shift": round(float(np.max(abs(old - synced))), 12),
        })
    return {
        "cells": host.cells, "shape": shape, "private_orders": orders,
        "matched_sites_then_unmatched_and_timeout": sites,
        "local_publication_trace": clock["sampled_bits_and_counts"],
        "source_scope": "Conditional on a prepared protected equal-coin packet",
        "phase_one_tick_calibration": anchor, "stopping_reads": rows,
    }


def refined_field(rng, angle_error):
    rows = []
    for size in MESH_SIZES:
        h = 1 / size
        ticks = size // 2
        # One phase radian per chosen chart time unit, using the same fixed-angle law.
        contrast = brentq(lambda s: phase_probe(EDGE, s)[3] - 2 * h, *CONTRAST_RANGE, xtol=1e-14)
        calibration = phase_records(contrast, ticks // 2, rng)
        terminal_read = phase_records(contrast, ticks, rng)
        cal_angle, terminal_angle = calibration["angle"], terminal_read["angle"]
        time = 0.5 * terminal_angle / cal_angle
        low = 0.5 * (terminal_angle - angle_error) / (cal_angle + angle_error)
        high = 0.5 * (terminal_angle + angle_error) / (cal_angle - angle_error)

        modes = []
        for mode in MODES:
            momentum = 2 * np.pi * np.array(mode)
            omega = np.linalg.norm(momentum) / 2
            micro = eigenphase(h * momentum)
            z = np.exp(2j * micro)
            target = np.cos(omega)**2
            synced = np.cos(size * micro)**2
            free_running = (1 + ((z / (2 - z))**ticks).real) / 2
            spatial_budget = (h * omega)**3 * size / 4
            clock_budget = omega * max(time - low, high - time)
            modes.append({
                "fourier_indices": mode, "continuum_at_one": float(target),
                "continuum_from_phase_read": float(np.cos(omega * time)**2),
                "phase_read_probability_allowance": float(clock_budget),
                "discrete_spatial_allowance": float(spatial_budget),
                "synchronized_detector": read(rng, FIELD_SHOTS, synced),
                "every_opportunity_detector": read(rng, FIELD_SHOTS, free_running),
                "synchronized_error": float(abs(synced - target)),
                "every_opportunity_error": float(abs(free_running - target)),
            })
        rows.append({
            "size": size, "booked_squared_contrast": contrast**2, "accepted_counter": ticks,
            "phase_radians_per_tick": phase_probe(EDGE, contrast)[3],
            "phase_calibration_at_half": calibration, "unlabelled_phase_read": terminal_read,
            "inferred_chart_time": time, "chart_time_interval": [low, high], "mode_reads": modes,
        })
    return rows


def run():
    rng = np.random.default_rng(76143)
    # The two quadratures at each of eight calibration/hold times give 16 tests.
    epsilon = np.sqrt(np.log(2 * 16 / 0.01) / (2 * PHASE_SHOTS))
    angle_error = float(np.arcsin(2 * np.sqrt(2) * epsilon))
    return {
        "schema": "oph.n4_register.field_clock.v1", "seed": 76143,
        "field_shots": FIELD_SHOTS, "phase_shots": PHASE_SHOTS,
        "phase_angle_allowance_joint_99pct": angle_error,
        "compiled_cell_experiment": native_field(rng),
        "analytic_refinements": refined_field(rng, angle_error),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    receipt = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(receipt, encoding="utf-8")
    else:
        print(receipt, end="")


if __name__ == "__main__":
    main()
