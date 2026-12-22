"""Scale-dependent response and held returns with a separate clock and core meter."""
import math

import numpy as np

from model.executable_model import carrier
from . import instrument as inst


def effective(returned, error, ell, width):
    """Undo the retained blank propagation from the calibration source and propagate its disk."""
    if abs(returned) <= error:
        return None
    center = width * (returned - 1) / (ell * returned)
    radius = width * error / (ell * abs(returned) * (abs(returned) - error))
    return center, radius


def predict(vertex, ell, occupancy, width):
    if vertex is None:
        return None
    value, error = vertex
    den = width - ell * value
    margin = abs(den) - ell * error
    if margin <= 0:
        return None
    center = 1 + occupancy * value / den
    radius = occupancy * width * error / (abs(den) * margin)
    return center, radius


def assess(prediction, read):
    if prediction is None:
        return {"resolved": False}
    miss = abs(prediction[0] - read[0])
    allowance = prediction[1] + read[1]
    return {"resolved": True, "miss": float(miss), "allowance": float(allowance),
            "compatible": bool(miss <= allowance)}


def strength(vertex, clock):
    if vertex is None:
        return None
    val, err = vertex
    return [max(0., abs(val) - err) / clock[1], (abs(val) + err) / clock[0]]


def band_from_bare(bare, ell, width):
    # Convert the independently measured bare phase into a disk for its dressed coefficient.
    ang = sum(bare) / 2
    d = np.exp(1j * ang) - 1
    dd = (bare[1] - bare[0]) / 2
    den = width - (1 - ell) * d
    margin = abs(den) - (1 - ell) * dd
    if margin <= 0:
        return None
    return width * d / den, width**2 * dd / (abs(den) * margin)


def crossing(initial, current):
    if initial is None or not initial[0] or current is None:
        return "unresolved"
    lo, hi = current[0] / initial[1], current[1] / initial[0]
    if lo > 1.1 or hi < 0.9:
        return "above"
    if lo > 0.9 and hi < 1.1:
        return "below"
    return "unresolved"


def record_arm(rng, optics, calibration, chart, linewidth, parity, precision=False):
    duration = calibration["clock"]["angle"]
    survival = math.exp(-linewidth * sum(duration) / 2)
    width = 1 / survival - 1
    rows = []
    lowest = None
    initial = None
    for shell in range(len(chart["kR_99"])):
        ell, cal_weights = inst.spatial_probe(chart["size"], shell, parity, held=False)
        if not ell:
            rows.append({"shell": shell, "calibration_admission": 0, "threshold": "no_mode"})
            continue
        if abs(float(sum(cal_weights)) - ell) > 1e-12:
            raise ArithmeticError("the parity impulse does not select the declared scalar channel")
        blocks = min(4096, max(1, math.ceil((0.0015 / ell)**2))) if precision else 1
        calibration_tape = inst.pulse(rng, cal_weights, optics, survival, ell, blocks)
        cal = inst.overlap_read(calibration_tape, survival)
        fitted = effective(*cal, ell, width)
        reading = strength(fitted, duration)
        first = initial is None
        if first:
            initial, lowest = reading, fitted
        info = {"shell": shell, "calibration_admission": ell, "calibration": calibration_tape,
                "strength_99": reading,
                "threshold": "baseline" if first else crossing(initial, reading)}
        if precision:
            info["calibration_blocks"] = blocks
        accept, held_weights = inst.spatial_probe(chart["size"], shell, parity, held=True)
        info["held_admission"] = accept
        if accept:
            held_tape = inst.pulse(rng, held_weights, optics, survival, accept)
            held = inst.overlap_read(held_tape, survival)
            x = sum(held_weights)
            matched = assess(predict(fitted, ell, x, width), held)
            frozen = assess(predict(lowest, ell, x, width), held)
            predicted = assess(predict(band_from_bare(calibration["probe"]["angle"], ell, width), ell, x, width), held)
            if not (matched["resolved"] and matched["compatible"] and predicted["resolved"] and predicted["compatible"]):
                raise ArithmeticError("held return misses a resolved matched or fixed-native-defect forecast")
            info.update({"held": held_tape, "held_core_weight": x, "matched": matched,
                         "frozen": frozen, "one_bare_phase": predicted})
        rows.append(info)
    above = next((r for r in rows if r["threshold"] == "above"), None)
    bracket = None
    held = [r for r in rows if "held" in r]
    if above:
        # The baseline is the reference itself even if its magnitude has considerable uncertainty.
        lower = max(r["shell"] for r in rows[:above["shell"]] if r["threshold"] in ("baseline", "below"))
        bracket = [chart["kR_99"][lower][0], chart["kR_99"][above["shell"]][1]]
    return {"linewidth_per_clock_radian": linewidth, "survival": survival, "parity": parity,
            "rows": rows, "summary": {
                "first_crossing_kR_99": bracket,
                "unresolved_shells": sum(r["threshold"] == "unresolved" for r in rows),
                "held": len(held),
                "matched_compatible": sum(r["matched"]["compatible"] for r in held),
                "bare_compatible": sum(r["one_bare_phase"]["compatible"] for r in held),
                "frozen_rejected": sum(r["frozen"].get("compatible") is False for r in held),
                "frozen_unresolved": sum(not r["frozen"]["resolved"] for r in held)}}


def measure():
    carriers = [carrier.cell(), *(carrier.federation(i) for i in range(3))]
    routes = [inst.circuit(b) for b in carriers]
    labs = []
    for seed in (612301, 612302):
        rng = np.random.default_rng(seed)
        booking = inst.commissioning(rng)
        if not booking["armed"]:
            raise ArithmeticError("no active booking within 32 attempts")
        by_arm = {}
        optics = {}
        for label, factors in inst.ARMS.items():
            ops = inst.service(inst.ACTIVE, factors)
            clock, probe = (inst.hand(rng, ops, sector) for sector in (1, 0))
            tau, gamma = clock["angle"], probe["angle"]
            by_arm[label] = {"clock": clock, "probe": probe, "bare_phase_per_clock_99": [gamma[0]/tau[1], gamma[1]/tau[0]]}
            optics[label] = inst.optical_word(ops)
        boards = []
        for n_cells, route in zip((1, 20, 80, 320), routes, strict=True):
            size = len(route)
            core = inst.localized_core(rng, size)
            shell_reads = [inst.cutoff_meter(rng, size, m) for m in range(size//2 + 1)]
            chart = {"size": size, "cells": n_cells, "ports": list(route),
                     "core": core, "shell_meters": shell_reads,
                     "kR_99": [[s["k_99"][i] * core["radius_99"][i] for i in (0, 1)] for s in shell_reads]}
            equal = inst.optical_word(inst.service(0, inst.ARMS["native"]))
            core_source, weights = inst.spatial_probe(size, size//2, 1, held=False)
            blank = inst.pulse(rng, weights, equal, 0.7, core_source)
            read, err = inst.overlap_read(blank, 0.7)
            if abs(read - 1) > err:
                raise ArithmeticError("a zero booking gave a resolved scattering signal")
            scans = {}
            for arm in inst.ARMS:
                scans[arm] = [record_arm(rng, optics[arm], by_arm[arm], chart, width, parity)
                              for width in (1., 2.) for parity in (1, -1)]
            boards.append({"chart": chart, "equal_marks_zero_setting": blank, "scans": scans})
        labs.append({"seed": seed, "booking": booking, "calibration": by_arm, "boards": boards})
    # Follow-up registered after the broad odd intervals in the original independent pair.
    for lab, seed in zip(labs, (612311, 612312), strict=True):
        rng = np.random.default_rng(seed)
        booking = inst.commissioning(rng)
        if not booking["armed"]:
            raise ArithmeticError("uncommissioned follow-up source")
        native = inst.service(inst.ACTIVE, inst.ARMS["native"])
        cal = {"clock": inst.hand(rng, native, 1), "probe": inst.hand(rng, native, 0)}
        size = len(routes[-1])
        core = inst.localized_core(rng, size)
        meters = [inst.cutoff_meter(rng, size, m) for m in range(size//2 + 1)]
        chart = {"size": size, "cells": 320, "ports": list(routes[-1]), "core": core,
                 "shell_meters": meters, "kR_99": [
                     [s["k_99"][i] * core["radius_99"][i] for i in (0, 1)] for s in meters]}
        scans = [record_arm(rng, inst.optical_word(native), cal, chart, width, -1, precision=True)
                 for width in (1., 2.)]
        lab["odd_precision"] = {"seed": seed, "booking": booking, "calibration": cal,
                                "chart": chart, "scans": scans}
        # An independent uniform scan includes every off-circuit port of the actual material.
        for board, graph in zip(lab["boards"], carriers, strict=True):
            board["full_board_core"] = inst.full_board_core(rng, graph)
        lab["odd_precision"]["full_board_core"] = inst.full_board_core(rng, carriers[-1])
    return labs
