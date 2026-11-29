"""Momentum-transfer and standing-wave returns with the entire circuit aperture open."""
import argparse
import gzip
import json
import math

import numpy as np

from model.executable_model import carrier
from . import instrument as inst
from .__main__ import HERE, canonical

SEEDS = (612321, 612322)
COMPLEX_ERROR = math.sqrt(2)*inst.EPS


def wave_pairs(size, winding):
    """The standing channels separate symmetry about the midpoint of ports 0 and 1."""
    if not 0 < 2*winding < size:
        raise ValueError("the opposite winding pair is degenerate")
    phase = math.tau*winding*(np.arange(size) - 0.5)/size
    incoming = np.exp(1j*phase)/math.sqrt(size)
    reversed_wave = incoming.conj()
    even = math.sqrt(2/size)*np.cos(phase)
    odd = math.sqrt(2/size)*np.sin(phase)
    return {"forward": (incoming, incoming), "reverse": (incoming, reversed_wave),
            "even": (even, even), "odd": (odd, odd)}


def deliver(state, turns, visits, split=False):
    """The native booking turns the two addressed excitation levels. Every other level holds."""
    result = state.astype(complex, copy=True)
    result[:2] *= turns**visits
    if split:
        # Changed law V = I + (exp(i n gamma/2)-1) P_odd on the core pair.
        odd = (result[0] - result[1])/2
        kick = np.expm1(0.5j*visits*np.angle(turns[0]))
        result[:2] += np.array([odd, -odd])*kick
    return result


def comparison(rng, launch, receive, turns, visits, split=False):
    overlap = np.vdot(receive, deliver(launch, turns, visits, split))
    banks = [inst.draw(rng, [(1 + x)/2, (1 - x)/2, 0]) for x in (overlap.real, overlap.imag)]
    z = complex(*((b[0] - b[1])/sum(b) for b in banks))
    return banks, z


def mask_element(counts, launch, receive):
    n = len(launch)
    marks = np.asarray(counts, dtype=np.int64)[:, :2].sum(axis=1)
    factors = n*receive.conj()*launch
    trials = sum(map(sum, counts))
    mask = np.dot(marks, factors)/trials
    return complex(mask), float(np.max(np.abs(factors))*COMPLEX_ERROR)


def infer(signal, mask, mask_error, reference_phase, visits):
    """Joint disks for the blank-subtracted return, independently surveyed mask and bare clock."""
    if abs(mask) <= mask_error:
        return {"status": "dark_or_unresolved"}
    value = signal/mask
    radius = (2*COMPLEX_ERROR + abs(value)*mask_error)/(abs(mask) - mask_error)
    phase = visits*sum(reference_phase)/2
    ref = np.expm1(1j*phase)
    ref_error = visits*(reference_phase[1] - reference_phase[0])/2
    distance = abs(value - ref)
    difference = [max(0, distance - radius - ref_error)/(abs(ref) + ref_error),
                  (distance + radius + ref_error)/(abs(ref) - ref_error)]
    return {"status": "measurable", "vertex_xy": [value.real, value.imag], "vertex_error": radius,
            "fixed_phase_compatible": distance <= radius + ref_error, "fractional_change_99": difference}


def summarize(rows):
    result = {}
    for label in ("all", "core_window"):
        scope = rows if label == "all" else [r for r in rows if r["kR_99"][0] >= 0.5 and r["kR_99"][1] <= 2]
        out = {}
        for kind in ("native", "changed_split"):
            arms = [(r["process"], r[kind]["coefficient"]) for r in scope if kind in r]
            detected = [a for _, a in arms if a["status"] == "measurable"]
            tightly = [a for a in detected if a["fractional_change_99"][1] < 0.1]
            out[kind] = {"settings": len(arms), "measurable": len(detected),
                         "fixed_phase_compatible": sum(a["fixed_phase_compatible"] for a in detected),
                         "ten_percent_change_excluded": len(tightly),
                         "ten_percent_change_resolved": sum(a["fractional_change_99"][0] > 0.1 for a in detected)}
            if detected:
                out[kind]["largest_change_upper_bound"] = max(a["fractional_change_99"][1] for a in detected)
        result[label] = out
    return result


def measure_momenta():
    runs = []
    boards = [carrier.cell(), *(carrier.federation(i) for i in range(3))]
    native = inst.service(inst.ACTIVE, inst.ARMS["native"])
    turns = inst.optical_word(native)
    idle = inst.optical_word(inst.service(0, inst.ARMS["native"]))
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        booking = inst.commissioning(rng)
        if not booking["armed"]:
            raise ArithmeticError("no usable public booking in the commissioning window")
        calibration = {}
        for visits in (1, 3):
            local = tuple(np.linalg.matrix_power(op, visits) for op in native)
            calibration[str(visits)] = {"clock": inst.hand(rng, local, 1), "probe": inst.hand(rng, local, 0)}
        bare = calibration["1"]["probe"]["angle"]
        for channel in ("clock", "probe"):
            one = calibration["1"][channel]["angle"]
            triple = calibration["3"][channel]["angle"]
            if not (max(3*one[0], triple[0]) <= min(3*one[1], triple[1]) < math.pi):
                raise ArithmeticError("local three-visit clock misses its one-visit prediction")
        panels = []
        for board in boards:
            route = inst.circuit(board)
            size = len(route)
            mask = inst.localized_core(rng, size)
            total_mask = inst.full_board_core(rng, board)
            rows, waves = [], []
            for m in range(1, (size + 1)//2):
                incident = inst.cutoff_meter(rng, size, m)
                transfer = inst.cutoff_meter(rng, size, 2*m)
                incident_kR, transfer_kR = [[meter["k_99"][k]*total_mask["radius_99"][k] for k in (0, 1)]
                                             for meter in (incident, transfer)]
                waves.append({"winding": m, "incident_meter": incident, "reversal_meter": transfer,
                              "incident_kR_99": incident_kR, "reversal_kR_99": transfer_kR})
                for process, (s, h) in wave_pairs(size, m).items():
                    f, eb = mask_element(mask["site_by_spin"], s, h)
                    for n in (1, 3):
                        null, b = comparison(rng, s, h, idle, n)
                        raw = {"winding": m, "process": process, "visits": n,
                               "kR_99": incident_kR if process == "forward" else transfer_kR,
                               "mask_xy": [f.real, f.imag], "mask_error": eb, "blank": null}
                        for arm in ("native", "changed_split"):
                            if arm == "changed_split" and process not in ("even", "odd"):
                                continue
                            bank, a = comparison(rng, s, h, turns, n, split=arm == "changed_split")
                            read = infer(a - b, f, eb, bare, n)
                            if arm == "native" and read.get("fixed_phase_compatible") is False:
                                raise ArithmeticError("amputated native return excludes the independently read phase")
                            raw[arm] = {"returned": bank, "coefficient": read}
                        rows.append(raw)
            panels.append({"cells": board.cells, "route": list(route), "circuit_mask": mask, "full_mask": total_mask,
                           "transfer": waves, "records": rows, "summary": summarize(rows)})
        runs.append({"seed": seed, "commissioning": booking, "local_hands": calibration, "boards": panels})
    return runs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--check", action="store_true")
    modes.add_argument("--write", action="store_true")
    args = parser.parse_args()
    runs = canonical(measure_momenta())
    data = (json.dumps(runs, separators=(",", ":"), allow_nan=False) + "\n").encode()
    summary = [{"seed": run["seed"], "local_hands": run["local_hands"],
                "boards": [{key: panel[key] for key in ("cells", "summary")} for panel in run["boards"]]}
               for run in runs]
    text = (json.dumps(summary, indent=2, allow_nan=False) + "\n").encode()
    numbers, report = HERE/"momentum_counts.json.gz", HERE/"momentum_results.json"
    if args.write:
        numbers.write_bytes(gzip.compress(data, compresslevel=6, mtime=0))
        report.write_bytes(text)
    elif args.check and (gzip.decompress(numbers.read_bytes()) != data or report.read_bytes() != text):
        raise SystemExit("fixed-aperture cycle or acquisition differs from its receipt")
    for lab in summary:
        for board in lab["boards"]:
            print(lab["seed"], board["cells"], board["summary"]["core_window"]["native"])


if __name__ == "__main__":
    main()
