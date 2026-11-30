"""Several material records on one free flight of the spectroscopy source."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt

import numpy as np
from scipy.linalg import eigh

from model.executable_model import federation
from tools.strict_json import load
from . import transfer_clock
from .donor_release import BENCHMARK, SHOTS, commissioning_failure, witness_floor
from .donor_release_checked import clock_outcomes
from .experiment import HERE
from .graph import DONOR, History, donor_selection
from .local import check_local, require
from .native_booth import codes
from .phase_reader import effects
from .source import edge, install, triangles


TIMES = (1, 7, 37, 150)
TOL = 2e-10


def geometry(level, choices=None):
    board = federation(level)
    heads, operations = install(board, triangles(board)[0])
    tree = History(board, heads)
    if choices is None:
        choices = donor_selection(tree)["choices"]
    # Each allowed native hop reverses precisely one written coin. Compare it
    # with its installed orientation. Both controls address the same parent.
    p, a = choices[0]["paths"][0][-2:]
    _, b = choices[0]["paths"][1][-2:]
    seams = [edge(p, tip) for tip in (a, b)]
    bits = np.array([[s in {edge(v, w) for v, w in zip(path, path[1:])}
                      for s in seams] for path in tree.paths], dtype=int)
    words = bits[:, 0] + 2 * bits[:, 1]
    parity = bits[:, 0] ^ bits[:, 1]
    require(len(choices) == 2, "the donor must supply both analyzer columns")
    for choice in choices:
        paths = [tuple(path) for path in choice["paths"]]
        require([edge(*path[-2:]) for path in paths] == seams, "different local booth")
        i, j = (tree.index[path] for path in paths)
        dark = np.zeros(len(words), dtype=int)
        dark[i], dark[j] = 1, -1
        np.testing.assert_array_equal(tree.twice_scaled @ dark, dark)
        np.testing.assert_array_equal(parity * dark, dark)
        require(words[i] != words[j], "the split flags cannot resolve the tips")
    # A true shared light means a load at one of these two material ports.
    # Other histories reaching those same ports can leave the light dark.
    require(np.all(np.isin(tree.read_ports, [a, b])[parity == 1]), "spurious tip report")
    setup = sum(op in ("write", "head_hop") for op, _, _ in operations)
    require(setup == len(board.seams) + 1, "unexpected commissioning cost")
    return tree, choices, words, parity, setup


def bank(state, flights, terminal, raw_codes, alphabet):
    """Branch on each recorded pointer, keeping even the impossible words."""
    rays = state[:, None]
    masks = (raw_codes[:, None] == np.arange(alphabet))[:, None, :]
    for u in flights[:-1]:
        arrived = u @ rays
        rays = (arrived[:, :, None] * masks).reshape(len(state), -1)
    arrived = flights[-1] @ rays
    # Row order is the base-alphabet integer encoded by the successive readings.
    values = np.stack([(arrived.conj() * (effect @ arrived)).sum(axis=0) for effect in terminal], axis=1)
    require(np.max(abs(values.imag)) < TOL and values.real.min() >= -TOL,
            "invalid signed-reader outcome probabilities")
    require(abs(values.real.sum() - np.vdot(state, state).real) < TOL,
            "interim or terminal outcomes are missing")
    return values.real


def run():
    check_local()
    tree, choices, words, parity, setup = geometry(0)
    grids = []
    for level in range(3):
        trial, _, _, flags, _ = geometry(level, choices)
        native_counts = {}
        for choice in choices:
            readings, accepted, _ = codes(trial, choice)
            native_counts[str(choice["analyzer"])] = int(np.count_nonzero(readings == accepted))
        grids.append({"cells": trial.board.cells, "reachable": len(trial.paths),
                      "native_accepted_histories_per_column": native_counts,
                      "shared_flag_positive_histories": int(sum(flags)),
                      "shared_flag_positive_ports": sorted(set(np.asarray(trial.read_ports)[flags == 1].tolist()))})
    spec = load(DONOR / "analyzers.json")
    angles = np.array([s["angles"] for s in spec["pulses"]]) @ np.array(
        [tree.sites == p for p in spec["ports"]], dtype=int)
    failed = commissioning_failure(setup, 96)
    energies, basis = eigh(tree.twice_scaled)
    receipt = HERE / "donor_release.json"
    require(sha256(receipt.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            == "a071e0013fca593c2516699bc313ca8ba30c9cb46b2f5efad4d3c656a19dfe92",
            "launch-witness receipt differs from the reviewed donor release")
    release = load(receipt)
    require(release["shots_per_witness"] == SHOTS and
            release["witness_order"][-2:] == ["signed_ray_click", "commissioning_exhaustion"],
            "unexpected launch-witness instrument")
    coverage = sqrt(log(2 * 2 * 17 / .01) / (2 * SHOTS))
    require(abs(coverage - release["simultaneous_99_half_width"]) < 1e-14, "bad sampling coverage")
    clock_file = HERE / "clock.json"
    require(sha256(clock_file.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            == release["clock_receipt_sha256"], "release used a different clock bank")
    readers = {c["analyzer"]: effects(tree, c["paths"], -1) for c in choices}
    booth = {c["analyzer"]: codes(tree, c) for c in choices}
    results = []
    for clock, archived in zip(clock_outcomes(load(clock_file)), release["launches"], strict=True):
        strength = clock["strength_in_simulator"]
        require(strength == archived["strength_in_simulator"], "mismatched release clock")
        if clock["disposition"] != "calibrated":
            require(strength == 0 and clock["disposition"] == "inconclusive_clock", "bad clock")
            results.append({"strength": strength, "disposition": clock["disposition"]})
            continue
        source = transfer_clock.run_word(tree, angles, spec["step"], strength / clock["clock_calibration"][0])
        flights = [(basis * np.exp(-0.5j * strength * dt * energies)) @ basis.T
                   for dt in np.diff((0,) + TIMES)]
        for choice, original in zip(choices, archived["launches"], strict=True):
            column = choice["analyzer"]
            require(column == original["column"], "unexpected donor pulse")
            state = source[:, column]
            i, j = (tree.index[tuple(p)] for p in choice["paths"])
            weight = (1 - failed) * abs(state[i] - state[j])**2 / 2
            preview = original["simulated_witness_counts"]
            require(len(preview) == 9 and all(type(n) is int and n >= 0 for n in preview)
                    and sum(preview) == SHOTS, "incomplete launch bank")
            preview_floor = witness_floor(preview[-2] / SHOTS, coverage)
            opposite = state.copy()
            opposite[tree.sites == tree.sites[j]] *= -1
            arms = {}
            raw, accepted, _ = booth[column]
            for label, prep, register, alphabet, accepted_codes in (
                ("native", state, raw, 8, [accepted]), ("reversed_phase", opposite, raw, 8, [accepted]),
                ("shared_flag", state, parity, 2, [1]), ("split", state, words, 4, [1, 2]),
            ):
                data = bank(np.sqrt(1 - failed) * prep, flights, readers[column], register, alphabet)
                qualified = np.isin(np.arange(alphabet), accepted_codes)
                three = (qualified[:, None, None] & qualified[None, :, None] & qualified[None, None, :]).ravel()
                arms[label] = {"alphabet": alphabet, "accepted_codes": [int(x) for x in accepted_codes],
                               "all_three": data[three].sum(axis=0).tolist(), "all_records": data.tolist()}
            for label in ("native", "shared_flag"):
                shared = arms[label]["all_three"]
                require(abs(8 * shared[-1] - weight) < TOL and sum(shared) + TOL >= weight,
                        "the three readings changed the protected signed component")
            require(preview_floor >= BENCHMARK and weight >= BENCHMARK, "launch misses the spectroscopy gate")
            require(8 * arms["split"]["all_three"][-1] <= .5 + TOL, "split detector kept the phase")
            require(8 * arms["reversed_phase"]["all_three"][-1] <= 1 - weight + TOL,
                    "source phase control accepted")
            results.append({"strength": strength, "column": column, "preview_floor": preview_floor,
                            "protected_weight": float(weight), "transcripts": arms})
    require(len(results) == 33, "missing a signed source or the clock refusal")
    return {"boards": grids, "exposures": TIMES, "commissioning_exhaustion": failed,
            "native_record_codes": booth[choices[0]["analyzer"]][2],
            "terminal_record_order": release["witness_order"][:-1], "cohorts": results}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--full", action="store_true", help="emit every record probability and control")
    result = run()
    if not cli.parse_args().full:
        cohorts = [c for c in result["cohorts"] if "column" in c]
        result = {"boards": result["boards"], "calibrated_releases": len(cohorts),
                  "unresolved": [c for c in result["cohorts"] if "column" not in c],
                  "minimum_preview_floor": min(c["preview_floor"] for c in cohorts),
                  "minimum_protected_weight": min(c["protected_weight"] for c in cohorts),
                  "three_native_and_signed_min": min(c["transcripts"]["native"]["all_three"][-1] for c in cohorts),
                  "three_split_and_signed_max": max(c["transcripts"]["split"]["all_three"][-1] for c in cohorts)}
    print(json.dumps(result, indent=2, allow_nan=False))
