"""Rebuild the offline browser experiment from the spectroscopy source and clock."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from tools.strict_json import load
from .donor_release_checked import clock_outcomes
from .experiment import BOARD_SHA, CAP, CARRIER_DIR, TIMES
from .graph import DONOR, donor_selection
from .phase_reader import effects
from .provenance.terminal import RECORDS, launch_fixture


HERE = Path(__file__).resolve().parent
PAGE = HERE / "simulator.html"
DATA_TAG = '<script id="native-inputs" type="application/json">'


def inputs():
    board = CARRIER_DIR / "carriers" / "FEDERATION_LEVEL0.npz"
    if sha256(board.read_bytes()).hexdigest() != BOARD_SHA[0]:
        raise ValueError("Spectroscopy carrier has changed")
    clock = HERE / "clock.json"
    if sha256(clock.read_bytes().replace(b"\r\n", b"\n")).hexdigest() != (
        "0259cd71489f34564d6ef4e2edb91b8f420de947911ebfe35ec733f7336a398d"
    ):
        raise ValueError("Spectroscopy clock cohort has changed")
    tree, exhaustion = launch_fixture()
    choices = donor_selection(tree)["choices"]
    pulses = load(DONOR / "analyzers.json")
    launches = []
    for choice in choices:
        column = choice["analyzer"]
        meters = effects(tree, choice["paths"], -1)
        launches.append({
            "column": column,
            "paths": choice["paths"],
            "pulses": pulses["pulses"][column]["angles"],
            "effects": [
                [[int(i), int(j), float(meter[i, j])] for i, j in zip(*np.nonzero(meter), strict=True)]
                for meter in meters
            ],
        })
    clocks = []
    clock_receipt = load(clock)
    for row, bank in zip(clock_outcomes(clock_receipt), clock_receipt["runs"], strict=True):
        if row["disposition"] not in ("calibrated", "inconclusive_clock"):
            raise ValueError("Release requires all original clock banks")
        archived = bank["calibration"]
        if row["clock_calibration"] is None:
            if archived is not None:
                raise ValueError("Zero-strength clock should have no calibration")
        else:
            np.testing.assert_allclose(row["clock_calibration"], archived, rtol=2e-15, atol=1e-14)
        clocks.append([row["strength_in_simulator"], archived])
    return {
        "generator": tree.twice_scaled.tolist(), "laplacian": tree.lap.tolist(),
        "ports": tree.read_ports, "pulsePorts": pulses["ports"], "step": pulses["step"],
        "launches": launches, "clocks": clocks, "appointments": list(TIMES),
        "outcomes": list(RECORDS), "exhaustion": exhaustion, "fairOperations": 631,
        "retryCap": CAP,
    }


def replace_inputs(page, data):
    head, tag, tail = page.partition(DATA_TAG)
    if not tag or DATA_TAG in tail or "</script>" not in tail:
        raise ValueError("Invalid browser input container")
    _, close, body = tail.partition("</script>")
    return head + tag + json.dumps(data, separators=(",", ":"), allow_nan=False) + close + body


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace embedded source inputs")
    args = parser.parse_args()
    before = PAGE.read_text(encoding="utf-8")
    after = replace_inputs(before, inputs())
    if args.write:
        PAGE.write_text(after, encoding="utf-8", newline="\n")
    elif before != after:
        raise SystemExit("Browser inputs differ from the original carrier, pulse words or clock")
    print("Verified the one-load browser inputs, both pulse columns and every clock bank.")
