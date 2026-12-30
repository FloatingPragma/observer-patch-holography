"""Test whether the installed port actuator changes the measured intake records."""

import argparse
from contextlib import ExitStack
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
INTAKE = HERE.parent
LAW = next(p for p in HERE.parents if p.name == "level_indexed_repair")
sys.path.insert(0, str(LAW))
import ports  # noqa: E402

COLLECT = run_path(str(INTAKE / "acquire.py"))["collect"]
reader = run_path(str(INTAKE / "read.py"))
C, V = reader["C"], reader["V"]


def first_receipt(arm):
    books, _ = reader["decode"](arm)
    kind, payer, mark = books[C][0]
    assert (kind, payer) == ("credit", V) and arm["release"][-1] == [V, C, 3, 1]
    return mark


def inputs():
    archives = {}
    digests = {}
    for name in ("books", "anchors"):
        raw = (INTAKE / f"{name}.json.gz").read_bytes()
        digests[name] = sha256(raw).hexdigest()
        archives[name] = json.loads(gzip.decompress(raw))
    return archives, digests


def run():
    archives, digests = inputs()
    result = {"archive_sha256": digests, "modes": {}}
    drive = np.eye(12)[ports.gateway(0)]
    probe = np.eye(ports.A.shape[1])[1]
    for mode in ("installed", "muted", "tripwire"):
        with ExitStack() as changes:
            if mode != "installed":
                for name in ("A", "B"):
                    changes.enter_context(
                        patch.object(ports, name, np.zeros_like(getattr(ports, name)))
                    )
            hook = (
                {"side_effect": RuntimeError("explicit actuation")}
                if mode == "tripwire"
                else {"wraps": ports.response}
            )
            command = changes.enter_context(patch.object(ports, "response", **hook))
            count = 0
            for width, reverse in product((4, 7), (False, True)):
                samples = {}
                for name in ("books", "anchors"):
                    # Canonicalize integer record keys and native tuples as in
                    # the original JSON acquisition. Compare every field.
                    cases = json.loads(
                        json.dumps(COLLECT(width, reverse, anchors=name == "anchors"))
                    )
                    assert cases == archives[name][str(int(reverse))]
                    count += len(cases)
                    samples.update(cases)
                labels = [
                    first_receipt(samples[key])
                    for key in (
                        "direct",
                        "mixed-returned",
                        "two-marks-direct",
                        "two-marks-mixed-returned",
                        "two-marks-AA",
                        "two-marks-AB",
                        "two-marks-BA",
                        "two-marks-BB",
                    )
                ]
                assert labels == [0, 0, 0, 3, 1, 3, 3, 2]
            implicit = command.call_count
            assert count == 64 and implicit == 0
            if mode == "tripwire":
                try:
                    ports.response(drive)
                except RuntimeError as exc:
                    assert str(exc) == "explicit actuation"
                else:
                    raise AssertionError("The explicit drive did not fire the hook")
                calibration = "raised"
                assert command.call_count == 1
            else:
                calibration = [
                    float((ports.response(s * drive) @ probe)[7]) for s in (1, -1)
                ]
                assert calibration == ([1.0, -1.0] if mode == "installed" else [0.0, 0.0])
                assert command.call_count == 2
            result["modes"][mode] = {
                "matching_native_trials": count,
                "implicit_port_commands": implicit,
                "explicit_gateway_zero_response": calibration,
            }
    result["C_first_receipt"] = {
        "unmarked_direct_restored_mixed": labels[:2],
        "marked_direct_restored_mixed": labels[2:4],
        "marked_AA_AB_BA_BB": labels[4:],
    }
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = run()
    path = HERE / "result.json"
    if args.record:
        with path.open("x") as output:
            output.write(json.dumps(data, indent=2) + "\n")
    assert json.loads(path.read_bytes()) == data
    print("192 native trials match. No intake called the actuator. The explicit drive resolves +1, −1 versus 0, 0.")
