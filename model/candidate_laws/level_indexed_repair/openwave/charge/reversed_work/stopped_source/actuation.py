"""Check chart actuation on the original held P and Y catches of the 1940 flight."""

from contextlib import ExitStack
import gzip
from importlib import import_module
import json
from pathlib import Path
from runpy import run_path
import sys
from unittest.mock import patch

import numpy as np

law = Path(__file__).resolve().parents[4]
centre = (
    law
    / "experiments/particle_identification/energy/rest_pair/optical_x/mobile_meter/centre"
)
sys.path.insert(0, str(law))
ports = import_module("ports")

native = run_path(str(centre / "continuous.py"))
original = json.loads(gzip.decompress((centre / "continuous.json.gz").read_bytes()))
operator = np.eye(12)[0]
for mode in ("installed", "zero", "tripwire"):
    checks = []
    with ExitStack() as stack:
        if mode != "installed":
            for name in ("A", "B"):
                stack.enter_context(
                    patch.object(ports, name, np.zeros_like(getattr(ports, name)))
                )
        if mode == "tripwire":
            spy = stack.enter_context(
                patch.object(ports, "response", side_effect=RuntimeError("actuation"))
            )
        else:
            spy = stack.enter_context(
                patch.object(ports, "response", wraps=ports.response)
            )
        for width, sense in ((5, 1), (6, -1)):
            bank, ids, _ = native["A"]["TRAP"]["mounted"](
                width, sense, "flight", native["A"]["X"]
            )
            baseline = original[f"{sense}/{width}"]["trials"]
            for name in ("at P", "at Y"):
                trial = native["run"](bank, ids, *native["TEST"]["CASES"][name])
                assert trial == baseline[name]
                target = trial["path"][-1][1]
                assert target == native["R"][name[-1]]
                checks.append(
                    (
                        width,
                        sense,
                        target,
                        len(trial["pages"]),
                        sum(len(w) // 2 for w in trial["pages"].values()),
                    )
                )
        assert spy.call_count == 0
        if mode == "tripwire":
            try:
                ports.response(operator)
                raise AssertionError(
                    "The explicitly applied command should trip the detector."
                )
            except RuntimeError as exc:
                assert str(exc) == "actuation"
        else:
            assert ports.response(operator)[7, 1] == (1 if mode == "installed" else 0)
        assert spy.call_count == 1
    print(mode, checks)
