"""Compare every clock reading with the Collider's independent 50-digit calculation.

The link value of each panel comes from the scoring key, which records what the reading owner's seam held
after the source word. The calculation shares no code with the instrument runtime.
"""

import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import runpy

from model.candidate_laws.reciprocal_seam.openwave.row_27.clock_reconstruction.check_circuit import CHECKER, check_projection

HERE = Path(__file__).resolve().parent
ORIENTATION = {1: "double_to_vacancy", 66: "vacancy_to_double"}
STEPS, ALLOWANCE = 512, 0.0002


def check(collider):
    if not __debug__:
        raise RuntimeError("Run without Python optimization to check the records.")
    path = collider / "science/reference_clock/reconstruct.py"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == CHECKER, "Collider reconstruction byte digest"
    reference = runpy.run_path(str(path))
    assert reference["mp"].mp.dps == 50
    key = json.loads((HERE / "scoring.json").read_bytes())["cohorts"]
    fresh = json.loads((HERE / "branches.json").read_bytes())
    assert fresh["outcomes"] == [0, 1, "refused"]
    panels = {panel["id"]: panel for panel in fresh["cohorts"]}
    recorded = json.loads((HERE / "observations.json").read_bytes())
    assert recorded["probability_allowance"] == ALLOWANCE
    observations = {row["id"]: row for row in recorded["cohorts"]}
    assert len(key) == len(panels) == len(observations) == 96 and {row["id"] for row in key} == panels.keys()
    largest = {"compiled": 0.0, "continuous": 0.0, "allowance": 0.0}
    for row in key:
        detuning = reference["delta"](ORIENTATION[row["owner"]], row["outward_link_thirds"])
        assert abs(detuning - Fraction(row["lambda"])) < Fraction(1, 10**12)
        numerator, denominator = row["exposure_over_pi"]
        t = math.pi * numerator / denominator
        dt = t / STEPS
        result = reference["exact_panel"](detuning, t, STEPS, dt / 2, float(detuning) * dt, -math.pi / 2)
        assert result["operator_error"] <= result["bound"] + reference["EXACT"]
        bound = 2 * float(result["bound"]) + reference["TOLERANCE"]
        assert bound <= ALLOWANCE
        panel, observation = panels[row["id"]], observations[row["id"]]
        assert (observation["owner"], observation["cohort"], observation["role"]) == (row["owner"], row["cohort"], row["role"])
        check_projection(panel, observation, reference["TOLERANCE"])
        assert panel["initial"] == {"flux": [1, 0, 0], "phase": [0.5, 0.5, 0]}
        for reader in ("flux", "phase", "phase_y"):
            hit, complement, _ = panel["final"][reader]
            circuit, continuous = float(result["circuit"][reader]), float(result["continuous"][reader])
            compiled = max(abs(hit - circuit), abs(complement - (1 - circuit)))
            ideal = max(abs(hit - continuous), abs(complement - (1 - continuous)))
            assert compiled <= reference["TOLERANCE"] and ideal <= bound, (row["id"], reader)
            largest["compiled"], largest["continuous"] = max(largest["compiled"], compiled), max(largest["continuous"], ideal)
        largest["allowance"] = max(largest["allowance"], bound)
    return {"panels": len(key), "terminal_cohorts": 3 * len(key),
            "max_compiled_probability_error": largest["compiled"],
            "max_continuous_probability_error": largest["continuous"],
            "max_continuous_allowance": largest["allowance"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    print(json.dumps(check(parser.parse_args().collider.resolve()), indent=2))
