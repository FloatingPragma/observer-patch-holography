"""Compare the crossed clock records with the Collider's independent 50-digit calculation."""

import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
CHECKER = "47dc744421d07c2d64ac3befb0ac897a05dfd4dd0813efd5ccf22ef84dad2d0d"


def check_projection(panel, observation, tolerance):
    """The observer's retained probability is the first outcome of the same acquisition."""
    for epoch, readers in (("initial", {"flux", "phase"}), ("final", {"flux", "phase", "phase_y"})):
        if panel[epoch].keys() != readers or observation[epoch].keys() != readers:
            raise ValueError(f"{panel['id']}: unexpected {epoch} clock queries")
        for reader in readers:
            weights = panel[epoch][reader]
            recorded = observation[epoch][reader]
            if not isinstance(weights, list) or len(weights) != 3:
                raise ValueError(f"{panel['id']}: incomplete {reader} branches")
            if any(type(p) not in (int, float) or not 0 <= p <= 1 for p in (*weights, recorded)):
                raise ValueError(f"{panel['id']}: invalid {reader} probability")
            hit, complement, refused = weights
            if refused != 0 or abs(hit + complement - 1) > tolerance:
                raise ValueError(f"{panel['id']}: invalid {reader} outcome law")
            if recorded != hit:
                raise ValueError(f"{panel['id']}: {reader} observation differs from its outcome branch")


def check(collider):
    if not __debug__:
        raise RuntimeError("Run without Python optimization to check the records.")
    path = collider / "science/reference_clock/reconstruct.py"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == CHECKER, "Collider reconstruction byte digest"
    reference = runpy.run_path(str(path))
    assert reference["mp"].mp.dps == 50
    key = json.loads((HERE / "scoring.json").read_bytes())["cohorts"]
    fresh = json.loads((HERE / "fresh-branches.json").read_bytes())
    assert tuple(map(type, fresh["outcomes"])) == (int, int, str)
    assert fresh["outcomes"] == [0, 1, "refused"]
    panels = {p["id"]: p for p in fresh["cohorts"]}
    observations = json.loads((HERE / "observations.json").read_bytes())["cohorts"]
    by_id = {obs["id"]: obs for obs in observations}
    assert len(by_id) == len(observations)
    settings = [row for row in key if row["suite"] in ("crossed", "wrap")]
    assert len(settings) == len(panels) == len(fresh["cohorts"]) == 22
    assert {row["id"] for row in settings} == panels.keys()
    steps = 512
    max_circuit = max_continuous = max_bound = 0.0
    for row in settings:
        orientation = {1:"double_to_vacancy", 66:"vacancy_to_double"}[row["owner"]]
        detuning = row["coupling"] * reference["delta"](orientation, row["flux_thirds"])
        assert detuning == Fraction(row["lambda"])
        numerator, denominator = row["exposure_over_pi"]
        t = math.pi * numerator / denominator
        dt = t / steps
        result = reference["exact_panel"](detuning, t, steps, dt/2, float(detuning)*dt, -math.pi/2)
        assert result["operator_error"] <= result["bound"] + reference["EXACT"]
        bound = 2*float(result["bound"]) + reference["TOLERANCE"]
        assert bound <= 0.0002
        max_bound = max(max_bound, bound)
        panel = panels[row["id"]]
        observation = by_id[row["id"]]
        assert type(observation["owner"]) is int and observation["owner"] == row["owner"]
        check_projection(panel, observation, reference["TOLERANCE"])
        assert panel["initial"] == {"flux":[1,0,0], "phase":[0.5,0.5,0]}
        for reader in ("flux", "phase", "phase_y"):
            hit, complement, _ = panel["final"][reader]
            circuit = float(result["circuit"][reader])
            continuous = float(result["continuous"][reader])
            dc = max(abs(hit-circuit), abs(complement-(1-circuit)))
            di = max(abs(hit-continuous), abs(complement-(1-continuous)))
            assert dc <= reference["TOLERANCE"] and di <= bound, (row["id"], reader)
            max_circuit, max_continuous = max(max_circuit,dc), max(max_continuous,di)
    return {"panels":len(settings), "terminal_cohorts":3*len(settings),
            "max_compiled_probability_error":max_circuit, "max_continuous_probability_error":max_continuous,
            "max_continuous_allowance":max_bound}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    print(json.dumps(check(parser.parse_args().collider.resolve()), indent=2))
