"""Replay the static colour-pair and prepared-path clocks for OpenWave row 22."""
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell, federation
from model.experiments.mamenas_visser.__main__ import overlap_records
from ..clock_readout import angle_read, material_hand, run_cli
from .colour_clock import COMPARISONS, SEEDS, SHOTS, STOPS, board_release, colour_standards, controls
from .path_hands import paths


def duration_banks(contrast, rng):
    clocks = {}
    for stop in STOPS[1:]:
        banks = material_hand((0, 1), 1, contrast, stop, rng, SHOTS)
        times = angle_read(banks, COMPARISONS)
        clocks[str(stop)] = {"ramsey_counts": banks, "elapsed_99": times}
        first = clocks["1"]["elapsed_99"]
        turns = range(math.ceil((stop * first[0] - times[1]) / math.tau),
                      math.floor((stop * first[1] - times[0]) / math.tau) + 1)
        if list(turns) != [0] or times[0] <= 0:
            raise ArithmeticError("home calibration leaves a winding or elapsed time unresolved")
    return clocks


def run():
    """Reproduce two independent simulated laboratories on the cell and the full federations."""
    boards = [cell(), *(federation(i) for i in range(3))]
    labs, summary = [], []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        bookings = overlap_records(np.diag([1, 0, 0, 0, 0, 0]), law.SECTORS[0] / 3, rng, SHOTS)
        s = math.sqrt(bookings["phi_estimate"])
        clocks = duration_banks(s, rng)
        standards = colour_standards(rng)
        released = [board_release(board, rng, clocks) for board in boards]
        check = controls(rng)
        extended = paths(boards[1], s, rng)
        bounds = [r["principal_phase_per_clock_radian_99"]
                  for board in released for r in board["records"] if r["visits"] == STOPS[-1]]
        if standards["trace"]["interval"][0] < 0.99:
            raise ArithmeticError("the correlated colour standard was unresolved")
        if standards["traceless"]["interval"][1] > 0.01:
            raise ArithmeticError("the orthogonal colour standard failed")
        summary.append({"seed": seed, "separations_by_board": [b["distances"] for b in released],
                        "seven_sweep_pair_rate_envelope": [min(x[0] for x in bounds), max(x[1] for x in bounds)],
                        "seven_sweep_clock": clocks["7"]["elapsed_99"],
                        "active_contact_phase": check["active_contact"]["phase_99"],
                        "five_hand_phase": extended["length_5"]["directed"]["phase_99"],
                        "detour_phase": extended["same_endpoints_detour"]["directed"]["phase_99"]})
        labs.append({"seed": seed, "calibration": bookings, "home": clocks, "colour_standards": standards,
                     "released_pairs": released, "controls": check, "prepared_path": extended})
    return {"schema": "mv.openwave.22.colour_pair.v1", "law": law.NAME, "shots": SHOTS,
            "swap_outcomes_at_each_end": ["plus", "minus", "outside_sector"], "stops": STOPS,
            "summary": summary, "labs": labs}


if __name__ == "__main__":
    run_cli(__file__, run)
