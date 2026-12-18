"""Observer 0 forecasts a vacancy transfer, including a readout without controls."""

import numpy as np

from ..coherent import PRECISION
from ..phase import counts
from .forecast import CHECKS, appointments, contest, visit
from .preparation import TICKS, check_domain, compression, pentagon, standards
from .reader import read


def compare(net, final, repair):
    if not repair.coupling:
        return {"resolved": False}
    check_domain(net, final, repair)
    left, report, standards_x = standards(net, final, repair)
    blocks = {k: read(left, report, standards_x, k) for k in (0, 5, -5)}
    # Half the bare reversal is at least 12 on both admitted weak preparations.
    upper = report["start"]["bare"].high/24
    n = len(final)
    out = contest(blocks, n, upper)
    slots = appointments(blocks[5])
    out["reverse_restored_lower"] = min(visit(blocks[-5], n, upper, k, CHECKS)["restored"].low
                                        for k in slots)
    # Verify the inputs to the forecasts independently from the field words.
    errors = {}
    for winding, block in blocks.items():
        matrix, radius = block.matrices()
        reference = TICKS[0][0]*compression(net, final, repair, winding)
        residual = float(np.linalg.norm(matrix-reference, np.inf))
        if residual > radius:
            raise ArithmeticError("The standards miss the generator")
        errors[winding] = residual
    # Two local banks, endpoint readings and three extra calibration phases.
    means = (2*(380+28)+3)*2*(PRECISION+1)
    return dict(out, resolved=True, loop=pentagon(net), standards=standards_x,
                charge=standards_x.residue, calibration_means=means,
                shots_per_mean=counts(means), blocks=blocks, frame_residual=errors)


def decode(records, winding, residue):
    """Count joint outcomes. A failed spectator check is a recorded trial."""
    if winding not in (0, 5, -5) or residue not in (0, 3):
        raise ValueError("Unknown preparation")
    bins = {"stayed": 0, "turned": 0, "restored": 0, "changed": 0, "failed": 0}
    for record in records:
        if record is None:
            bins["failed"] += 1
            continue
        x, a, left, right = record
        # Occupation bits are 1 for ordinary, 2 for opposite.
        if (x, a) not in ((1, 0), (2, 0), (0, 1), (0, 2)):
            raise ValueError("The retained occupations disagree")
        if (left+right) % 13 or (left-winding-residue*int(x == 0)) % 13:
            raise ValueError("The link and occupation records disagree")
        outcome = {(1, 0): "stayed", (2, 0): "turned", (0, 1): "restored", (0, 2): "changed"}
        bins[outcome[x, a]] += 1
    if not sum(bins.values()):
        raise ValueError("No trials")
    return bins
