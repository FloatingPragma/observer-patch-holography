"""Read a signed mass pointer from registered counts without a model of its source."""
import argparse
import json
from math import ceil, floor, isfinite, log, sqrt
from pathlib import Path

MAX_BALANCE_STEPS = 9
BOOKED_PANELS = 6
MIN_NUMERIC_ALLOWANCE = 1e-7


def bounds(low, high):
    return [floor(low * 1e7) / 1e7, ceil(high * 1e7) / 1e7]


def measured(counter, error, shots):
    """Pool unconditioned signs from all four herald records."""
    if type(shots) is not int or shots <= 0 or len(counter) != 4:
        raise ValueError("Invalid trial or source count")
    if any(len(row) != 3 or any(type(n) is not int or n < 0 for n in row) for row in counter):
        raise ValueError("Expected integer counts for up, down and quiet on every source branch")
    if sum(map(sum, counter)) != shots:
        raise ValueError("Incomplete birth and pointer records")
    mean = sum(up - down for up, down, _ in counter) / shots
    return mean - error, mean + error


def reduce_dial(reference, readings, error, shots):
    """Bound the ratio of target to reference signed responses."""
    rl, rh = measured(reference, error, shots)
    if not readings:
        raise ValueError("Missing balance settings")
    lo, hi = (-1 / rl, 1 / rl) if rl > 0 else (-1., 1.)
    for row in readings:
        bl, bh = measured(row["counts"], error, shots)
        d = row["dial"]
        if type(d) not in (int, float) or not isfinite(d) or abs(d) > 1:
            raise ValueError("Invalid physical dial position")
        if rl > 0:
            ends = [d + 2 * b / r for b in (bl, bh) for r in (rl, rh)]
            lo, hi = max(lo, min(ends)), min(hi, max(ends))
    if rl <= 0:
        return {"status": "unresolved reference"}
    if lo > hi:
        return {"status": "incompatible pointer settings"}
    out = {"relative_response": bounds(lo, hi)}
    if lo <= 0 <= hi:
        return dict(out, status="no finite mass resolved")
    if hi < -1 or lo > 1:
        return dict(out, status="outside dial range")
    return dict(out, status="positive" if lo > 0 else "reversed", mass=bounds(1/hi, 1/lo))


def public_readout(receipt):
    """Cover every booked step of the adaptive sign search, including holds."""
    panels = receipt["panels"]
    maximum, shots, allowance = (receipt[k] for k in ("max_settings", "shots", "numeric_allowance"))
    if type(shots) is not int or shots <= 0 or type(maximum) is not int or not panels:
        raise ValueError("Invalid count design")
    # Stopping early depends on the observed signs. The confidence allocation
    # is fixed before sampling, including when a receiver displays a subset.
    budget = (1 + MAX_BALANCE_STEPS) * max(BOOKED_PANELS, len(panels))
    if maximum < budget or any(len(p["readings"]) > MAX_BALANCE_STEPS for p in panels.values()):
        raise ValueError("Insufficient simultaneous count budget")
    if type(allowance) not in (float, int) or not isfinite(allowance) or allowance < MIN_NUMERIC_ALLOWANCE:
        raise ValueError("Invalid numerical allowance")
    error = sqrt(2 * log(2 * maximum / .01) / shots) + allowance
    return {key: reduce_dial(row["reference"], row["readings"], error, shots)
            for key, row in panels.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    print(json.dumps(public_readout(json.loads(parser.parse_args().receipt.read_bytes())), indent=2))
