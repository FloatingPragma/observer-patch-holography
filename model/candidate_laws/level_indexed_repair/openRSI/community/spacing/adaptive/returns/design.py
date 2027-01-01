"""Regenerate a complete policy with a fixed minimum waiting time."""

from pathlib import Path
from runpy import run_path
import json
import numpy as np

HERE = Path(__file__).resolve().parent
h = run_path(str(HERE.parent / "design.py"))
SHIFT, D, M, POS, totals = (h[k] for k in ("SHIFT", "D", "M", "POS", "totals"))
BOUND = 2 * 616 + 1
ORDER = (D + BOUND) * SHIFT % M


def plan(prefix, ids, budget):
    d = len(prefix)
    if d:
        if budget < (9 - d) * BOUND:
            return None
        target = 2 if d == 8 else 0
        idx = (
            np.flatnonzero(
                abs(4 * totals(ids)[ORDER[: budget - (9 - d) * BOUND + 1]] - len(ids))
                == target
            )
            + BOUND
        )
    else:
        idx = [0]
    for v in idx:
        g = int(v)
        out = {prefix: g}
        if d == 8:
            return out
        more = (ids + g * SHIFT) % M
        hit = POS[more]
        left = plan(prefix + "0", more[~hit], budget - g)
        if left:
            right = plan(prefix + "1", more[hit], budget - g)
            if right:
                return {**out, **left, **right}

    return None


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert plan("", D, 169065) == json.loads((HERE / "waits.json").read_bytes())
    print("Reproduced 511 choices with waits of at least 1233.")
