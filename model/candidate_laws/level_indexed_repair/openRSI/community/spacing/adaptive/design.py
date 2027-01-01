"""Find the earliest wait at each node. The independent tape check uses no arrays."""

from pathlib import Path
import json
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
FIX = run_path(str(HERE.parent / "check.py"))
M = 1 << 17
SHIFT = FIX["JUMP"] % M
D = np.arange(M, dtype=np.int64)
POS = np.where(D % 2 == 0, D // 2, D // 1024) % 128 // 32 == 1


def totals(ids):
    """Count positive answers for each shift by sliding two cyclic intervals."""
    out = np.zeros(M, dtype=np.int64)
    for parity in (0, 1):
        group = ids[ids % 2 == parity]
        for which, m in ((0, 256), (1, M)):
            hist = np.bincount(group % m, minlength=m)
            acc = np.r_[0, np.cumsum(np.tile(hist, 2))]
            r = (parity + which) % 2
            left = (m // 4 - D[r::2]) % m
            out[r::2] += acc[left + m // 4] - acc[left]
    return out


def build():
    current = {"": D}
    rule = {}
    order = ((D + 1) * SHIFT) % M
    for depth in range(9):
        following = {}
        for history, ids in current.items():
            gap = 0
            if depth:
                counts = totals(ids)[order]
                goal = 2 if depth == 8 else 0
                gap = int(np.flatnonzero(abs(4 * counts - len(ids)) == goal)[0]) + 1
            rule[history] = gap
            after = (ids + gap * SHIFT) % M
            sign = POS[after]
            assert abs(4 * int(sign.sum()) - len(ids)) == (2 if depth == 8 else 0)
            following[history + "0"] = after[~sign]
            following[history + "1"] = after[sign]
        current = following
    return rule


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert build() == json.loads((HERE / "gaps.json").read_bytes())
    print("All 511 choices agree with the earliest eligible spacing at each history.")
