"""What two ordinary class records retain about a three-holder release."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from . import matched_sources as trials

OUT = Path(__file__).with_suffix(".json")
EYE = np.eye(27, dtype=np.int64)
WORDS = np.indices((3,) * 3).reshape(3, -1)
X = EYE[np.arange(27).reshape(3, 3, 3).swapaxes(0, 1).ravel()]
Y = EYE[np.arange(27).reshape(3, 3, 3).swapaxes(1, 2).ravel()]
FLAGS = [np.diag((word == 2).astype(np.int64)) for word in WORDS]
# Sixty times the density derivative per unit switch frequency at a uniform end.
D60 = -4 * EYE + 6 * (X + Y + X @ Y @ X) - 9 * (X @ Y + Y @ X)


def history(start, end, read_middle=False):
    """Joint probabilities at the two ends of the history, then their slopes."""
    middle = (EYE - FLAGS[1], FLAGS[1]) if read_middle else (EYE,)
    # The two partial swaps with a possible unobserved intermediate outcome.
    # Multiply the Kraus operators by two and discard a common phase.
    branches = [(m - Y @ m @ X, m @ X + Y @ m) for m in middle]
    values = []
    for state, norm in ((EYE, 27), (D60, 60)):
        panel = []
        for bit in (EYE - start, start):
            x = bit @ state @ bit
            out = sum(a @ x @ a.T + b @ x @ b.T for a, b in branches)
            panel.append(
                [F(int(np.trace(out @ j)), 4 * norm) for j in (EYE - end, end)]
            )
        assert sum(map(sum, panel)) == F(int(np.trace(state)), norm)
        values.append(panel)
    return values


def tables(read_middle=False):
    panels = [[history(a, b, read_middle) for b in FLAGS] for a in FLAGS]
    gains = []
    for k in (0, 1):
        gains.append(
            [
                [1 - k - F(9, 4) * (data[k][0][1] + data[k][1][0]) for data in row]
                for row in panels
            ]
        )
    return gains, panels


def report():
    s = json.loads(trials.OUT.read_bytes())
    n = json.loads(trials.n.OUT.read_bytes())
    assert s["manifest_sha256"] == n["manifest_sha256"] == trials.n.reg.DIGEST
    assert tuple(n["visit_order"]) == trials.n.VISITS
    base, ordinary = tables()
    control, _ = tables(True)
    cases = {}
    for label, trial in s["trials"].items():
        changes = {}
        for name, rate in zip(
            ("HGI", "FBA"), trial["high_minus_low"]["switch"], strict=True
        ):
            dw = F(rate)
            m = ordinary[1][1][1]
            changes[name] = {
                "central_mismatch": (m[0][1] + m[1][0]) * dw,
                "outer_mismatch": -dw / 4,
                "determinant": dw * base[1][1][1],
                "middle_recorded_mismatch": -F(4, 9) * dw * control[1][1][1],
            }
        cases[label] = changes
    return dict(
        release=n["release"],
        run=n["run"],
        manifest_sha256=n["manifest_sha256"],
        holders=n["holders"],
        roles={"HGI": [1, 3], "FBA": [3, 5]},
        order="left, centre, right. Rows at start, columns at end.",
        baseline_and_slope_per_switch=base,
        middle_recorded=control,
        centre_binary_records=ordinary[1][1],
        high_minus_low=cases,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
