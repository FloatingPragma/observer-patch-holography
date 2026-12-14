"""Two visits with and without a recorded comparison at 16, and a six-count control."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..consensus import area_action as a, duration_source as d
from ..row_26 import patch_charge as c
from . import patch_clock

OUT = Path(__file__).with_suffix(".json")
X = np.diag([1.0, 0.0, 0.0])
MID = np.kron(np.eye(3), np.kron(X, np.eye(3)))
END = np.kron(X, a.PAIR)


def flight(pair, probe, visits):
    first, second = visits
    r = np.kron(pair, probe)
    end = [a.mean(r, END)]
    for n in range(6):
        g = visits[n % 2]
        r = g @ r @ g.conj().T
        end.append(a.mean(r, END))
    middle = first @ np.kron(pair, probe) @ first.conj().T
    both = []
    for h in [MID, a.IDENTITY - MID]:
        hit = h @ middle @ h
        m = a.mean(middle, h)
        k = a.mean(second @ hit @ second.conj().T, END)
        both.append(dict(mid=m, joint=k, conditional=k / m))
    return dict(unmarked_end_by_count=end, marked_yes_no=both)


def panel(pair, visits):
    tag, blank = [flight(pair, x, visits) for x in (X, np.eye(3) / 3)]
    diff = np.subtract(tag["unmarked_end_by_count"], blank["unmarked_end_by_count"])
    joint = np.array(
        [[r["joint"] for r in arm["marked_yes_no"]] for arm in (tag, blank)]
    )
    return dict(
        odd=a.mean(pair, a.ODD),
        tag=tag,
        blank=blank,
        contrast_2_4_6=(1.5 * diff[2::2]).tolist(),
        marked_contrast_2=float(1.5 * (joint[0] - joint[1]).sum()),
    )


def run():
    ref = json.loads(c.OUT.read_bytes())
    d.check(c.run(), ref)
    visits = a.layer_matrices()
    base = list(d.branches(d.setup(visits)[0]))
    w = np.array(ref["reference"]["weights"])
    cases = {}
    for name, delta in [("reference", 0), ("more_source", 0.04)]:
        rho = sum(
            t * part
            for t, part in zip(w + delta * np.array([-2, 1, 1]), base, strict=True)
        )
        # Replace the sender at 12. The receiver and relay keep the entire B pair.
        cases[name] = panel(a.pair(rho, 1), visits)
    cases["independent"] = panel(np.eye(9) / 9, visits)
    return dict(
        source=ref["source"],
        patch_clock_sha256=sha256(patch_clock.OUT.read_bytes()).hexdigest(),
        trials=cases,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
