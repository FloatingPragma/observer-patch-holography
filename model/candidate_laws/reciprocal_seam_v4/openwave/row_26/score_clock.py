"""Can the measured shell score alone generate the clock on the five holders?"""

from hashlib import sha256
from itertools import combinations
import json
from math import sqrt
from pathlib import Path
import numpy as np
from . import regional as r

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
# Pair order 01 02 03 04 12 13 14 23 24 34. Colours 1,2,3 map to digits 0,1,2.
D = np.array([[0, 0, -1, 1, 1, 0, -1, 1, 0, 0], [1, -1, 0, 0, 0, 1, 0, 0, -1, 1]])


def launches():
    """Integer coefficients of the two coherent differences and the common reference."""
    u, a, b = np.zeros((3, 243), dtype=int)
    for k, (i, j) in enumerate(combinations(range(5), 2)):
        for sign, address in [
            (1, 3 ** (4 - i) + 2 * 3 ** (4 - j)),
            (-1, 2 * 3 ** (4 - i) + 3 ** (4 - j)),
        ]:
            u[address] = 1
            a[address], b[address] = sign * D[:, k]
    return u, a, b


def pack(x):
    return np.rint(UNIT * np.asarray(x)).astype(np.int64).tolist()


def read():
    p = json.loads(r.OUT.read_bytes())
    assert p["chart"] == r.f.st.src.shared_relays.preparation(4)
    u, x, y = launches()
    states, (a, b) = r.f.st.src.inputs()
    ref = r.channels(states["reference"])
    detector = 3**4 + 2 * 3
    assert x[detector] == -1 and y[detector] == 0
    rows = {}
    for name, v in {
        "even": u,
        "x": x,
        "y": y,
        "sum": x + y,
        "fringe": u + x,
        "reverse": u - x,
    }.items():
        w = v / np.linalg.norm(v)
        trace = []
        for count in range(5):
            hist = r.channels(np.outer(w, w.conj()))
            slope = r.tickets() @ (-(hist - ref) * np.log(ref)).sum(axis=1) / r.BUDGET
            trace.append(
                dict(
                    coincidence=pack(abs(w[detector]) ** 2),
                    shell=pack(3 * slope[2] - 2 * slope[1]) if count % 2 == 0 else None,
                    odds=pack(hist[:, -3:].sum(axis=1)) if count % 2 == 0 else None,
                )
            )
            w = (a if count % 2 == 0 else b) @ w
        rows[name] = trace
    q = (13 + np.array([1, -1]) * sqrt(5)) / 2
    weights = (1 + np.array([1, -1]) / sqrt(5)) / 2
    return dict(
        chart=p["chart"],
        regional_sha256=sha256(r.OUT.read_bytes()).hexdigest(),
        unit=UNIT,
        joint=[291, 483],
        counts=[0, 1, 2, 3, 4],
        trials=rows,
        dephased=pack(
            [
                (2 * v["coincidence"] + w["coincidence"]) / (3 * UNIT)
                for v, w in zip(rows["even"], rows["x"], strict=True)
            ]
        ),
        gap=pack(q),
        weights=pack(weights),
        lock_one_gap=pack(
            [abs(1 - weights @ np.exp(-1j * np.pi * q / g)) ** 2 / 30 for g in q]
        ),
        proper_time=None,
        stress=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
