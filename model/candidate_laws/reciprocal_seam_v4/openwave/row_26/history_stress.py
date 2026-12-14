"""Source and pressure from one holder's ordinary colour history."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from . import score_clock as m

OUT = Path(__file__).with_suffix(".json")
KEYS = ("000", "001", "100", "110")
COST = np.array([-10, 65, -75, 70])
OCC = np.array([0, 10, -10, 20])


def read():
    chart = json.loads(m.OUT.read_bytes())["chart"]
    assert chart == m.r.f.st.src.shared_relays.preparation(4)
    _, (a, b) = m.r.f.st.src.inputs()
    u, x, y = m.launches()
    colours = np.arange(243) // 81
    rows = {}
    for name, w in dict(
        U=u,
        X=x,
        Y=y,
        Z=x + 1j * y,
        fringe=u + x,
        plus=x + y,
        coherent=2 * u - 3j * x + y,
    ).items():
        # Read only at holder 291 before A, immediately after A and after ABA.
        v = w / np.linalg.norm(w)
        table = {}
        for i, j in product(range(3), repeat=2):
            first = a @ (v * (colours == i))
            last = a @ (b @ (first * (colours == j)))
            for k in range(3):
                table[f"{i}{j}{k}"] = float(np.linalg.norm(last[colours == k]) ** 2)
        assert abs(sum(table.values()) - 1) < 1e-12
        h = np.array(
            [
                sum(
                    p
                    for key, p in table.items()
                    if key == t or key.translate(str.maketrans("12", "21")) == t
                )
                for t in KEYS
            ]
        )
        q = 3 + COST @ h
        trace = 4 * (-1 + OCC @ h)
        pressure = (q - trace) / 5
        hist = m.r.channels(np.outer(v, v.conj()))[:, -3:].sum(axis=1)
        direct = hist @ np.array([2, 1, 2, 1, 2, 1, 2, 2])
        assert abs(q - direct) < 1e-10 and abs(pressure - hist[0]) < 1e-10
        rows[name] = dict(
            paths={k: m.pack(p) for k, p in table.items()},
            bins=m.pack(h),
            score=m.pack(q),
            trace=m.pack(trace),
            pressure=m.pack(pressure),
            untouched=m.pack(hist),
        )
    return dict(
        chart=chart,
        source_sha256=sha256(m.OUT.read_bytes()).hexdigest(),
        unit=m.UNIT,
        receiver=291,
        times=[0, 1, 3],
        keys=list(KEYS),
        cases=rows,
        geometric_calibration=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
