"""Joint strength test on the same five-holder stress and entropy readings."""

import json
from hashlib import sha256
from pathlib import Path
from math import pi, sqrt, exp

import numpy as np
from . import stress_balance as st

OUT = Path(__file__).with_suffix(".json")


def read():
    data = json.loads(st.OUT.read_bytes())
    rows = data["cases"]
    ref = np.array(rows["reference"]["channel"]) / data["unit"]
    s = st.r.f.st.src.o.patch.prepare()[0]
    p = 1 / (1 + 2 * np.exp(s))
    assert abs(ref[:, -3:].sum(axis=1) - p).max() < 1e-9
    r = st.r
    u, _, _ = st.score_clock.launches()
    h0 = r.channels(np.outer(u, u) / (u @ u))
    assert abs(h0[:, -3:]).max() < 1e-13
    levels = {}
    c = 3 * s / (95 * pi)
    for name in ("reference", "X", "Y"):
        row = rows[name]
        q = np.asarray(row["q"]) / data["unit"]
        stress = np.asarray(row["pressure"]) / data["unit"]
        assert np.ptp(q, axis=0).max() < 1e-9
        change = np.array(row["channel"]) / data["unit"] - h0
        slope = r.tickets() @ (-(change * np.log(ref)).sum(axis=1)) / r.BUDGET
        j = np.arange(-2, 3)
        kernel = np.array([pi * np.maximum(0, m * m - j * j) / m for m in (1, 2, 3)])
        prediction = kernel @ q[0]
        assert abs(slope - c * prediction).max() < 1e-8
        levels[name] = dict(
            Q=st.pack(q[0].sum()),
            S=st.pack(stress.sum() / 2),
            observed=st.pack(slope),
            per_unit=st.pack(prediction),
            contact=st.pack(np.mean(row["trace"]) / data["unit"] * pi / 8),
        )
    loss = 95 * pi * pi * p / 24
    z = 26 * c / (pi + sqrt(pi * pi + 260 * c * c))
    return dict(
        chart=data["chart"],
        stress_sha256=sha256(st.OUT.read_bytes()).hexdigest(),
        unit=st.UNIT,
        contrasts_with_U=levels,
        entropy_product=st.pack(c),
        best_ratio=st.pack(z),
        minimum_error=st.pack(c * (1 / z - z) / 2),
        sign_budget=st.pack(pi / (8 * c)),
        required_entropy_drop=st.pack(loss),
        minimum_alphabet=int(1 + loss * exp(1 + loss)) + 1,
        physical_tick=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
