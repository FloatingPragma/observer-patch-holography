"""Predict first arrivals from one signed local comparison per stop."""

from hashlib import sha256
import json
from pathlib import Path
import re

import numpy as np

from . import transfer_range as t

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
FIRST = (11, 10, 9, 8, 7, 6, 5, 2)  # indexed by receiving holder
KEYS = ("lower", "colour")


def calibration(old, panel):
    """Only the old near reports plus a new terminal sign and upper count."""
    near = np.asarray(old["colour"]["near"][:2])[:, 0].mean() / old["unit"]
    right = old["colour"]["upper"][8][0] / old["unit"]
    n, y = panel["colour"]["7"]["after"][0][:2]  # pulse +i, lottery A
    m, z = panel["colour"]["7"]["after"][2][:2]  # pulse -i, lottery A
    flow = (n + m) / (2 * UNIT) - near - right
    return flow, (y + z) / (2 * UNIT * flow)


def signals(row, ratio, label="after"):
    """Forecast uses the signed channel only. Hold the terminal upper bit out."""
    first, last = (np.asarray(row[key]) / UNIT for key in ("before", label))
    return (
        -((last - first)[:2, 1] - (last - first)[2:, 1]) / ratio,
        last[:2, 3] - last[2:, 3],
    )


def detector(g, j, state, mix):
    """Columns are attempts for 48 hidden ages at +i, then the same at -i."""
    w, _, _, cuts = g.data
    upper = (w[:, j : j + 2] == 4).astype(int)
    both = upper.sum(1)
    # Entering flux and partner resolve the two possible cuts without marking order.
    take = (upper[:, 0] == 1) & (both == 1)
    e = cuts[take, j - 1] if j else 0
    q = np.where(w[take, j + 1] == 1, 1, -3)
    d = q * (2 * e + q)
    other = g.gates[j][1][take]
    np.testing.assert_array_equal(d, cuts[other, j] ** 2 - cuts[take, j] ** 2)
    v = state.reshape(len(w), 5, -1)
    p = np.sum(abs(v) ** 2, axis=1)
    parity = 2 * np.sum((v[take].conj() * v[other]).real, axis=1)
    measures = np.array([both @ p, (1 / d) @ parity, parity.sum(0), upper[:, 0] @ p])
    return (
        np.rint(UNIT * (measures.reshape(4, 2, 48) @ mix.T).reshape(4, 4).T)
        .astype(int)
        .tolist()
    )


def panel(g, x, i, companion):
    y = g.gates[8][0] @ x
    w = g.data[0]
    y[np.repeat(w[:, 9] != companion, 5)] = 0
    gates = [g.layer(row) for row in t.s.LAYER]
    bank = [y]
    for _ in range(47):
        for gate in gates:
            y = gate @ y
        bank.append(y)
    a = np.column_stack(bank)
    a[np.repeat(w[:, 8] == 4, 5)] *= 1j
    b = a.copy()
    b[np.repeat(w[:, 8] == 4, 5)] *= -1
    state = np.column_stack([a, b])
    mix = np.asarray(t.WEIGHTS[i], float)
    mix /= mix.sum(1)[:, None]
    ans = {}
    for n in range(1, max(FIRST) + 1):
        layer = (n - 1) % 4
        u = gates[layer] @ state
        if n in FIRST:
            j = FIRST.index(n)
            assert j in t.s.LAYER[layer]
            row = dict(before=detector(g, j, state, mix), after=detector(g, j, u, mix))
            if j == 0:
                # Increase only the last active electric coefficient. Same inputs.
                alt = t.s.c.h.s.Guide()
                alt.d[:, 0] *= 1.25
                alt.y = np.repeat(alt.d.sum(1), 5)
                altered = alt.layer(t.s.LAYER[layer]) @ state
                row["changed"] = detector(alt, j, altered, mix)
            ans[str(j)] = row
        state = u
    return ans


def read():
    g = t.s.c.h.s.Guide()
    chart, x = t.launches(g)
    raw = t.OUT.read_bytes()
    old = json.loads(raw)
    assert all(old[key] == value for key, value in chart.items())
    return dict(
        **chart,
        transfer_range_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        first=list(FIRST),
        order=["+i A", "+i B", "-i A", "-i B"],
        columns=["upper count", "weighted sign", "plain tagged sign", "left upper"],
        **{name: panel(g, x, i, k) for i, (name, k) in enumerate(zip(KEYS, (5, 1)))},
    )


if __name__ == "__main__":
    data = json.dumps(read(), indent=2)
    compact = re.sub(r"\[[\s0-9,\-]+\]", lambda m: json.dumps(json.loads(m[0])), data)
    OUT.write_text(compact + "\n")
