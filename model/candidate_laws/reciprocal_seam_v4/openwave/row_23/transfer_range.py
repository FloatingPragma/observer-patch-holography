"""Age mixtures with the same transfer spectrum and opposite remote signals."""

from hashlib import sha256
import json
from pathlib import Path
import re

import numpy as np

from . import scale_probe as s

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**11
PHASES = (1j, -1j, 1, -1, np.exp(1j * np.pi / 4))
# Exploratory designs, a different pair per requested outcome at holder 9.
# Integer weights from the linear programmes in transfer_range.md.
WEIGHTS = [
    [
        [
            2834356646,
            121896426,
            0,
            0,
            3274471847,
            0,
            4994098833,
            0,
            3812497888,
            0,
            6015765237,
            0,
            0,
            5530531437,
            409918975,
            577900137,
            0,
            0,
            6891564062,
            0,
            0,
            10922903393,
            0,
            0,
            0,
            11820181662,
            0,
            2148976852,
            1269796075,
            0,
            789815713,
            6483583870,
            3987158706,
            0,
            15039647271,
            0,
            1011430506,
            0,
            0,
            0,
            2513969916,
            0,
            0,
            3575053771,
            0,
            0,
            0,
            5974480774,
        ],
        [
            0,
            0,
            452586953,
            4531353155,
            0,
            9673801653,
            0,
            3502694428,
            0,
            3974007884,
            0,
            669649499,
            12323942474,
            0,
            0,
            0,
            0,
            0,
            0,
            8375926433,
            3752875317,
            0,
            15367898670,
            728981231,
            513553240,
            0,
            7458047811,
            0,
            0,
            6960354491,
            0,
            0,
            0,
            0,
            0,
            10158058176,
            0,
            2279400560,
            0,
            900647200,
            0,
            1555824293,
            0,
            0,
            0,
            4929030497,
            1891366034,
            0,
        ],
    ],
    [
        [
            0,
            1198963060,
            0,
            4076719488,
            0,
            0,
            0,
            0,
            0,
            4143554707,
            0,
            0,
            1916701033,
            0,
            0,
            2327103686,
            0,
            7676277964,
            9028808678,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            10443280480,
            0,
            0,
            6908310991,
            7568164207,
            4125498405,
            5804704153,
            0,
            0,
            10478140871,
            0,
            1347590903,
            4262937187,
            0,
            0,
            3724647478,
            0,
            9558273104,
            0,
            5410323608,
        ],
        [
            1231900673,
            0,
            980845562,
            0,
            2048212936,
            0,
            3208457376,
            598545887,
            1201957980,
            0,
            6617159663,
            4173394054,
            0,
            708054342,
            1165424925,
            0,
            4332643084,
            0,
            0,
            7452813151,
            0,
            0,
            5930848685,
            0,
            0,
            6245073806,
            0,
            0,
            0,
            17097401857,
            2830994300,
            0,
            0,
            0,
            0,
            5635954497,
            2522989844,
            0,
            2816760450,
            0,
            0,
            6118639973,
            0,
            0,
            15006708785,
            0,
            2075218172,
            0,
        ],
    ],
]


def launches(g):
    chart, q, _ = s.c.inputs(False)
    raw = s.OUT.read_bytes()
    base = json.loads(raw)
    assert all(base[k] == v for k, v in chart.items())
    loc, sweep = s.c.sweep(g, 4)
    x = np.zeros(len(loc), complex)
    x[loc], _ = s.c.line(sweep, q)
    return dict(**chart, scale_probe_sha256=sha256(raw).hexdigest()), x


def panel(g, x, i, k):
    mask, sweep = s.c.sweep(g, k)
    gates = [g.layer(row)[mask][:, mask] for row in s.LAYER]
    off = g.layer((0,))[mask][:, mask]  # hold 4 at C, retain its electric wait
    w = np.repeat(g.data[0], 5, axis=0)[mask]
    f = np.repeat(g.data[-1][:, :8], 5, axis=0)[mask]
    v = (g.gates[8][0] @ x)[mask]
    a = [v]
    for _ in range(47):
        a.append(sweep @ a[-1])
    y = np.column_stack(a)
    mix = np.asarray(WEIGHTS[i], dtype=float)
    mix /= mix.sum(axis=1)[:, None]

    def measure(entries):
        return np.rint(UNIT * (np.asarray(entries) @ mix.T)).astype(int).tolist()

    probs = abs(y) ** 2
    odd = np.array(
        [
            np.sum(abs(y - g.gates[j][0][mask][:, mask] @ y) ** 2, axis=0) / 4
            for j in range(8)
        ]
    )

    def readout(state, seat):
        return np.sum(abs(state[w[:, seat] == 4]) ** 2, axis=0).reshape(-1, 48)

    z = np.column_stack(
        [np.where((w[:, 8] == 4)[:, None], phase, 1) * y for phase in PHASES]
    )
    tests = {}
    ctrl = None
    for n in range(1, 12):
        gate = gates[(n - 1) % 4]
        if n == 7:
            ctrl = off @ z
        elif n > 7:
            ctrl = gate @ ctrl
        z = gate @ z
        if n == 1:
            # The phase at 8 commutes with A. At entry to B compare both prices.
            e = np.repeat((g.data[-1][:, :9] ** 2).sum(1), 5)[mask]
            assert max(e) <= 172
            tests["electric_B"] = measure(((e / 172) @ abs(z) ** 2).reshape(-1, 48))
            pair_cost = (
                sum(
                    np.sum(abs(z - g.gates[j][0][mask][:, mask] @ z) ** 2, axis=0)
                    for j in s.LAYER[1]
                )
                / 12
            )
            tests["odd_B"] = measure(pair_cost.reshape(-1, 48))
        if n == 2:
            tests["near"] = measure(readout(z, 7))
        if n in (10, 11):
            tests[f"far_{n}"] = measure(readout(z, 0))
    tests["blocked"] = measure(readout(ctrl, 0))
    return dict(
        launch=measure(probs.sum(0)),
        upper=measure((w[:, :9] == 4).T @ probs),
        lower=measure((w[:, :9] == 5).T @ probs),
        square_over_36=measure((f**2).T @ probs / 36),
        odd=measure(odd),
        **tests,
    )


def read():
    g = s.c.h.s.Guide()
    chart, x = launches(g)
    return dict(
        **chart,
        unit=UNIT,
        ages=list(range(48)),
        phases=["i", "-i", "1", "-1", "exp(i*pi/4)"],
        lower=panel(g, x, 0, 5),
        colour=panel(g, x, 1, 1),
    )


if __name__ == "__main__":
    data = json.dumps(read(), indent=2)
    compact = re.sub(r"\[[\s0-9,]+\]", lambda m: json.dumps(json.loads(m[0])), data)
    OUT.write_text(compact + "\n")
