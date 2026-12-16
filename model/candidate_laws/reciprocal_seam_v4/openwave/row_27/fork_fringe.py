"""Two successive arrivals at a pair of leaves, on matched fresh trials."""

import json
from pathlib import Path

import numpy as np

from . import turn_phase as t

OUT = Path(__file__).with_suffix(".json")
LABELS = "123456XY"
SEND = {"2": (8, 9), "5": (6, 12)}


def sources():
    # Last row uses the extra column of the launch, the symmetric control.
    x = np.zeros_like(t.cp.cb.ID)
    x[0, 19] = x[19, 0] = 1
    matched = [t.cp.cb.ID / 20 + s * x / 40 for s in (1, -1)]
    rho = np.pad(np.stack([*t.inputs(), *matched]), ((0, 1), (0, 1), (0, 1)))
    rho[-1, -1, -1] = 1
    return rho


def records():
    guide = t.cp.guide
    sheet = guide.registration()["1235"]
    sector, _, initial, loc = guide.open_guide(sheet, [3, 2], [1, 0])
    gates = guide.gates(sector)
    rho = sources()
    ray = t.charts.booked_generators()[0, :3, :3]

    def mask(key):
        return (loc[:, LABELS.index(key)] == 1)[:, None]

    def propagate(x, start, stop):
        for k in range(start, stop):
            x = guide.advance(gates[k % 3], x)
        return x

    def read(x, y):
        return np.einsum("kij,ji->k", rho, x.conj().T @ y)

    z = np.column_stack([initial, mask("X") / np.sqrt(35)])
    data = {}
    for sender, (start, first) in SEND.items():
        x = propagate(z, 0, start) * mask(sender)
        for end, visit in (("1", first), ("Y", first + 1)):
            y = propagate(x, start, visit)
            hit = mask(end)
            a = propagate(y * hit, visit, visit + 3) * hit
            b = propagate(y * ~hit, visit, visit + 3) * hit
            d, h = read(a, a).real, read(b, b).real
            rates = []
            for k in t.QUARTERS:
                c = np.trace(t.turn(k) @ ray) * read(b, a)
                rates.append((d + h + 2 * c.real).tolist())
            data[sender + end] = dict(
                stops=[start, visit, visit + 3],
                ready=read(x, x).real.tolist(),
                early=read(y * hit, y * hit).real.tolist(),
                hit_hit=d.tolist(),
                miss_hit=h.tolist(),
                turns=rates,
            )
    return data


def ratio(row):
    # turn_phase.decode returns <late|early>. Reverse to <early|late>.
    return t.decode(np.array(row["turns"])).conj() / row["hit_hit"]


def compare(data):
    gaps = []
    for end in "1Y":
        near, far = (data[i + end] for i in "25")
        retention = np.sqrt(np.array(near["hit_hit"]) / near["early"])
        gaps.append(retention * np.abs(ratio(near) - ratio(far)))
    return gaps[0] - gaps[1]


def report():
    data = records()
    return dict(
        manifest=json.loads(t.cp.guide.guide.OUT.read_text())["manifest"],
        cases=[i + sign for i in (*t.LABELS, "L") for sign in "+-"] + ["symmetric"],
        quarters=t.QUARTERS,
        readings=data,
        mismatch=compare(data).tolist(),
        coherence_squared={
            k: (np.abs(ratio(v)) ** 2 * v["hit_hit"] / v["miss_hit"]).tolist()
            for k, v in data.items()
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
