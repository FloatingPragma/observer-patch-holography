"""Three calibrated P lines separate both low arrivals from all contiguous singlet splits."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import singlet_cuts as a

c = a.c
s = a.s
UNIT = s.UNIT


def settings():
    """Three single lines then equal sums with relative 1 and i on each pair."""
    e = np.eye(3)
    return np.column_stack(
        [*e]
        + [
            (e[i] + z * e[j]) / np.sqrt(2)
            for i, j in ((0, 1), (0, 2), (1, 2))
            for z in (1, 1j)
        ]
    )


def split(data, y):
    """One question, at a chosen offset, on the physical guide with a vacancy."""
    g = c.Positive(data)
    edge = a.masks(data[0])[0]
    rates = []
    for row in s.LAYERS:
        x = y @ settings()
        x[edge] = np.outer(g.det, g.det) @ x[edge]
        rates.append(c.nanounits((abs(x) ** 2).sum(axis=(0, 1))))
        y = (g.layer(row) @ y.reshape(-1, 3)).reshape(-1, 5, 3)
    return rates


def rival(columns):
    """Design a split launch offline, then release at A with every contact open."""
    g = c.Positive()
    turns = [(g.layer(row), g.generator(row)) for row in s.LAYERS]
    take = np.repeat(g.data[0][:, -1] == 5, 5)

    def end(x):
        y = x * take
        return y / np.linalg.norm(y)

    def design(x):
        parts = []
        y = x
        for u, h in turns:
            parts.append(h @ y)
            y = u @ y
        z = parts.pop()
        for u, _ in turns[-2::-1]:
            z = parts.pop() + u.conj().T @ z
        return end(x - z / 16)

    x = end(columns[:, 0])
    for _ in range(3):
        x = design(x)
    data, trial = c.lift(x[:, None])
    assert not trial[data[0][:, -1] != 5].any()
    _, ys = c.lift(columns[:, :2])
    ref = ys.reshape(-1, 2)
    x = trial.ravel()
    guide = c.Positive(data)
    records = []
    for _ in range(2):
        # SWAP-even against an independently drawn equiprobable line.
        even = np.mean((1 + abs(ref.conj().T @ x) ** 2) / 2)
        rates = []
        for row in s.LAYERS:
            fields = np.sum(abs(x) ** 2 * guide.y)
            odd = [np.linalg.norm(x - guide.gates[k][0] @ x) ** 2 / 4 for k in row]
            rates.append(c.nanounits([fields, *odd]))
            u = guide.layer(row)
            x = u @ x
            ref = u @ ref
        records.append(dict(even=round(even * UNIT), visits=rates))
    return records


def read(mounted=False):
    previous = Path(a.__file__).with_suffix(".json").read_bytes()
    chart = s.wiring(mounted)
    assert all(json.loads(previous)[k] == v for k, v in chart.items())
    p, _, _, gap, ratio, keep = c.basis()
    ids = [int(i) for _, i, _ in keep]
    assert ids == list(np.argsort(p)[:3]) == [1643, 946, 773]
    assert min(gap) > 0.00003 and max(ratio) < 0.001
    assert max(ratio[ids]) < 1e-6
    assert min(np.delete(p - 80 * ratio - 1e-8, ids)) > 3.37
    columns = np.column_stack([v for _, _, v in keep])
    return dict(
        **chart,
        companion=json.loads(previous)["companion"],
        cuts_sha256=sha256(previous).hexdigest(),
        indices=ids,
        unit=UNIT,
        costs=c.nanounits(p[ids]),
        split=split(*c.lift(columns)),
        rival=rival(columns),
    )


verify = s.replay("costs", "split", "rival")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
