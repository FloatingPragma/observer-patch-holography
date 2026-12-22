"""Use the original closing values until a home would change its next list."""

import json
import numpy as np
from . import read, select
from ...chime import ports
from ...unison_loom import connection, reader
from ...unison_shuttle import law
from ..compass import archive

HERE = select.HERE


def carry(info, tape, close, edge):
    mesh = connection.Mesh(info)
    layout = reader.layout(info)
    np.testing.assert_array_equal(mesh.ends, layout.pair)
    a, b = mesh.ends.T
    base = law.appointments(info)
    lookup = {tuple(pair): i for i, pair in enumerate(mesh.ends)}
    # The initial visits have the original tie order.
    peers0 = np.array(base[0])
    address = np.array(
        [
            [lookup[tuple(sorted((home, k)))] for k in row]
            for home, row in enumerate(peers0)
        ]
    )
    opening = tape["lo"][0] - tape["hi"][0]
    opening[edge] *= -1
    data = []
    for diff in (tape["lo"][0] - tape["hi"][0], opening):
        u = reader.pulses(ports.H[layout.port], diff / np.sqrt(12))
        data.append([u.copy(), np.zeros_like(u), u.copy(), np.zeros_like(u)])
    common = 1
    error = 0.0
    gap = np.inf
    changes = []
    for t, words in enumerate(read.journal(info)[:10]):
        lab = tape["lab"][t]
        gain = words[a, (lab[a] == b[:, None]).argmax(1)].astype(int)
        gain = gain // 3 % 3 - gain // 27
        loads = words[:, -1].astype(int) // 3 % 3
        values = []
        for k, (u, e, v, f) in enumerate(data):
            u, e = mesh.step(u, e, gain)
            _, force = reader.loops_and_gradient(layout, v)
            f += gain[:, None, None] * reader.Y - reader.H * force
            v = v @ reader.drift(f)
            error = max(error, float(np.max(abs(u - v))), float(np.max(abs(e - f))))
            data[k] = u, e, v, f
            values.append(connection.central(e))
        change = values[1] - values[0]
        changes.append(change)
        predicted = close[t] + change
        delta = loads[a] - loads[b]
        score = (delta * predicted - abs(delta) / 2)[address]
        for i, j in ((0, 1), (0, 2), (1, 2)):
            neq = (delta[address[:, i]] != 0) | (delta[address[:, j]] != 0)
            gap = min(
                gap, float(np.min(abs(score[neq, i] - score[neq, j]), initial=np.inf))
            )
        visits = np.take_along_axis(
            peers0, np.argsort(-score, axis=1, kind="stable"), axis=1
        )
        np.testing.assert_array_equal(visits, law.priority(base, loads, predicted)[0])
        np.testing.assert_array_equal(
            tape["lab"][t + 1], law.priority(base, loads, close[t])[0]
        )
        if not np.array_equal(visits, tape["lab"][t + 1]):
            break
        common += 1
    if gap < 1e-7 or error > 1e-9:
        raise ValueError("unstable ranking", gap, error)
    changed = np.flatnonzero(np.any(visits != tape["lab"][t + 1], axis=1))
    return (
        dict(through=common, first_homes=changed.tolist(), gap=gap, error=error),
        np.stack(changes),
        visits,
    )


def report():
    current = select.report()
    result = {}
    with np.load(HERE / "closing.npz") as f:
        for key, counts in current["counts"].items():
            if not counts[2]:
                continue
            info, tape = archive.inputs(key)
            edges = np.flatnonzero(select.compare(info, tape["lab"])[0][2])
            result[key] = {str(e): carry(info, tape, f[key], int(e))[0] for e in edges}
    selected = next(
        (
            dict(key=k, even=int(e), horizon=item["through"])
            for target in (11, 7)
            for k, rows in result.items()
            if k != current["choice"]["key"]
            for e, item in rows.items()
            if item["through"] >= target
        ),
        None,
    )
    return dict(
        plan=select.digest(HERE / "PRIORITY_PLAN.md"),
        close=select.digest(HERE / "closing.npz"),
        forecasts=result,
        choice=selected,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
