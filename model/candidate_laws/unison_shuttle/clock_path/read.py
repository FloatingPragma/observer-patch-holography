"""Independent signs after a reset. Predict from a receiver's records only."""

import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.special import rel_entr
from ...chime import ports
from ...unison_loom import connection, reader
from .. import records
from ..current.read import layers
from ..cycles.paths import arrangements
from ..quiet import read

HERE = Path(__file__).parent


def targets(info, tape, r, span, rounded=False):
    """Do not pass any sign outcome to this prediction."""
    m, left, right, a, b, c = arrangements(info, tape["lab"])
    mesh = connection.Mesh(info)
    np.testing.assert_array_equal(m.pair, mesh.ends)
    u = r["write"] - 1
    pre = tape["lo"][0] - tape["hi"][0]
    if rounded:
        pre = np.nextafter(pre, np.copysign(np.inf, pre))

    def turn(z):
        v = np.expm1(1j * np.sqrt(connection.S) * z / 2)[:, None, None]
        return np.eye(5) + v * ports.P[m.port] + v.conj() * ports.Q[m.port]

    # Predict two possible link histories, driven by the visible currents.
    flow = c - a
    lookup = {tuple(p): i for i, p in enumerate(m.pair.tolist())}
    gains = np.repeat(flow[u, None, :], 2, axis=0)
    gains[:, np.isin(m.pair, r["ring"]).all(1)] = 0
    for f, option in zip(gains, r["paths"]):
        path = option["path"]
        for i, j in zip(path, path[1:]):
            f[lookup[min(i, j), max(i, j)]] = 1 if i > j else -1
    L = turn(pre)
    E = np.zeros_like(L)
    for f in flow[:u]:
        L, E = mesh.step(L, E, f)
    links = [mesh.step(L, E, f) for f in gains]
    low = np.pi / 6
    axis = np.outer(ports.N[1], ports.N[1])
    tick = np.eye(5, dtype=complex)
    tick[:3, :3] = axis + np.exp(-1j * low) * (np.eye(3) - axis)
    tick[3:, 3:] *= np.exp(-1j * low * (3 + np.sqrt(5)) / 2)
    known = np.zeros(m.n, bool)
    w = np.zeros((2, m.n, 5, 1), complex)
    labels = []
    probs = []
    for t in range(u + 1, u + span + 1):
        turns = turn(tape["lo"][t] - tape["hi"][t])
        w = tick @ w
        moved = np.zeros(m.n, bool)
        for e in layers(m, left[t], right[t]):
            i, j = m.pair[e].T
            w[:, i] = turns[e] @ w[:, i]
            w[:, j] = connection.adj(turns[e]) @ w[:, j]
            h = e[(flow[t, e] != 0) & ((a[t, e] + b[t, e]) % 2 == 1)]
            if not len(h):
                continue
            i, j = m.pair[h].T
            moved[i] = moved[j] = True
            U = np.stack([pair[0][h] for pair in links])
            w[:, i], w[:, j] = connection.adj(U) @ w[:, j], U @ w[:, i]
            known[i], known[j] = known[j], known[i]
        ask = np.zeros(m.n, bool)
        ask[m.pair[flow[t] != 0].ravel()] = True
        assert not (moved & ~ask).any()
        pred = (
            abs(
                (w[:, :, 0, 0] + np.where(np.arange(m.n) % 2, -1j, 1) * w[:, :, 3, 0])
                / np.sqrt(2)
            )
            ** 2
        )
        np.testing.assert_allclose(pred[0, ~moved], pred[1, ~moved], rtol=0, atol=1e-13)
        homes = np.flatnonzero(known & moved)
        labels.extend((t, int(i)) for i in homes)
        probs.extend(pred[:, homes].T.tolist())
        w[:, ask] = reader.RESET[:, None]
        known[ask] = True
        if t < u + span:
            links = [mesh.step(U, V, flow[t]) for U, V in links]
    return np.array(labels, int).reshape(-1, 2), np.asarray(probs).reshape(-1, 2)


def measure(signs, p, b):
    if b:
        p = p[:, ::-1]
    if np.any((p <= 0) | (p >= 1)) or np.any(abs(signs) != 1):
        raise ValueError("invalid probability or no recorded sign")
    ll = np.log(np.where(signs[:, None] == 1, p, 1 - p))
    x, y = p.T
    return dict(
        signs=len(x),
        ll=float((ll[:, 0] - ll[:, 1]).sum()),
        expected=float((rel_entr(x, y) + rel_entr(1 - x, 1 - y)).sum()),
    )


def one(args):
    name, pin, rows = args
    info, tape, hands, seals = records.receive(read.ROOT, name, pin)
    assert seals == json.loads((read.ROOT / "receipts.json").read_bytes())[name]
    out = []
    for row in rows:
        r = row["launch"]
        h = row["horizon"]
        item = dict(write=r["write"], corner=r["corner"], horizon=h)
        out.append(item)
        if not h:
            continue
        labels, p = targets(info, tape, r, h)
        check, q = targets(info, tape, r, h, True)
        np.testing.assert_array_equal(labels, check)
        t, i = labels.T
        sel = ~np.isin(i, r["ring"])
        signs = hands[t, i]
        actual = read.truth(info, tape, r)
        assert actual == row["truth"]
        b = actual == "b"
        item.update(
            truth=actual,
            all=measure(signs, p, b),
            outside=measure(signs[sel], p[sel], b),
            rounded=measure(signs, q, b),
            rounded_outside=measure(signs[sel], q[sel], b),
        )
    return name, out


def run():
    plan = json.loads((read.HERE / "ambiguous.json").read_bytes())["quiet"]
    assert records.booking.digest(read.ROOT / "manifest.json") == plan["manifest"]
    pins = json.loads((read.ROOT / "manifest.json").read_bytes())["cases"]
    with ProcessPoolExecutor(max_workers=3) as pool:
        cases = dict(
            pool.map(
                one, [(k, pin, plan["cases"][k]["rows"]) for k, pin in pins.items()]
            )
        )
    return dict(manifest=plan["manifest"], cases=cases)


if __name__ == "__main__":
    data = run()
    (HERE / "signs.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    for name, items in data["cases"].items():
        print(
            name,
            [
                (
                    r["write"],
                    r["corner"],
                    r["all"]["signs"],
                    round(r["all"]["ll"], 2),
                    round(r["all"]["expected"], 2),
                    round(r["outside"]["ll"], 2),
                )
                for r in items
                if r["horizon"]
            ],
        )
