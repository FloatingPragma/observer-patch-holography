"""Read the free turn across unequal waits with an unspecified positive output."""

from argparse import ArgumentParser
import json
from pathlib import Path
import numpy as np
from . import replay, travel as t, scores
from .generate import ARMS, KEYS

CELLS = 1024
TOP = np.sqrt(0.5)
AXIS = np.zeros((5, 5))
AXIS[:3, :3] = t.clock.AXIS
HIGH = np.diag([0.0, 0.0, 0.0, 1.0, 1.0])
LOW = np.eye(5) - AXIS - HIGH


def histories(info, tape, signs):
    g = t.reader.layout(info)
    codes = t.sphere._codes(info).reshape(g.n, -1, 3).astype(int)
    delta = tape["lo"][:6] - tape["hi"][:6]
    routes = []
    electric = np.zeros((len(g.pair), 5, 5), complex)
    for k, d in enumerate(delta):
        pulse = t.reader.pulses(t.ports.H[g.port], d * np.sqrt(t.reader.S) / 2)
        if k == 0:
            link = pulse.copy()
        r = t.route(g, codes[:, k], pulse, link)
        routes.append(r)
        np.testing.assert_array_equal(r.read, signs[k] != 0)
        if k + 1 < len(delta):
            _, grad = t.reader.loops_and_gradient(g, link)
            electric += r.gain[:, None, None] * t.reader.Y - t.reader.H * grad
            link = link @ t.reader.drift(electric)
    return routes


def pairs(routes, signs):
    waiting = (routes[0].hops > 0) & (signs[0] > 0)
    total = int(waiting.sum())
    rows = []
    for k, r in enumerate(routes[1:], start=1):
        # A non-triggering address cannot be incident to a swap.
        end = np.flatnonzero(r.read & waiting[r.origin])
        start = r.origin[end]
        steps = np.broadcast_to(np.eye(5, dtype=complex), (len(end), 4, 5, 5)).copy()
        for j in range(1, k):
            if np.any(routes[j].read[start]) or np.any(
                routes[j].origin[start] != start
            ):
                raise ValueError("earlier read")
            steps[:, j - 1] = t.ADJ(routes[j].matrix[start])
        q = (t.ADJ(r.matrix[end]) @ t.rays(end)[..., None])[..., 0]
        rows.append(
            dict(
                start=start,
                age=np.full(len(end), k),
                turns=steps,
                q=q,
                y=signs[k, end] > 0,
            )
        )
        waiting[start] = False
    if sum(len(x["q"]) for x in rows) + waiting.sum() != total:
        raise ValueError("duplicated trial")
    return rows, int(waiting.sum())


def back(d, h, mode, only_last=False):
    """Absorb the first turn into the arbitrary initial density."""
    a, b, c = np.exp(1j * t.OMEGA[mode] * h)
    step = a * AXIS + b * LOW + c * HIGH
    q = d["q"].copy()
    for j in range(4, 0, -1):
        sel = d["age"] > j
        if not sel.any():
            continue
        v = q[sel]
        if only_last:
            active = d["age"][sel] == j + 1
            v[active] = v[active] @ step.T
        else:
            v = v @ step.T
        q[sel] = (d["turns"][sel, j - 1] @ v[..., None])[..., 0]
    return q


def exclusion(q, p, y, group, budget):
    w = np.zeros(len(y))
    upper = 0.0
    a, b = np.triu_indices(5, 1)
    for g in (0, 1):
        s = group == g
        if not s.any():
            continue
        h = q[s]
        off = h[:, a] * h[:, b].conj()
        X = np.column_stack([abs(h) ** 2, off.real, off.imag])
        # Any coefficients give a valid witness. The eigenvalue bounds leakage.
        coef = np.linalg.lstsq(X.T @ X, X.T @ p[s], rcond=1e-10)[0]
        w[s] = p[s] - X @ coef
        matrix = (h.T * w[s]) @ h.conj()
        upper += np.linalg.eigvalsh(matrix)[-1]
    obs = float(w @ y)
    err = scores.tolerance(w) + 1.0e-7
    pad = float(abs(w) @ budget)
    return dict(
        observed=obs,
        upper=float(upper),
        allowance=err,
        pad=pad,
        keep=bool(obs <= upper + err + pad),
    )


def invert(rows, unread, law, cells=CELLS):
    mode = "loom" if law == "loom" else "spindle"
    full = scores.combined(rows)

    def take(sel):
        return {k: x[sel] for k, x in full.items()}

    def forecast(d):
        ready = (
            t.rays(d["start"])
            if law == "projection"
            else np.tile(t.BASE, (len(d["start"]), 1))
        )
        v = t.advance(ready, mode)
        return abs(np.sum(back(d, 1 / 3, mode).conj() * v, axis=1)) ** 2

    immediate = take(full["age"] == 1)
    control = exclusion(
        immediate["q"],
        forecast(immediate),
        immediate["y"],
        immediate["start"] % 2,
        np.zeros(len(immediate["q"])),
    )
    d = take(full["age"] >= 2)
    p = forecast(d)
    zero = np.zeros(len(p))

    def compare(h, only_last=False, width=0.0):
        q = back(d, h, mode, only_last)
        bound = (d["age"] - 1) * np.ptp(t.OMEGA[mode]) * width / 4 if width else zero
        return exclusion(q, p, d["y"], d["start"] % 2, bound)

    keep = np.array(
        [
            compare(h, width=TOP / cells)["keep"]
            for h in TOP * (np.arange(cells) + 0.5) / cells
        ]
    )
    edges = np.flatnonzero(np.diff(np.r_[False, keep, False].astype(int)))
    return dict(
        counts=np.bincount(full["age"], minlength=6)[1:].tolist(),
        unread=unread,
        positive=int(d["y"].sum()),
        expected=float(p.sum()),
        immediate=control,
        stopped=compare(0.0),
        only_last=compare(1 / 3, True),
        native=compare(1 / 3),
        retained=(edges.reshape(-1, 2) * TOP / cells).tolist(),
    )


def run(root):
    saved = json.loads(Path(__file__).with_name("measured.json").read_bytes())
    rows = {a: [] for a in ARMS}
    unread = {a: 0 for a in ARMS}
    ledgers = {}
    for key in KEYS:
        ledgers[key], packets = replay.matched(root, key)
        routes = histories(*packets["projection"])
        for arm in ARMS:
            records, remaining = pairs(routes, packets[arm][2])
            rows[arm].extend(records)
            unread[arm] += remaining
    pins = replay.manifests(ledgers)
    if pins != saved["pins"]:
        raise ValueError("different panel")
    return dict(
        cells=CELLS, **{arm: invert(rows[arm], unread[arm], arm) for arm in ARMS}
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    opt = p.parse_args()
    print(json.dumps(run(opt.root), allow_nan=False, indent=2))
