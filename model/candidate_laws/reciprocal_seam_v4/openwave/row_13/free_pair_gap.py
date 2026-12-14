"""Release the two mobile lines with no preparatory layout or charge tags."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import lu_factor, lu_solve

from . import separation_work as old

t = old.t
s = t.f.cuts.s
OUT = Path(__file__).with_suffix(".json")
ROOT = OUT.parent
N_PHASE = ROOT / "steady_floor.json"
P_PHASE = ROOT.parent / "row_14/mobile_charge.json"
UNIT = t.UNIT


def lines(side, chart):
    """Recover only the two calibrated lines by shifted inverse iteration."""
    positive = side == "P"
    g = t.f.cuts.c.Positive() if positive else s.Guide()
    angles = np.array(chart["angles" if positive else "phases"][:2]) / chart["unit"]
    d = s.drift(0.5 * g.y)
    right = g.layer(range(0, 9, 2), 0.5) @ d
    mid = d @ g.layer(range(1, 9, 2)) @ d
    result = []
    for a, theta in zip(
        [right.T, right.T] if positive else (right.T @ b for b in g.reflection()),
        angles,
        strict=True,
    ):
        v = (a.T @ (mid @ a)).toarray()
        m = v.real + 0.271 * v.imag
        z = np.exp(-1j * theta)
        m[np.diag_indices_from(m)] -= z.real + 0.271 * z.imag
        factor = lu_factor(m.T, overwrite_a=True)
        y = np.cos(np.arange(len(v)))
        for _ in range(4):
            y = lu_solve(factor, y)
            y /= np.linalg.norm(y)
        assert np.linalg.norm(v @ y - z * y) < 1e-9
        col = g.undo(a.conj() @ y)
        pivot = np.argmax(abs(col)) if positive else 0
        result.append(col * np.exp(-1j * np.angle(col[pivot])))
    out = np.column_stack(result)
    if positive:
        return t.f.cuts.c.lift(out)
    w, stride, _, _ = g.data
    marked = np.repeat(w, 2, axis=0)
    marked[np.arange(len(marked)), np.where(w == 4)[1]] = 0
    perm = np.argsort(marked @ stride)
    return t.f.whole_sweep.guide(side), np.repeat(out.reshape(-1, 5, 2), 2, axis=0)[
        perm
    ] / np.sqrt(2)


def effects(side, chart, layers):
    g, _ = t.f.panel(side)
    guide, x = lines(side, chart)
    assert all(np.array_equal(a, b) for a, b in zip(g.data, guide, strict=True))
    ids, ray = old.selected(g, side)
    selected = t.facts(t.gram(ray @ x[ids]))
    a = x.reshape(-1, 2)
    assert np.linalg.norm(a.conj().T @ a - np.eye(2)) < 1e-10
    nxt = a
    for links in t.f.LAYERS:
        nxt = g.layer(links) @ nxt
    eig = np.diag(a.conj().T @ nxt).copy()
    eig /= abs(eig)
    assert np.linalg.norm(nxt - a * eig) < 2e-11
    angles = chart["angles" if side == "P" else "phases"][:2]
    assert max(abs(eig - np.exp(-1j * np.array(angles) / chart["unit"]))) < 1e-9
    data, src = t.extension(g, side)
    w, _, _, cuts = data
    price = (cuts**2).sum(1)
    floor = int(min(price[src]))
    even = (w[:, 5] == w[:, 6]) & ((w[:, 5] != 1) | ((w[:, :5] == 1).sum(1) % 2 == 0))
    # A sufficient component of the lowest price. No other initial cuts are read.
    minimum = t.gram(ray @ x[(price[src] == floor) & even[src]])
    tag = np.logical_or.reduce(t.groups(w, 4 if side == "N" else 5))
    gap = (w[:, 0] == 4) & (w[:, 1] == 0)
    eligible = gap & tag & even
    odd = t.gram((a - g.gates[3][0] @ a) / 2)
    electric = a.conj().T @ (np.repeat(price[src] / 432, 5)[:, None] * a)
    trials = dict(
        selected=selected,
        least=floor,
        least_hit=t.facts(minimum),
        odd=t.facts(odd),
        electric=t.facts(electric),
    )
    assert price.max() < 432 and price[gap].min() == floor
    v = np.zeros((len(w), 5, 2), complex)
    v[src] = x
    tr = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in g.signs]
    gates = [t.m.gate(k, data, tr) for k in range(11)]
    phase = np.exp(-1j * price / 108)[:, None, None]
    dest = data[2].searchsorted(
        data[2] + (w[:, 6] - w[:, 5]) * (data[1][5] - data[1][6])
    )
    pair = (w[:, 5] == 1) & (w[:, 6] == 1)
    rank = (w[:, :5] == 1).sum(1)

    def energy(v):
        swapped = v[dest]
        for k, sign in enumerate(g.signs):
            mask = pair & (rank == k)
            swapped[mask] = sign @ v[mask]
        return dict(
            electric=t.facts(t.gram(np.sqrt(price[:, None, None] / 432) * v)),
            odd=t.facts(t.gram((v - swapped) / 2)),
        )

    for key, rates in energy(v).items():
        assert max(abs(np.array(rates) - trials[key])) < 2
    for n, links in enumerate(layers * 3, 1):
        v *= phase
        for k in links:
            gates[k](v)
        if n % 4 == 0:
            assert abs(t.gram(v) - np.eye(2)).max() < 1e-10
            trials[str(n)] = dict(
                **energy(v),
                gap=t.facts(t.gram(v[gap])),
                tagged=t.facts(t.gram(ray @ v[eligible])),
                third=t.facts(t.gram(ray @ v[eligible & (price <= 36)])),
                bottom=t.facts(t.gram(ray @ v[eligible & (price == floor)])),
            )
    v.fill(0)
    v[src] = x
    for n, links in enumerate(layers * 3, 1):
        v *= phase
        for k in links:
            if k or n not in (5, 9):
                gates[k](v)
    assert not v[w[:, 0] == 4].any()
    trials["held_gap"] = t.facts(t.gram(v[gap]))
    return trials


def read():
    paths = [N_PHASE, P_PHASE, old.OUT]
    n, p, prev = [json.loads(f.read_bytes()) for f in paths]
    assert prev["manifest"] == p["manifest"] == n["manifest"]
    chart = t.m.route(12, False)
    assert prev["holders"] == chart["holders"] and prev["layers"] == chart["layers"]
    assert s.wiring(False)["manifest"] == prev["manifest"]
    result = dict(
        inputs={f.name: sha256(f.read_bytes()).hexdigest() for f in paths}, unit=UNIT
    )
    for side, chart in [("N", n), ("P", p)]:
        row = effects(side, chart, prev["layers"])
        assert max(abs(np.array(row["selected"]) - prev[side]["selected"])) < 16
        result[side] = row
    return result


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
