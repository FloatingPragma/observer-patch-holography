"""A charged line fixes the direction of the inverse two-port action."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import bmat, eye
from scipy.sparse.linalg import splu

from . import transfer_action as base

a, h = base.a, base.h
PHASES = (1, -1, 1j, -1j)


def inputs(mounted):
    chart = h.s.wiring(mounted)
    raw = Path(base.__file__).with_suffix(".json").read_bytes()
    prev = json.loads(raw)
    assert all(prev[k] == v for k, v in chart.items())
    for mod, key in ((a, "sign_action_sha256"), (h.clock, "sector_clock_sha256")):
        b = Path(mod.__file__).with_suffix(".json").read_bytes()
        assert prev[key] == sha256(b).hexdigest()
        prev = json.loads(b)
    b = Path(h.m.__file__).with_suffix(".json").read_bytes()
    assert sha256(b).hexdigest() == prev["sources"]["nine_meter.json"]
    x = json.loads(b)
    q = x["N"]["phase"] / x["unit"]
    near = prev["N"]["trials"][0]["first"] / prev["unit"]
    low = x["P"]["phase"] / x["unit"]
    return (
        dict(**chart, transfer_action_sha256=sha256(raw).hexdigest()),
        q,
        (q + near, low),
    )


def line(u, q):
    """Identify a calibrated isolated line without fitting to the port reports."""
    kin = splu((np.exp(-1j * q) * 1.00000001 * eye(u.shape[0]) - u).tocsc())
    v = np.random.default_rng(4723).normal(size=u.shape[0])
    for _ in range(4):
        v = kin.solve(v)
        v /= np.linalg.norm(v)
    z = np.vdot(v, u @ v)
    assert np.linalg.norm(u @ v - z * v) < 1e-12 and abs(z - np.exp(-1j * q)) < 2e-9
    return v, z / abs(z)


def sweep(g, label):
    mask = np.repeat(g.data[0][:, 9] == label, 5)
    a, b, c, d = [g.layer(active)[mask][:, mask] for active in h.m.LAYERS]
    return mask, d @ c @ b @ a


def boundary(v, ports, multiplier):
    """Measure neither eigenvector nor residue here. Solve the constrained action."""
    k = v.shape[0]
    m = bmat([[eye(k) - v / multiplier, -ports], [ports.conj().T, None]], format="csc")
    rhs = np.eye(k + 2)[:, -2:]
    response = splu(m).solve(rhs)
    assert np.linalg.norm(m @ response - rhs) < 1e-10
    return response[-2:]


def local_sign(g, x, t, pick):
    """Two terminal quadratures. x and t include the complete ten-holder chart."""
    field = g.data[0]
    lc = np.repeat((field[:, 8] == 5) & (field[:, 9] == 4), 5)
    swap = g.gates[8][0]
    rates = []
    for phase in (1, -1j):
        u = (x + phase * t) / np.sqrt(2)
        arms = np.stack([abs(u + z * (swap @ u)) ** 2 / 2 for z in (1, -1)])
        rates.append([arms[:, lc & mask].sum(1) for mask in (pick, ~pick)])
    return np.array(rates)


def held(g, x, t, pick):
    """Start with N only, book S8, phase the bystander, then compare to a P copy."""
    y = g.gates[8][0] @ x

    def even(u):
        # The unnormalized whole-guide even outcome. Keep both unread branches.
        return (np.vdot(u, u).real + abs(np.vdot(t, u)) ** 2) / 2

    return [even(np.where(pick, phase, 1) * y) for phase in PHASES] + [
        even(pick * y) + even((~pick) * y)
    ]


def panel(g, x, pick, mask, v, lines):
    moved = g.gates[8][0] @ x
    columns = np.column_stack([(moved * keep)[mask] for keep in (pick, ~pick)])
    rates = np.sum(abs(columns) ** 2, axis=0)
    y = columns / np.sqrt(rates)
    assert np.linalg.norm(y.conj().T @ y - np.eye(2)) < 1e-12
    out = []
    for t, z in lines:
        ref = np.zeros_like(x)
        # One phase convention for repeated two-line launches.
        ref[mask] = t * np.exp(-1j * np.angle(np.vdot(moved[mask], t)))
        launch = np.column_stack([x, ref])
        evolved = launch
        for layer in h.m.LAYERS:
            evolved = g.layer(layer) @ evolved
        signs = [local_sign(g, v0[:, 0], v0[:, 1], pick) for v0 in (launch, evolved)]
        d = boundary(v, y, z)
        c = y.conj().T @ t
        assert np.linalg.norm(c) > 0.015
        projection = np.eye(2) - np.outer(c, c.conj()) / np.vdot(c, c)
        assert np.linalg.norm(d / np.trace(d) - projection) < 1e-10
        out.append(
            dict(
                signs=a.record(signs),
                held=a.record(held(g, x, ref, pick)),
                inverse_1e8=np.rint(1e8 * np.stack([d.real, d.imag], axis=-1))
                .astype(int)
                .tolist(),
            )
        )
    return dict(opening=a.record(rates), lines=out)


def read(mounted=False):
    chart, q, chosen = inputs(mounted)
    g = h.s.Guide()
    n, u = sweep(g, 4)
    p, v = sweep(g, 5)
    x = np.zeros(g.eye.shape[0], complex)
    x[n], ref = line(u, q)
    v = v / ref
    lines = [line(v, target - q) for target in chosen]
    out = {}
    for key, label in (("positive", 1), ("upper", 4)):
        pick = np.repeat(g.data[0][:, 7] == label, 5)
        out[key] = panel(g, x, pick, p, v, lines)
    return dict(
        **chart,
        unit=a.UNIT,
        counts=[0, 4],
        held_layers=list(map(list, h.m.LAYERS)),
        targets=["closest", "least_duration"],
        **out,
    )


verify = h.s.replay("positive", "upper")
if __name__ == "__main__":
    h.s.p.e.cli(read, __file__, verify=verify)
