"""Energy-conserving transfer at the mobile guide's last contact."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import bmat, diags, eye, kron
from scipy.sparse.linalg import norm

from . import singlet_cuts as a

c, s = a.c, a.s
G = np.pi / 4
DELTA = 4 / 108
W = np.hypot(G, DELTA)
OFF = (G + 5 / 108) * np.eye(2)
HR = np.array([[DELTA, -G], [-G, -DELTA]]) + OFF
R = np.cos(W) * np.eye(2) - 1j * np.sin(W) / W * (HR - OFF)
LAYER = s.LAYERS[2]


def apparatus(g):
    """Whole orientation swap on CL, LC. Receiver index first."""
    w, _, _, fields = g.data
    cl = (w[:, -2] == 1) & (w[:, -1] == 5)
    lc = (w[:, -2] == 5) & (w[:, -1] == 1)
    assert np.all(fields[cl | lc, -3] == 2)
    assert np.all(fields[cl, -2] == 3) and np.all(fields[lc, -2] == -1)
    p, q = (diags(np.repeat(t, 5).astype(float)) for t in (cl, lc))
    sink = g.gates[8][0] @ q
    V = bmat([[g.eye - q, sink.T], [sink, g.eye - p]], format="csr")
    h = kron(eye(2), g.generator(LAYER)) + kron(HR, g.eye)
    assert norm(V.T @ V - eye(V.shape[0])) < 1e-11
    assert norm(V @ h - h @ V) < 1e-11
    return V


def split(g, x):
    y = x.reshape(-1, 5, x.shape[1]).copy()
    edge = a.masks(g.data[0])[0]
    y[edge] = np.outer(g.det, g.det) @ y[edge]
    return y.reshape(x.shape)


def prob(x):
    return np.sum(abs(x) ** 2, axis=0)


def ruler(x, y):
    """Sharp LC frequencies on fresh copies, angle unit fixed by the isolated contact."""
    out = []
    for _ in range(3):
        out.append(prob(y))
        x, y = R[0, 0] * x + R[0, 1] * y, R[1, 0] * x + R[1, 1] * y
    return np.array(out)


def transfer(g, V, Y, t):
    x = Y[:, :2] @ s.probes()
    initial = np.vstack((x, np.zeros_like(x)))
    u = np.exp(-1j * t) * (np.cos(t) * initial + 1j * np.sin(t) * (V @ initial))
    j, k = np.vsplit(u, 2)
    assert max(abs(prob(j) + prob(k) - 1)) < 1e-10
    # The receiver LC answer is paired with a terminal split.
    assert np.linalg.norm(k - split(g, k)) < 1e-10
    before = prob(split(g, x))
    after = prob(split(g, j)) + prob(k)
    resp = ruler(j, k)
    projections = abs(Y.conj().T @ j) ** 2 + abs(Y.conj().T @ k) ** 2
    rec = dict(
        receiver=c.nanounits(resp),
        split=c.nanounits([before, after]),
        even=c.nanounits((1 + projections) / 2),
    )
    visits = []
    blocks = [x, j, k]
    for i in [2, 3, 0, 1, 2]:
        layer = s.LAYERS[i]
        rates = []
        for v in blocks:
            rates.append(
                np.array(
                    [g.y @ abs(v) ** 2]
                    + [prob(v - g.gates[k][0] @ v) / 4 for k in layer]
                )
            )
        visits.append(c.nanounits([rates[0], rates[1] + rates[2]]))
        step = g.layer(layer)
        blocks = [step @ v for v in blocks]
    rec["visits"] = visits
    return rec


def report(data, y):
    g = c.Positive(data)
    V = apparatus(g)
    Y = y.reshape(-1, y.shape[-1])
    for row in s.LAYERS[:2]:
        Y = g.layer(row) @ Y
    return {
        name: transfer(g, V, Y, t)
        for name, t in [
            ("whole", np.pi / 2),
            ("plus", np.pi / 16),
            ("minus", -np.pi / 16),
        ]
    }


def header(mounted=False):
    out = s.wiring(mounted)
    for name in ("steady_floor", "band_cost", "slot_floor"):
        f = Path(__file__).with_name(name + ".json")
        rec = json.loads(f.read_bytes())
        assert rec["holders"] == out["holders"]
        out[name + "_sha256"] = sha256(f.read_bytes()).hexdigest()
    return dict(
        **out,
        unit=s.UNIT,
        companion=rec["companion"],
        blank=c.nanounits(ruler(np.ones((1, 1)), np.zeros((1, 1))).ravel()),
    )


def read(mounted=False):
    data, y, _ = c.mobile.lift()
    n = report(data, y)
    keep = c.basis()[-1]
    assert [k for _, k, _ in keep] == [1643, 946, 773]
    return dict(
        **header(mounted),
        N=n,
        P=report(*c.lift(np.column_stack([v for _, _, v in keep]))),
    )


verify = s.replay("N", "P")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
