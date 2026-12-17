"""Numerical discovery only. witness.py audits integer certificates independently."""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from ...consensus import response
from .. import compare as c
from ..forecast.issue import RADII

HERE = Path(__file__).resolve().parent


def columns(radii=RADII):
    S = []
    labels = []
    reg, w, rows, _ = c.sharp.replay()
    pairs, _, _ = c.sharp.holding(w, rows)
    words = np.array([w[i] for i, j, d in pairs for i in (i, j)])
    sites = reg["sites"]
    sub = [c.sites_at(r) for r in radii]
    r = np.array(list(map(float, radii)))
    g = np.pi / 4
    p = np.array([(d - 1) / (2 * d - 1) for _, _, d in pairs])[:, None, None]
    for home in (1113, 1118):
        root, route, steps, _ = response.topology(response.tree(reg), home)
        for j in (-4, 4, -3, 3):
            v = np.zeros((len(words), 15))
            for x, y, k, s in route:
                v[:, y] = v[:, x] + j * (j + 2 * s * words[:, k]) / 108
            gates = []
            for group in steps:
                u = np.eye(15)[None, :, :] * np.exp(-1j * v)[:, None, :]
                for x, y in group:
                    q = (v[:, y] - v[:, x]) / 2
                    z = np.sqrt(g * g + q * q)
                    f = np.exp(-1j * ((v[:, x] + v[:, y]) / 2 + g))
                    b = 1j * np.sin(z) / z
                    u[:, x, x] = f * (np.cos(z) + q * b)
                    u[:, y, y] = f * (np.cos(z) - q * b)
                    u[:, y, x] = u[:, x, y] = f * b * g
                gates.append(u)
            m = np.zeros_like(v, dtype=complex)
            m[:, root] = 1
            ps = []
            for t in range(32):
                for u in gates:
                    m = (u @ m[:, :, None])[:, :, 0]
                ps.append(abs(m) ** 2)
            ps = np.stack(ps, axis=1)
            for inside in (True, False):
                slopes = []
                for a in sub:
                    i = [k for k, b in enumerate(sites) if (b in a) == inside]
                    z = [k for k in range(15) if k not in i]
                    x = np.concatenate(
                        (ps[:, :, i], ps[:, :, z].sum(axis=-1, keepdims=True)), axis=-1
                    )
                    base = x[::2]
                    shift = x[1::2]
                    q = shift * p + base * (1 - p)
                    slopes.append(
                        -((shift - base) * np.log(np.maximum(q, 1e-320))).sum(axis=-1)
                    )
                s = np.stack(slopes, axis=2)

                S.append(s)
                labels.extend((home, j, inside, n) for n in range(1, 33))
    data = np.concatenate(S, axis=1)
    u = np.max(abs(data), axis=(0, 2)) > 1e-10
    ss = data[:, u]
    f = np.diff(ss * r, axis=2, prepend=0) / np.diff(r**2, prepend=0)
    gap = np.diff(f, axis=2, prepend=0)
    return (np.array(labels)[u], gap.transpose(0, 2, 1).reshape(-1, ss.shape[1]))


def solve(labels, A, name):
    cut = {"inside": 1, "outside": 0}.get(name)
    mask = labels[:, 2] == cut if cut is not None else np.ones(len(labels), bool)
    a = A[:, mask]
    n = a.shape[1]
    scale = np.ones(n) if name == "mixed" else np.max(abs(a), axis=0)
    a = a / scale
    last = a.reshape(98, len(a) // 98, -1).sum(axis=1)
    B = np.empty((0, n))
    if name == "same_total":
        B = last[1:] - last[0:1]
    elif name == "inside_R4":
        B = a[5::6]
    res = linprog(
        np.r_[np.zeros(n), -1],
        np.c_[-a, np.ones(len(a))],
        np.zeros(len(a)),
        np.vstack([np.r_[np.ones(n), 0], np.c_[B, np.zeros(len(B))]]),
        np.r_[1, np.zeros(len(B))],
        bounds=[(0, None)] * n + [(None, None)],
        method="highs-ipm",
        options={
            "dual_feasibility_tolerance": 1e-9,
            "primal_feasibility_tolerance": 1e-9,
        },
    )
    assert res.success, res.message
    print(name, res.fun, flush=True)
    if name == "mixed":
        x = res.x[:-1]
        den = 1000000
        ticks = np.round(den * x).astype(int)
        ticks[np.argmax(ticks)] += den - sum(ticks)
        assert np.min(A @ ticks) > 300
        print("support", sum(ticks > 0), "margin", np.min(A @ ticks), flush=True)
        return [[*q.tolist(), int(w)] for q, w in zip(labels, ticks, strict=True) if w]
    y = np.round(-res.ineqlin.marginals * 10**13).astype(int)
    z = np.round(res.eqlin.marginals[1:] * 10**13).astype(int)
    g = y @ a + z @ B
    print(
        "max",
        g.max(),
        "npos",
        sum(y > 0),
        "sum",
        y.sum(),
        "eq",
        abs(z).sum(),
        flush=True,
    )
    assert np.max(g) < 0 and np.min(y) >= 0
    return {"y": [[i, int(k)] for i, k in enumerate(y) if k], "z": z.tolist()}


if __name__ == "__main__":
    labels, A = columns()
    out = {}
    for name in ("mixed", "inside", "outside", "same_total", "inside_R4"):
        out[name] = solve(labels, A, name)
        (HERE / "certificate.json").write_text(
            json.dumps(out, separators=(",", ":")) + "\n"
        )
    with_seventh = (*RADII, c.F(13, 5))
    labels, expanded = columns(with_seventh)
    cert = solve(labels, expanded, "seventh")
    (HERE / "outer.json").write_text(
        json.dumps({"k": 7, "proof": cert}, separators=(",", ":")) + "\n"
    )
