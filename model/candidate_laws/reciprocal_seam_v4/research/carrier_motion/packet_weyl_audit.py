"""Independent ordered vacuum products on the four selected pairs and both triples."""

from itertools import product

import numpy as np

from . import joint_audit
from . import packet_audit as audit
from . import packet_weyl as app
from .outer_echo import EDGES, NAMES


def make(extra=()):
    raw = app.read("outer_returns")
    sign = app.read("packet_weyl_signs")
    table = app.read("light_weyl_plan")
    report = app.read("packet_weyl")
    selected = report["records"]["P"]["pairs"]
    assert selected == report["records"]["W"]["pairs"]
    idx = selected + [25, 26] + list(extra)
    order = raw["opened"][0]["order"]
    setup, survey = audit.instrument(raw)
    c, area, _, edges, base, pulse = setup
    _, _, flow, means, shift = survey
    e = np.vstack(([edges[s] for s in EDGES], np.zeros((6, len(pulse)))))
    b = np.zeros((14, len(area)))
    b[-6:, :6] = np.eye(6)
    weights = []
    angles = []
    for lab in "PW":
        h = np.array(table["records"][lab]["weights"])[:10]
        omega = app.read("light_weyl")["results"][lab]["loop_form"]
        # The exact commutator from measured incidence and field bracket.
        r = (c.T @ e.T).T
        form = 9 * h @ (r @ b.T - b @ r.T) @ h.T
        assert np.max(abs(form - omega)) < 1.1e-7
        for k in idx:
            word = sign["words"][k]
            weights.append(sum(g * h[i] for i, g in word))
            angles.append(
                sum(
                    a * g * form[i, j]
                    for t, (j, g) in enumerate(word)
                    for i, a in word[:t]
                )
            )
    w = np.asarray(weights)
    x = w @ e
    p = w @ b
    for step in range(6):
        v = (c.T @ x.T).T
        if step == 3:
            strict = (1 + np.exp(1j * x @ pulse)) / 2
        if step < 5:
            p += v / (3 * area)
            x -= (c @ p.T).T / 3
    lens = 3j * (v + 1j * p)
    assert np.linalg.norm(lens, axis=1).max() < 1
    worst = 0
    for home in NAMES:
        routes = [home]
        for group in order:
            routes += [
                s + e.replace(s[-1], "") for s in routes for e in group if s[-1] in e
            ]
            for n, s in enumerate(routes):
                if len(s) <= order.index(group) + 1:
                    routes[n] = s + s[-1]
        value = np.zeros(len(lens), complex)
        for route in routes:
            drives = []
            prices = []
            opts = []
            for n, group in enumerate(order):
                a, z = route[n : n + 2]
                (b1,) = [edge.replace(a, "") for edge in group if a in edge] or [a]
                opts.append(joint_audit.simplex(a != z) if a != b1 else ([0], [1]))
                for t in (a, b1):
                    f = shift[t] - shift[home]
                    drives.append(-2j * f @ flow[n] / 108)
                    prices.append(-f @ (f + 2 * means[home][n]) / 108)
            r = np.array(list(product(*(q[0] for q in opts))))
            u = np.stack([1 - r, r], axis=-1).reshape(len(r), 10)
            mass = np.prod(np.array(list(product(*(q[1] for q in opts)))), axis=1)
            amp = mass * np.exp(1j * u @ prices)
            op = np.vstack([-np.array(drives), lens, drives[::-1]])
            g = op.conj() @ op.T
            half = -np.triu(g, 1) - np.diag(np.diag(g) / 2)
            mid = slice(10, -10)
            v = u[:, ::-1]
            left = amp.conj()[:, None] * np.exp(
                np.sum((u @ half[:10, :10]) * u, axis=1)[:, None] + u @ half[:10, mid]
            )
            right = amp[:, None] * np.exp(
                np.sum((v @ half[-10:, -10:]) * v, axis=1)[:, None]
                + v @ half[mid, -10:].T
            )
            z = np.zeros(len(lens), complex)
            for i in range(0, len(u), 64):
                part = slice(i, i + 64)
                z += np.sum(
                    left[part] * (np.exp(u[part] @ half[:10, -10:] @ v.T) @ right),
                    axis=0,
                )
            value += z * np.exp(
                np.diag(half)[mid]
                + 1j * (x @ base[home] + w[:, :8] @ (shift[route[-1]] - shift[home]))
            )
        pred = value * strict * np.exp(-1j * np.array([angles, -np.array(angles)]))
        seen = np.asarray(sign["calibration"][home])[:, :, idx, :] * 2 / app.N - 1
        worst = max(
            worst,
            float(
                abs(
                    pred.reshape(2, 2, len(idx)) - seen[..., 0] - 1j * seen[..., 1]
                ).max()
            ),
        )
    assert worst < 2e-8
    return {
        "maximum_gap": worst,
        "selected": idx,
        "ordered_complex_comparisons": 36 * len(idx),
    }


if __name__ == "__main__":
    import json

    print(json.dumps(make()))
