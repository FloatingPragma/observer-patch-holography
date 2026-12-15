"""Predict the guide's frequencies and a second colour's first reports from neighbouring records."""

import json
from pathlib import Path

import numpy as np

from . import edge_action as a
from . import seven_flow as f
from ..row_27 import seven_probe as probe

OUT = Path(__file__).with_suffix(".json")
ALL = f.NAMES
STILL = ("B", "C", "CD", "BF", "AB", "BC")
EXTRA = ((8, "CD"), (8, "BF"))
HIDDEN = np.array(
    [[-12, -16, -26, 8, -16, 16, 0], [504, -58, 812, -544, -40, 96, -208]]
)


def directions():
    basis = [np.eye(7)]
    for j in range(1, 4):
        t = np.linalg.matrix_power(a.F, j)
        basis.extend([(t + t.conj().T) / 2, (t - t.conj().T) / (2j)])
    return np.einsum("ba,aij->bij", HIDDEN, np.stack(basis))


def route(last=18):
    keys = [(5, h) for h in ALL]
    for t in range(5, last + 1):
        if t > 5:
            keys.extend((t, e[0]) for e in a.LAYERS[(t - 1) % 4])
        keys.extend((t, e) for e in a.LAYERS[t % 4])
    # Two linear redundancies on this window.
    return [k for k in keys if k not in ((9, "B"), (10, "DE"))]


def effects(keys):
    out = []
    for t, h in keys:
        w = f.propagator(a.LAYERS, 5, t)
        v = w[ALL.index(h[0])]
        if len(h) == 2:
            v = v - w[ALL.index(h[1])]
        out.append(np.outer(v.conj(), v) / len(h))
    return np.stack(out)


def simulate(rho, keys):
    """Run the schedule forwards. No earlier terminal measurement on these copies."""
    snapshots = {5: rho}
    eye = np.eye(7)
    for t in range(5, max(k[0] for k in keys)):
        for e in a.LAYERS[t % 4]:
            i, j = map(ALL.index, e)
            swap = eye.copy()
            swap[[i, j]] = eye[[j, i]]
            gate = (eye + 1j * swap) / (1 + 1j)
            rho = gate @ rho @ gate.conj().T
        snapshots[t + 1] = rho
    values = []
    for t, h in keys:
        r = snapshots[t]
        i = ALL.index(h[0])
        val = r[i, i]
        if len(h) == 2:
            j = ALL.index(h[1])
            val = (val + r[j, j] - r[i, j] - r[j, i]) / 2
        values.append(val.real)
    return np.array(values)


def read(ops, rho):
    return np.einsum("aij,ji->a", ops, rho).real


def still_map():
    o, v, _ = a.modes()
    effects8 = effects([(8, h) for h in STILL])
    modes = np.einsum("ik,jk->kij", v, v.conj())
    matrix = np.stack([np.r_[1, read(effects8, r)] for r in modes], axis=1)
    return o, modes, np.linalg.inv(matrix)


def dual(ops):
    # Real trace pairing, using all Hermitian entries. The output is a linear rule on frequencies.
    flat = ops.reshape(len(ops), -1)
    a = np.hstack((flat.real, flat.imag))
    inv = np.linalg.pinv(a, rcond=1e-11)
    return (inv[:49].T + 1j * inv[49:].T).reshape(len(ops), 7, 7)


def solve(weights, ops):
    return np.einsum("a,aij->ij", weights, ops)


def receiver():
    return np.stack([probe.effects(a.LAYERS, z) for z in (1, 1j)])


def same_frequencies():
    return probe.oriented("AD") + 3 * probe.oriented("AG") + 2 * probe.oriented("EF")


def cases():
    x, y = directions()
    eye = np.eye(7)
    for name, m in (("X", x), ("Y", y)):
        for sign in (1, -1):
            yield f"{name}{sign:+d}", (eye + sign * m / 16) / 7, True
    for sign in (1, -1):
        yield f"L{sign:+d}", (eye + sign * same_frequencies() / 4) / 7, False
    # Nonstationary preparations, a coherent release plus two histories indistinguishable to the receivers.
    v = np.array([1, 1j, -1, 2, 1 - 1j, -1j, 1 + 1j])
    yield "coherent", np.outer(v, v.conj()) / np.vdot(v, v), False
    yield "history", (2 * eye + probe.H) / 14, False
    t = (
        sum(probe.oriented(e) for e in ("AE", "AG", "EF"))
        - probe.oriented("BD")
        - probe.oriented("BG")
    )
    yield "twin", (2 * eye + t) / 14, False


def report():
    o, modes, short = still_map()
    keys = route() + list(EXTRA)
    d = dual(effects(keys))
    receivers = receiver().reshape(-1, 7, 7)
    row = {}
    for name, rho, steady in cases():
        readings = simulate(rho, keys)
        recovered = solve(readings, d)
        np.testing.assert_allclose(recovered, rho, atol=1e-12)
        weights = read(modes, recovered)
        p = read(receivers, recovered)
        np.testing.assert_allclose(p, read(receivers, rho), atol=1e-12)
        six = simulate(rho, [(8, h) for h in STILL])
        if steady:
            np.testing.assert_allclose(short @ np.r_[1, six], weights, atol=1e-12)
        row[name] = dict(
            steady=steady,
            local=f.pack(readings),
            six=f.pack(six),
            weights=f.pack(weights),
            mean=round(float(o @ weights), 11),
            first=f.pack(p.reshape(2, 5)),
        )
    return dict(
        manifest_sha256=a.DATA["manifest_sha256"],
        unit="relative radians per four writes",
        scale=f.SCALE,
        order=[str(t) + h for t, h in keys],
        six_at_eight=list(STILL),
        first=["E7", "B9", "E11", "B13", "miss"],
        phases=["0", "pi/2"],
        cases=row,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
