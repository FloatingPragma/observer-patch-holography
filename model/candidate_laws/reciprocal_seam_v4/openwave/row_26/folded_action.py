"""Infer a conserved contact derivative from a sweep and one delayed repeat."""

from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from . import outer_mass as om, live_source

OUT = Path(__file__).with_suffix(".json")
UNIT = om.UNIT
LINKS = (4, 3, 2, 1, 2, 3, 4)
TURN = (False, True, False, True, True, False, True)


def scan():
    grid = np.arange(243).reshape((3,) * 5)
    f = np.eye(243)
    op = []
    for j, active in zip(LINKS, TURN, strict=True):
        idx = grid.swapaxes(j - 1, j).ravel()
        diff = (f - f[idx]) / 2
        op.append(f.conj().T @ diff)
        if active:
            f = f - (1 + 1j) * diff
    return f, np.array(op)


def calibrations():
    e = np.eye(243)[3 ** np.arange(4, -1, -1)]
    return np.vstack([e[:4], e[0] + e[1:4]])


def means(vec, ops):
    v = vec.T
    return (
        np.einsum("ji,kji->ik", v.conj(), ops @ v).real
        / (abs(v) ** 2).sum(axis=0)[:, None]
    )


def curvature(op, w):
    return 1j * sum(
        w[k] * w[j] * (op[k] @ op[j] - op[j] @ op[k])
        for j in range(7)
        for k in range(j)
    )


def read():
    f, op = scan()
    # Terminal calibrated colour repeat on a stopped copy after the prefix.
    rr = live_source.repeat_effect(False)
    s = np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]
    assert abs(3 * np.eye(9) - 4 * rr - (np.eye(9) - s) / 2).max() < 1e-12
    v = calibrations()
    r = np.array([(3 - means(x, op)) / 4 for x in [v, v @ f.T]])
    balance = 4 * (r[0] - r[1])
    w = 2 * np.r_[np.linalg.solve(balance[:6, :6], -balance[:6, 6]), 1]
    assert abs(w - np.rint(w)).max() < 1e-10
    w = np.rint(w).astype(int)
    mass = json.loads(om.OUT.read_bytes())
    ref, _, _, _ = om.t.j.prepare()
    psi, erased = om.s.st.launch()
    trials = dict(
        uniform=om.s.mono("00000"),
        ref=ref,
        psi=psi,
        blind=(ref + psi) / 2,
        erased=erased,
        shifted=om.s.mono("01111"),
    )
    reading = {}
    for name, rho in trials.items():
        rates = np.einsum("ijk,kj->i", op, rho).real
        total = rates @ w
        assert abs(total - mass["trials"][name]["total"] / UNIT) < 1e-9
        reading[name] = dict(repeats=om.s.pack((3 - rates) / 4), score=om.s.pack(total))
    h = curvature(op, w)
    return dict(
        chart=mass["chart"],
        outer_sha256=sha256(om.OUT.read_bytes()).hexdigest(),
        unit=UNIT,
        links=list(LINKS),
        active=list(TURN),
        launches=["0", "1", "2", "3", "0+1", "0+2", "0+3"],
        repeat=om.s.pack(r),
        slope_weights=w.tolist(),
        withheld=reading,
        control_missing_end=om.s.pack(balance @ (w - [0, 0, 0, 0, 0, 0, 1])),
        second_drift=om.s.pack(means(v, np.array([f.conj().T @ h @ f - h])).ravel()),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
