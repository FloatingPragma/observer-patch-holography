"""Tag and charge tests on the entire low stationary-price band."""

import numpy as np

from . import steady_floor as f
from . import steady_end as end

s = f.s
WITNESSES = ((3, (0, 1, 1, -1)), (0, (1, 0, 1, 1)))


def panels():
    g = s.Guide()
    w = g.data[0]
    sites = np.where(w == 1)[1].reshape(-1, 6)
    adjacent = (sites[:, 1::2] - sites[:, ::2] == 1).all(1)
    e, det, neutral, _ = end.banks(g)
    even = np.eye(5)
    for k in (0, 2, 4):
        even = even @ (np.eye(5) + g.signs[k]) / 2
    pattern = w[:, :9].reshape(-1, 3, 3)
    ok = ((pattern == 1).sum(2) == 2).all(1)
    charge = np.asarray(s.p.e.m.Q)[w] / 3
    frames = f.four()
    assert frames.shape == (4, 6300, 4)
    for v in frames:

        def gram(x):
            return x.conj().T @ x

        t = even @ v.reshape(-1, 5, 4)
        split = det.T @ v
        effects = dict(
            even=gram(t.reshape(-1, 4)),
            adjacent=gram(t[adjacent].reshape(-1, 4)),
            determinant=gram(split),
            neutral_cut=gram(split[neutral]),
            same=gram(e @ v) / 2,
        )
        for name, k in (("N", 4), ("P", 5)):
            accepted = ok & (w[:, 9] == k)
            x = t[accepted].reshape(-1, 4)
            effects[name] = gram(x)
            for i in range(3):
                selected = accepted & (pattern[:, i] == k).any(1)
                effects[name + str(i)] = gram(t[selected].reshape(-1, 4))
            for label, sites0 in (("core", [4]), ("shell", [2, 6])):
                q = charge[accepted][:, sites0].sum(1)
                effects[name + "_" + label] = x.conj().T @ (
                    x * np.repeat(q, 5)[:, None]
                )
        yield effects


def read(mounted=False):
    bank = list(panels())
    diagonals = []
    for stop in bank:
        diagonals.append(
            {
                k: np.rint(np.diag(m).real * s.UNIT).astype(int).tolist()
                for k, m in stop.items()
            }
        )
    controls = []
    for offset, vec in WITNESSES:
        v = np.asarray(vec) / np.linalg.norm(vec)
        controls.append(
            dict(
                offset=offset,
                vector=list(vec),
                rates={
                    k: round(float((v @ m @ v).real) * s.UNIT)
                    for k, m in bank[offset].items()
                    if k in ("N", "N_core", "N_shell")
                },
            )
        )
    return dict(
        **s.wiring(mounted), unit=s.UNIT, diagonals=diagonals, controls=controls
    )


verify = s.replay("diagonals", "controls")

if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
