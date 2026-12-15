"""Terminal polarization recordings on the five fully occupied sites."""

import json
from math import sqrt
from pathlib import Path

import numpy as np
from ...cell import port_service
from . import five_reference as m

OUT = Path(__file__).with_suffix(".json")
RAYS = np.asarray(port_service())[:, :3, :3]
SLOTS = {0: [0, 1, 4], 4: [5, 8, 9]}
FIRST = {0: 11, 4: 6}
GRID = np.arange(243).reshape((3,) * 5)
SWAPS = [GRID.swapaxes(i, i + 1).ravel() for i in range(4)]


def full():
    weights = m.certificate()
    raw = []
    for v, w in zip(m.modes(), weights[:-1], strict=True):
        for u, a in m.e.frames():
            r = v.reshape((3,) * 5)
            for _ in range(5):
                r = np.tensordot(r, u.T, axes=(0, 0))
            raw.append(r.ravel() * sqrt(w * a))
    z = np.array(raw)
    return z.T @ z.conj() + weights[-1] * np.eye(243) / 243


def pooled(rho):
    # Average all collective diagonal clock powers, then cyclic shifts.
    words = np.indices(GRID.shape).reshape(5, -1)
    code = words.sum(axis=0) % 3
    z = rho * np.equal.outer(code, code)
    k = GRID[tuple((words + 1) % 3)]
    return (z + z[np.ix_(k, k)] + z[np.ix_(k[k], k[k])]) / 3


def replace(x, site, tag):
    if site == 4:
        return np.kron(x.reshape(81, 3, 81, 3).trace(axis1=1, axis2=3), tag)
    assert site == 0
    return np.kron(tag, x.reshape(3, 81, 3, 81).trace(axis1=0, axis2=2))


def inputs():
    x = pooled(full())
    yield "reference", x
    words = np.indices(GRID.shape).reshape(5, -1)
    for name, s, c in [
        ("sum", 1, True),
        ("difference", -1, True),
        ("dephased", 1, False),
    ]:
        yield name, m.e.shared_pointer.pointer(x, words, (1, 3), s, c)[1]
    for site in (0, 4):
        yield f"reset_{site}", replace(x, site, np.eye(3) / 3)
    yield "uniform", np.eye(243) / 243


def signal(x, site):
    rays = RAYS[SLOTS[4 - site]]

    def trial(tag):
        z = replace(x, site, tag)
        out = []
        for t in range(FIRST[site]):
            i = SWAPS[m.VISITS[t % 4]]
            h = z + 1j * z[i]
            z = (h - 1j * h[:, i]) / 2
            if t >= FIRST[site] - 2:
                if site == 4:
                    r = z.reshape(3, 81, 3, 81).trace(axis1=1, axis2=3)
                else:
                    r = z.reshape(81, 3, 81, 3).trace(axis1=0, axis2=2)
                out.append(
                    [np.einsum("kij,ji->k", p, r).real for p in (rays, rays.conj())]
                )
        return np.array(out)

    table = np.array([[trial(u), trial(u.conj())] for u in RAYS[SLOTS[site]]])
    # stop, sender setting, receiver setting, sender polarity, filter polarity
    return table.transpose(2, 0, 4, 1, 3)


def report():
    return dict(
        holders=list(m.SITES),
        visits=list(m.VISITS),
        settings=SLOTS,
        first=FIRST,
        scale=m.e.UNIT,
        records={n: {i: m.e.pack(signal(x, i)) for i in FIRST} for n, x in inputs()},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
