"""One terminal detector for every spatial singlet division of the mobile nine."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..row_14 import mobile_charge as c

s = c.s
m = c.mobile.m


def masks(w):
    occupied = w[w != 0].reshape(-1, 9)
    edge = (occupied[:, 0] == 1) & (occupied[:, -1] == 1)
    grouped = ((occupied.reshape(-1, 3, 3) == 1).sum(2) == 2).all(1)
    hole = np.where(w == 0)[1]
    inside = (hole > 0) & (hole < 9)
    n = ((w == 1) & (np.arange(10) < hole[:, None])).sum(1)
    tail = inside & ((n == 0) | (n == 6))
    triple = n == 3
    return edge, grouped, tail, triple


def panel(data, y):
    g = c.Positive(data)
    edge, grouped, tail, triple = masks(data[0])
    even = np.eye(5)
    for k in (0, 2, 4):
        even = even @ (np.eye(5) + g.signs[k]) / 2
    assert np.linalg.norm(even @ g.det) < 1.0e-12
    stops = []
    start = y.copy()
    marked = y.copy()
    for row in s.LAYERS:
        x = y @ s.probes()
        det = abs(np.einsum("i,jik->jk", g.det, x)) ** 2
        prob = (abs(x) ** 2).sum(1)
        tag = (abs(even @ x) ** 2).sum(1)
        rates = dict(
            split=prob[~edge].sum(0) + det[edge].sum(0),
            gap=prob[tail].sum(0) + det[triple].sum(0),
            full_tag=tag[edge & grouped].sum(0),
            full_layout=prob[edge & grouped].sum(0),
            gap_safe_tag=tag[~tail & grouped].sum(0),
            rank_only=det.sum(0),
        )
        stops.append(
            {k: np.rint(s.UNIT * q).astype(int).tolist() for k, q in rates.items()}
        )
        # One binary question per stop. On the kept branch no location,
        # partition or colour label has been copied into the record.
        marked[tail] = 0
        marked[triple] = (np.eye(5) - np.outer(g.det, g.det)) @ marked[triple]
        gate = g.layer(row)
        marked = (gate @ marked.reshape(-1, 2)).reshape(-1, 5, 2)
        y = (gate @ y.reshape(-1, 2)).reshape(-1, 5, 2)
    z = np.einsum("ijk,ijk->k", start.conj(), y)
    assert np.linalg.norm(y - start * z) < 1e-10
    kept = even @ marked[~tail & grouped]
    rates = (abs(kept @ s.probes()) ** 2).sum(axis=(0, 1))
    return dict(stops=stops, four_then_tag=np.rint(rates * s.UNIT).astype(int).tolist())


def read(mounted=False):
    pn, yn, _ = c.mobile.lift()
    p, _, _, _, _, keep = c.basis()
    assert [k for _, k, _ in keep[:2]] == np.argsort(p)[:2].tolist()
    pp, yp = c.lift(np.column_stack([v for _, _, v in keep[:2]]))
    chart = s.wiring(mounted)
    chart["companion"] = m.route(11, mounted)["holders"][0]
    raw = Path(c.__file__).with_suffix(".json").read_bytes()
    source = json.loads(raw)
    assert all(source[k] == v for k, v in chart.items())
    return dict(
        **chart,
        unit=s.UNIT,
        mobile_sha256=sha256(raw).hexdigest(),
        N=panel(pn, yn),
        P=panel(pp, yp),
    )


verify = s.replay("N", "P")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
