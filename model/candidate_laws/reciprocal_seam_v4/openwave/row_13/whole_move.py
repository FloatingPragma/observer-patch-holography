"""Measure whole-guide singlet cuts together with the moving ordered tags."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import singlet_cuts as cuts

c = cuts.c
s = c.s


def transfer(data, k):
    """Two-word transfer probability for one local exchange of unlike labels."""
    w, _, _, fields = data
    q = np.asarray(c.mobile.m.Q)[w]
    new = fields[:, k] + q[:, k + 1] - q[:, k]
    omega = np.hypot(s.G, (fields[:, k] ** 2 - new**2) / 216)
    return (s.G * np.sin(omega) / omega) ** 2


def rates(data, y, minority):
    w = data[0]
    g = c.Positive(data)
    hole = (w == 0).argmax(1)
    edge, layout, tail, _ = cuts.masks(w)
    labels = (w[w != 0].reshape(-1, 3, 3) == minority).any(2)
    fixed = (w[:, [0, 1, 8, 9]] == 1).all(1)
    even = np.eye(5)
    for k in (0, 2, 4):
        even = even @ (np.eye(5) + g.signs[k]) / 2
    assert np.linalg.norm(even @ g.det) < 1e-12
    assert not np.any(layout & np.isin(hole, [4, 5]) & tail)

    # Read the four probes after A, B. Apply C to each actual first answer.
    x = (y @ s.probes()).reshape(-1, 4)
    for row in s.LAYERS[:2]:
        x = g.layer(row) @ x
    tagged = even @ x.reshape(-1, 5, 4)
    live = g.layer(s.LAYERS[2])
    wait = g.layer((8, 0))
    hop = transfer(data, 4)
    retain = np.ones(len(w))
    for k, inner in [(0, 1), (8, 8)]:
        retain *= np.where(w[:, inner] == 1, 1, 1 - transfer(data, k))
    assert retain[edge & np.isin(hole, [4, 5])].min() >= 0.25 - 1e-13

    out = []
    for start in (4, 5):
        side = (hole > 4) if start == 4 else (hole < 5)
        incident = hole == 9 - start
        histories = np.zeros((2, 2, 3, 4))
        protected = np.zeros(4)
        for order, label in enumerate(labels.T):
            passed = label & layout
            base = tagged * (passed & side)[:, None, None]
            for i in (0, 1):
                # i=1 rejects every cut. Retain coherence within either answer.
                first = (base * (edge == i)[:, None, None]).reshape(-1, 4)
                dark = (wait @ first).reshape(-1, 5, 4)
                assert np.linalg.norm(dark[~side]) < 1e-12
                last = (live @ first).reshape(-1, 5, 4)
                moved = last * (~side)[:, None, None]
                assert np.linalg.norm(moved[hole != start]) < 1e-12
                assert np.linalg.norm(moved[~passed]) < 1e-12
                assert np.linalg.norm(even @ moved - moved) < 1e-12
                p = (abs(moved) ** 2).sum(1)
                histories[i, 0, order] = p[~edge].sum(0)
                histories[i, 1, order] = p[edge].sum(0)
                # Independent local transfer law. With both ends initially
                # positive, every kept end assignment has just one predecessor.
                before = (abs(first.reshape(-1, 5, 4)) ** 2).sum(1)
                expected = (incident * hop)[:, None] * before
                assert max(abs(expected.sum(0) - p.sum(0))) < 1e-11
                if i:
                    assert max(abs(retain @ expected - edge @ p)) < 1e-11
                    assert max(abs(fixed @ expected - fixed @ p)) < 1e-11
                    protected += fixed @ p
        out.append(
            dict(
                start=start,
                whole_by_order=c.nanounits(histories[1, 1]),
                # First index is the earlier answer, second the later.
                histories=c.nanounits(histories.sum(axis=2)),
                fixed_ends=c.nanounits(protected),
            )
        )
    return out


def read(mounted=False):
    chart = s.wiring(mounted)
    chart["companion"] = cuts.m.route(11, mounted)["holders"][0]
    sources = {}
    for module in (c.mobile, c, cuts):
        path = Path(module.__file__).with_suffix(".json")
        raw = path.read_bytes()
        receipt = json.loads(raw)
        assert all(receipt[k] == v for k, v in chart.items() if k != "companion")
        sources[path.name] = sha256(raw).hexdigest()
    dn, yn, _ = c.mobile.lift()
    dp, yp = c.lift(np.column_stack([v for _, _, v in c.basis()[-1][:2]]))
    return dict(
        **chart,
        unit=s.UNIT,
        sources=sources,
        N=rates(dn, yn, 4),
        P=rates(dp, yp, 5),
    )


verify = s.replay("N", "P")

if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
