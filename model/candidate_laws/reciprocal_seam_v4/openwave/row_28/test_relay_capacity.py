"""Rebuild the binary channels with v4 sector matrices and the deposited chart."""

from fractions import Fraction as F
from itertools import pairwise
import json

import numpy as np

from ...dynamics import Sector
from ..slice202 import guide_alias
from . import relay_capacity as c


def setup():
    data = c.read()
    assert json.loads(c.OUT.read_text()) == data
    guide, _, _, _ = guide_alias.setup()
    assert len(data["starts"]) == 47
    for i in data["starts"]:
        path = guide["source_offsets"][i : i + 6]
        order = np.argsort(guide["priorities"][i : i + 5])
        edges = [list(pairwise(path))[j] for j in order]
        model = Sector(edges, dict.fromkeys(path, 0), [0] * 5)
        assert [sorted(order[list(k)]) for k in model.layers] == [[1, 3], [0, 2, 4]]
    return data["first_offsets"], [
        list(pairwise(data["first_offsets"]))[j] for j in np.argsort(data["priorities"])
    ]


def test_measured_support():
    sites, edges = setup()
    marks = []
    for x in range(64):
        model = Sector(
            edges, dict(zip(sites, [4 * int(k) for k in f"{x:06b}"])), [0] * 5
        )
        row = np.zeros(32)
        for w, p in model.distribution(3).items():
            visible = [w[model.owners.index(s)] for j, s in enumerate(sites) if j != 3]
            row[int("".join(str(i // 4) for i in visible), 2)] += p
        np.testing.assert_allclose(
            row, np.array(c.channel(x)) / 128, rtol=0, atol=1e-13
        )
        active = set(np.flatnonzero(row > 1e-9))
        assert active.intersection(c.HIT)
        if x in c.CODE:
            assert all(active.isdisjoint(old) for old in marks)
            marks.append(active)
    assert len(marks) == 6
    assert F(c.read()["second_moment"]) == F(75071, 7680)


def test_coherent_control():
    sites, edges = setup()
    model = Sector(edges, dict(zip(sites, [0, 0, 0, 4, 4, 4])), [0] * 5)
    eye = np.eye(20)
    u = np.column_stack([model.evolve(3, v) for v in eye])
    assert (
        len(
            {
                w[: model.owners.index(sites[3])]
                + w[model.owners.index(sites[3]) + 1 :]
                for w in model.words
            }
        )
        == 20
    )
    for v in eye:
        np.testing.assert_allclose(
            model.evolve(3, u.conj().T @ v), v, atol=2e-13, rtol=0
        )
