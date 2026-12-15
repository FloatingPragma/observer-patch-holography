"""Audit the joint-probability witness directly on the two incoming basis words."""

import json
from pathlib import Path

import numpy as np
import pytest

from ....runner import check
from . import reception as m


def test_reception_banks():
    data = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    check(m.read(), data)
    links = m.fork.m.waves.wiring(False)
    for row in data["panels"]:
        f = row["field"]
        s = m.fork.with_upper(m.fork.prepare(links, f, -3-f), f)
        records = row["trials"]
        for stop in ("one", "held"):
            assert records[stop]["minor"][0] <= 0 <= records[stop]["minor"][1]
            rates = records[stop]["rates"]
            assert rates[2] == rates[3] == rates[4] == rates[5]
        assert records["joined"]["minor"][1] < -.0039
        assert records["neutral_off"]["minor"][1] < -.019
        assert records["marked"]["minor"][0] > .011
        # Reconstruct the two Kraus matrices for reception from explicit
        # final words. The upper is outside, at C or D.
        a, b, c, d, e = (s.owners.index(j) for j in
                         (m.fork.A, m.fork.B, m.fork.C, m.fork.D, m.fork.E))
        start = m.inputs(s)[:, :2]
        assert np.allclose(start.T.conj() @ start, np.eye(2))
        centre = m.clock.expm(-1j*s._generator([0]))
        hold = m.clock.expm(-3j*s._generator([2, 3]))
        outgoing = centre @ hold @ centre @ start
        maps = []
        for upper in (c, d):
            rows = []
            for lower in (a, e):
                w = [5]*5
                w[b] = w[e if lower == a else a] = 0
                w[upper] = 4
                rows.append(outgoing[s.words.index(tuple(w))])
            maps.append(np.array(rows))
        effect = sum(np.outer(k.T.ravel(), k.T.ravel().conj()) for k in maps)
        transposed = effect.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
        value = np.linalg.det(transposed[np.ix_([0, 3], [0, 3])])
        lo, hi = records["joined"]["minor"]
        assert abs(value.imag) < 1e-12 and lo < value.real < hi


def test_misses_are_retained():
    with pytest.raises(ValueError, match="arrival"):
        m.witness([[0., 0., 1., 0.]]*6)
    with pytest.raises(ValueError):
        m.witness([[1., 0., .5, .5]]*5)
