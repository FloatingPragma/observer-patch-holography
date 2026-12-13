import json
from math import pi
from pathlib import Path

import numpy as np

from ...runner import check
from .store import BASIS, H, NEW, OLD, contacts, instrument, report


def test_replay():
    check(report(), json.loads(Path(__file__).with_name("result.json").read_text()))


def test_work_shifts():
    old, new = contacts()
    assert H == 3 * pi / 2
    np.testing.assert_allclose(np.diag(new - old), [H, 0, -H], atol=1e-14)
    # Even with a common baseline, two old prices would need the same r coefficient.
    assert len(set(OLD[:, 2])) == 3
    assert set(NEW[:, 2]) == {0}
    assert set(map(tuple, OLD)) & set(map(tuple, NEW)) == {(5, 0, 0)}


def test_initialized_meter():
    _, new = contacts()
    pairs, work, columns, overlap = instrument()
    assert len(set(map(tuple, work))) == 8
    assert tuple(work[0]) == (0, 0, 0)
    assert tuple(work[1]) == (0, -2, 0)
    assert np.count_nonzero(abs(overlap) > 1e-12) == len(pairs)
    assert abs(overlap[1, 0]) < 1e-14
    v = columns.reshape(-1, 3)
    np.testing.assert_allclose(v.T @ v, np.eye(3), atol=1e-14)
    total = np.kron(new, np.eye(8)) + np.kron(np.eye(3), np.diag(work @ BASIS))
    np.testing.assert_allclose(total @ v, v @ np.diag(OLD @ BASIS), atol=1e-14)
    assert report()["immediate_x_readback"] == dict(unchanged=1, sharp_store=0.5)
