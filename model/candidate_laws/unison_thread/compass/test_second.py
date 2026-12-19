import json
import numpy as np
import pytest

from ...chime import sphere
from ...unison.candidate import appointments
from ...unison_shuttle.law import priority
from . import archive, second
from .test_compass import _compare


def test_replay():
    data = second.report()
    _compare(data, json.loads((archive.HERE / "second.json").read_bytes()))
    for k, r in data["starts"].items():
        for a in ("first", "next", "hybrid"):
            assert (r[a]["lower"] > 0) == (k != "L3-1573002")
        assert r["agreement"]["tail"] > 0.15


def test_priority_mask_and_failure():
    info, tape = archive.inputs("L3-1573001")
    # A deterministic selection check with the real first close and both
    # kinds of edges. These artificial scores supply no measurements.
    base = appointments(info)
    loads = sphere._codes(info)[:, 2].astype(int) // 3 % 3
    a, b = np.asarray(base[1]).T
    diff = loads[a] - loads[b]
    mask = np.zeros(len(a), bool)
    mask[base[2]] = diff == 0
    q = np.zeros(len(mask))
    initial = priority(base, loads, q)[0]
    q[mask] = np.linspace(-1000.0, 1000.0, mask.sum())
    assert initial == priority(base, loads, q)[0]
    q[base[2]] += 10 * diff
    assert initial != priority(base, loads, q)[0]


def test_orthogonal_reading_and_failure():
    # Independent linear-algebra controls on a known three-dimensional subspace.
    q, _ = np.linalg.qr(np.vander(np.arange(1.0, 9.0), 3))
    a = np.arange(24.0).reshape(3, 8)
    mask = (a % 4) != 0
    x = second.project_pair(mask, q, a, -a)
    z = second.project_pair(mask, q, np.where(mask, a, 1e8), np.where(mask, -a, -1e8))
    np.testing.assert_allclose(z["first"], x["first"])
    np.testing.assert_allclose(z["next"], x["next"])
    assert not np.allclose(z["hybrid"], x["hybrid"])
    for i, m in enumerate(mask):
        u, _ = np.linalg.qr(q[m])
        assert np.linalg.norm(x["first"][i]) == pytest.approx(
            np.linalg.norm(u.T @ a[i, m])
        )
    with pytest.raises(ValueError):
        second.project_pair(np.zeros_like(mask), q, a, -a)
