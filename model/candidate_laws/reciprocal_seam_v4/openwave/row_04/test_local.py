"""Check probabilities independently via the equal-charge two-site rotations."""

from pathlib import Path
import json
import numpy as np
import pytest

from . import local
from ...runner import check


def test_records():
    data = local.read()
    check(data, json.loads(Path(local.__file__).with_suffix(".json").read_text()))
    for row in data["comparison"]:
        np.testing.assert_allclose(
            [row["equal"], row["apart"]], [0, 0.25], rtol=0, atol=2e-11
        )
    for row in data["rows"]:
        if row["count"] >= 2:
            assert abs(row["marked_equal"] - 0.25) < 2e-11


def test_three_sources():
    chart = local.check_chart()
    for tag in (2, 3):
        for index, owner in enumerate(local.ORDER):
            s = local.launch(chart, tag, owner)
            a = np.eye(3, dtype=complex)[:, index]
            for n in range(12):
                m = local.compare(local.terminal(local.packet(s, n)))
                np.testing.assert_allclose(m, np.outer(a, a.conj()), atol=2e-13, rtol=0)
                x, y, z = local.odd(m)
                assert x + y >= 1 / 3 - 1e-12
                assert abs(x + y + z - 1) < 1e-12
                k = (n + 1) % 2
                a[k : k + 2] = (1 - 1j) / 2 * (a[k : k + 2] + 1j * a[k : k + 2][::-1])


def test_controls():
    u = np.ones((3, 1)) / np.sqrt(3)
    d = local.compare(local.terminal(u))
    np.testing.assert_allclose(local.odd(d), 0, atol=1e-13)
    incoherent = local.compare(local.terminal(np.eye(3) / np.sqrt(3)))
    np.testing.assert_allclose(local.odd(incoherent), 1 / 3, atol=1e-13)
    assert abs(local.score(incoherent, incoherent) - 1 / 3) < 1e-13
    for k in (0, 3, 5, 6, 7):
        bad = local.terminal(u)
        bad["ZZZ"] = np.eye(8)[k]
        with pytest.raises(ValueError):
            local.compare(bad)
