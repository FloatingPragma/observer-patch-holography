"""Audit the local realization bound, including histories that lack excitation."""

from pathlib import Path
import json
import numpy as np
import pytest
from . import memory

ROOT = Path(__file__).parent


@pytest.mark.parametrize("control", [False, True])
def test_memory(control):
    rows = memory.survey(control)
    folder = ROOT.parent / "hinge_corners" if control else ROOT
    if rows != json.loads((folder / "memory.json").read_text()):
        pytest.fail("Changed memory requirement")
    for row in rows:
        n = row["homes"]
        assert row["one"] == {"3": n}
        assert row["two"] == {"6": n}
        assert not row["inconclusive"]
        assert (
            row["checked"] == 360 * n
            and row["held"] == 72 * n
            and row["balances"] == 40 * n
        )
    assert sum(r["shortened"] for r in rows) == 2520
    assert sum(r["original"] for r in rows) == (2520 if control else 3780)


def test_affine_and_singular_controls():
    # Coefficients vanish modulo the screening prime. Exact rank must survive.
    a = 241 * np.eye(10, dtype=object)
    assert memory.additional(a[:, :6], a[:, 6:9]) == 3
    assert memory.additional(a, a[:, 1:4]) == 0
    u = np.zeros((20, 1, 3, 3), dtype=object)
    m = np.ones((20, 1, 3), dtype=object)
    assert memory.bounds(u, m) == ([0], [0])
    m[:, 0, 0] = [2**i for i in range(len(m))]
    assert memory.bounds(u, m) == ([1], [1])
    with pytest.raises(ValueError):
        memory.bounds(u, m[:-1])
