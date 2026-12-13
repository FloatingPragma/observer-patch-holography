"""Check the moving intervals, extra contact, phase aliases and sensitivity."""

from cmath import exp, phase
from math import pi
from pathlib import Path
import json

import numpy as np

from ...runner import check
from ...dynamics import Sector
from . import running as r


def receipt():
    return json.loads(Path(r.__file__).with_suffix(".json").read_bytes())


def test_receipt():
    check(r.read(), receipt())


def test_extra():
    # Start on the right and compare with the field before a transfer.
    cell = Sector(((16, 12),), {16: 0, 12: 1}, (0,))
    v = cell.evolve(1)
    p = abs(v[1]) ** 2
    changed = 1 - p + p * v[0]
    rows = receipt()
    assert abs(complex(*rows["extra_factor"]) - changed) < 1e-13
    assert abs(abs(changed) - rows["rows"][1]["visibility8"]) < 1e-12
    assert rows["rows"][1]["relative"][2] > 1.15
    for row in rows["rows"]:
        assert abs(row["relative"][3] - 1) < 1e-12


def test_alias():
    # Post-threshold lengths are even. A further pi per added cut is hidden.
    for d in r.GAPS:
        n = max(0, d - 113)
        for t in (1, 6, 7, 8):
            assert abs(exp(-1j * pi * t * n) - 1) < 1e-12


def test_rounding():
    data = receipt()
    eps = data["error"]

    def inverse(row):
        x, y = row["quadratures"]["1"]
        return [
            -phase(complex(2 * (x + dx) - 1, 2 * (y + dy) - 1)) / row["delta"]
            for dx in (-eps, eps)
            for dy in (-eps, eps)
        ]

    first = inverse(data["rows"][0])
    for row in data["rows"][1:]:
        changes = np.abs(np.outer(inverse(row), 1 / np.array(first)) - 1)
        assert np.max(changes) < row["first_allowance"]
