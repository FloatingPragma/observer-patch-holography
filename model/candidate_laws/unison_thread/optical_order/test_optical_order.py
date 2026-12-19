"""Scalar recurrence, independent prefixes and controls."""

from fractions import Fraction
from itertools import pairwise
import json
import shutil

import numpy as np
import pytest

from ..compass import archive
from . import collect, read


def _trace(table, path, label, shift):
    out = [label]
    last = table.shape[-1]
    for src, dst in pairwise(path):
        arrival = int(table[src, dst, out[-1] - 1])
        if arrival > last or not 1 <= arrival + shift <= last:
            return None
        out.append(arrival + shift)
    return out


def _count(table, a, extra, double):
    b, c = (a + 1) % 3, (a + 2) % 3
    paths = [[a, b, a, c, a], [a, c, a, b, a]]
    if not double:
        paths = [path[:3] for path in paths]
    totals, late = [0] * 3, [0] * 3
    best = [None, None]
    for i in range(1, table.shape[-1] + 1):
        bounds = [
            _trace(table, p, i, offset) for p in paths for offset in (-1 - extra, extra)
        ]
        if None in bounds:
            continue
        totals[0] += 1
        late[0] += int(i >= 22)
        for s, (lower, upper) in enumerate(
            [(bounds[0], bounds[3]), (bounds[2], bounds[1])]
        ):
            gap = lower[-1] - upper[-1]
            if gap >= 0:
                totals[1 + s] += 1
                late[1 + s] += int(i >= 22)
                w = best[s]
                if w is None or gap > w[0][-1] - w[1][-1]:
                    best[s] = [lower, upper]
    return dict(count=totals, late=late, witnesses=best)


def test_both_receipts_and_witnesses():
    saved = json.loads((collect.HERE / "results.json").read_bytes())
    assert read.report() == saved
    for key, table in collect.read():
        # Recheck every bound in the 22-write delivered prefix.
        info, tape = archive.inputs(key)
        cut = np.minimum(23, table[:, :, :22])
        np.testing.assert_array_equal(cut, collect.backward(info, tape["lab"]))
        np.testing.assert_array_equal(cut, collect.forward(tape["lab"]))
        results = saved["starts"][key]["anchors"]
        gaps = []
        for a, h in enumerate(collect.HOMES):
            for extra, result in enumerate(results[str(h)]):
                assert result["commute"] == _count(table, a, extra, True)
                assert result["rank"] == _count(table, a, extra, False)
                _, pos, neg = result["commute"]["count"]
                assert (pos + neg > 0) == (extra == 0)
                _, pos, neg = result["rank"]["count"]
                assert not (pos and neg)
                if extra == 0:
                    for w in result["commute"]["witnesses"]:
                        if w:
                            gaps.append(w[0][-1] - w[1][-1])
        assert max(gaps) == (2 if key == "L3-1573001" else 1)


def test_nonlinear_clocks_and_changed_return():
    for a in range(3):
        for extra in range(3):
            data = read.control()
            complete, pos, neg = read.contrast(data, a, extra, True)["count"]
            assert complete > 0 and pos == neg == 0
            _, pos, neg = read.contrast(data, a, extra, False)["count"]
            assert not (pos and neg)
    data = read.control(change=True)
    assert sum(read.contrast(data, 0, 0, True)["count"][1:]) > 0
    assert min(read.contrast(data, 0, 0, False)["count"][1:]) > 0


def test_censoring_and_custody(tmp_path):
    key, table = next(collect.read())
    # T+1 denotes censoring. Subtracting a label must not revive that event.
    assert not read.chain(table, [0, 1, 0], -1)[-1, 1:].any()
    table[0, 1, 0] = 1
    with pytest.raises(ValueError, match="earlier"):
        collect.validate(table, table.shape[2])
    shutil.copy(collect.VIEW / "hashes.json", tmp_path)
    np.save(tmp_path / key, table)
    with pytest.raises(ValueError, match="changed"):
        next(collect.read(tmp_path))


def test_equal_volume_and_different_area():
    terms = (5, -21, 18)
    moment = sum(Fraction(a, b) for a, b in zip(terms, (5, 7, 9), strict=True))
    assert moment == 0
    for e in (-Fraction(1, 5000), Fraction(1, 5000)):
        # Smooth cutoff supported below twice the radius.
        assert abs(e) * (5 * 4 + 21 * 16 + 18 * 64) < 1
        assert 1 + 3 * e * moment == 1
        assert (1 + e * sum(terms)) ** 2 != 1  # cubed area ratio
