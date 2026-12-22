"""Independent checks on the classical entropy table and graph certificate."""

from collections import Counter
from itertools import combinations
import json
from math import log2

import numpy as np
import pytest
from scipy.optimize import linprog

from . import cut


def test_archive_and_class_counts():
    r = cut.report()
    saved = json.loads((cut.runs.HERE / "cut.json").read_bytes())
    for tag in ("receipt", "runs", "tolerance", "unions"):
        assert r[tag] == saved[tag]
    for tag in ("interaction_bits", "lower_bits", "witness_bits"):
        assert r[tag] == pytest.approx(saved[tag], abs=1e-12)
    assert r["control"]["weights"] == pytest.approx(
        saved["control"]["weights"], abs=1e-12
    )
    x = cut.sweep()
    assert x.shape == (48, 24, 30)
    groups = set()
    for key, channels in cut.BLOCKS.items():
        assert not groups.intersection(channels)
        groups.update(channels)
        assert r["gaps"][key]["within"] < 1e-11 < 0.21 < r["gaps"][key]["between"]
    # Alternative grouping via rounded common-error differences.
    for label, row in r["unions"].items():
        cols = [c for k in label for c in cut.BLOCKS[k]]
        signals = (x - x[0])[:, :, cols].round(8).reshape(len(x), -1)
        _, sizes = np.unique(signals, axis=0, return_counts=True)
        assert Counter(map(str, sizes)) == row["sizes"]
        assert row["classes"] == len(sizes)
    assert r["interaction_bits"]["BCD"] < 0
    assert all(v > 0 for k, v in r["interaction_bits"].items() if k != "BCD")


def test_edge_basis_and_minimax():
    keys = ["".join(ends) for ends in combinations("ABCDO", 2)]
    for key in keys:
        values = cut.cut({key: 1})
        assert cut.certificate(values) == 0
        assert set(cut.triples(values).values()) == {0}
    r = json.loads((cut.runs.HERE / "cut.json").read_bytes())
    cap = (log2(48) - 13 / 4) / 11
    assert r["lower_bits"] == pytest.approx(cap)
    assert min(r["control"]["weights"].values()) > 0
    assert r["control"]["upper_bits"] == pytest.approx(cap, abs=1e-12)
    assert r["control"]["witness_bits"] == pytest.approx(0, abs=1e-12)
    # Independent linear program over nonnegative edges and uniform error.
    mat = np.array([[int(len(set(s) & set(e)) == 1) for e in keys] for s in cut.SETS])
    h = np.array([r["unions"][s]["bits"] for s in cut.SETS])
    rows = np.vstack([mat, -mat])
    opt = linprog(
        [0] * len(keys) + [1],
        A_ub=np.column_stack([rows, -np.ones(len(rows))]),
        b_ub=np.r_[h, -h],
    )
    assert opt.success
    assert opt.fun == pytest.approx(cap, abs=1e-10)
