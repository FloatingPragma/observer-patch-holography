"""Independent checks on correlations, inverses and both sensor placements."""

from fractions import Fraction as F
import json

import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_01.substrate_repair import repair


def test_receipt():
    r = json.loads((repair.HERE / "receipt.json").read_text())
    assert r == repair.run()
    assert (r["columns"], r["quiet"], r["stage_words"], r["completed_words"]) == (
        49,
        47,
        102,
        55,
    )
    assert r["sharp_load_matrix_units"] == (1 + 25 + 1) ** 2


def test_nonconserving():
    with pytest.raises(ValueError):
        repair.columns((0, 1, 1, 1, -1, -1, -3), stage=True)


def test_return_on_full_staged_basis():
    # Rebuild the blank projection explicitly, including collar labels.
    for t in (0, F(1, 2), F(1, 4)):
        cols = repair.columns(repair.table(t), stage=True)
        labels = sorted({(*w, x) for col in cols.values() for w, (x, _) in col.items()})
        W = sp.SparseMatrix(
            len(labels),
            49,
            {
                (labels.index((*w, x)), j): a
                for j, col in enumerate(cols.values())
                for w, (x, a) in col.items()
            },
        )
        assert W.H * W == sp.eye(49)
        phase = sp.diag(*[-1 if w[-1] == 0 else 1 for w in labels])
        returned = W.H * phase * W
        assert returned.is_diagonal()
        for j, col in enumerate(cols.values()):
            assert returned[j, j] ** 2 == repair.hit(col, "phase")
        quiet = sp.diag(*[int(abs(w[1]) < 2) for w in labels])
        assert W.H * quiet * W == sp.diag(*[int(set(p) != {0, 6}) for p in cols])


def test_unread_link():
    # Compare an X measurement at both weak ends, reversing U and L
    # without touching the link or the two coin outcomes.
    reference = repair.visible(repair.registered())
    for t in repair.SHARES:
        cols = repair.columns(repair.table(t), stage=False)
        same = repair.visible(cols) == reference
        assert same == (t != F(1, 2))
        for pair in ((0, 6), (6, 0)):
            col = cols[pair]
            xx = 0
            for (c, d, i, j), (delta, a) in col.items():
                other, b = col[c, d, j, i]
                if delta == other:
                    xx += a * b
            assert xx == (0 if same else -1)


def test_sensor_placement_and_saturation():
    rows = {r["upper_share"]: r for r in repair.run()["comparisons"]}
    assert rows["0"]["common"]["phase"] == ["1", "0", "0"]
    assert rows["0"]["strict_only_phase"] == ["1", "1", "0"]
    assert rows["1/4"]["common"]["phase"] == ["0", "0", "1"]
    assert rows["1/4"]["common"]["calibrated_and_copy_bit"] == ["1/2", "1/2", "0"]
    assert rows["1/4"]["strict_only_phase"] == ["1", "1", "1"]
    assert len(rows["1/3"]["staged_shifts"]) == len(rows["0"]["staged_shifts"]) == 7
    assert len(rows["1/3"]["completed_shifts"]) == 5
    assert len(rows["0"]["completed_shifts"]) == 3
