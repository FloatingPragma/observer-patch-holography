"""The two meters share the appointments, but answer different questions."""

import copy
import json
import numpy as np
import pytest
from . import meter, meter_check, settle, read


def test_all_words_and_other_reader():
    old = json.loads((settle.HERE / "meter.json").read_bytes())
    current = meter.report()
    for key in ("manifest", "plan"):
        assert current[key] == old[key]
    for level, tests in current["panels"].items():
        for group, result in tests.items():
            expected = old["panels"][level][group]
            assert result["counts"] == expected["counts"]
            for name in result["gains"]:
                for k in ("value", "error", "interval"):
                    np.testing.assert_allclose(
                        result["gains"][name][k], expected["gains"][name][k], atol=1e-8
                    )
            for k in ("fitted", "unit"):
                assert result[k] == pytest.approx(expected[k], abs=1e-7)
            assert result["max_error"] < 1e-7


def test_move_accounting():
    for k in settle.cases(settle.ROOT):
        info, tape, _ = settle.read(k)
        rows = read.select(info, tape["lab"])
        pairs, tags = meter.design(info, tape, rows)
        # Direct telescoping at every address, retaining a move before a
        # cancellation and ignoring neutral swaps after it.
        charges = np.zeros((len(info["faces"]), len(tags), 3), int)
        for sign, sites in zip((1, -1), pairs.T, strict=True):
            np.add.at(charges, sites, sign * tags.astype(int).transpose(1, 0, 2))
        np.testing.assert_array_equal(
            charges.cumsum(1).transpose(2, 1, 0), meter_check._columns(info, rows)
        )
        item = next(r for r in rows if r["hops"])
        with pytest.raises(ValueError, match="duplicate"):
            meter.design(info, tape, rows + [item])


def test_instrument_control():
    info, tape, _ = settle.read("L2-1552001")
    rows = read.select(info, tape["lab"])
    actual = meter.stats(info, tape, rows)
    # Alter just the mean on both sides. Static edge offsets cancel.
    shifted = copy.deepcopy(tape)
    for k in ("lo", "hi"):
        shifted[k] += np.cos(np.arange(tape[k].shape[1]))
    for left, right in zip(meter.stats(info, shifted, rows), actual, strict=True):
        np.testing.assert_allclose(left, right, atol=1e-10)
    # Change the measured means by the cumulative live vacancy impulse.
    # The estimated vacancy gain alone must move by exactly minus one.
    _, tags = meter.design(info, tape, rows)
    for k in ("lo", "hi"):
        shifted[k][1:] -= tags[:, :, 0].cumsum(0)
    a, b, _ = meter.stats(info, shifted, rows)
    np.testing.assert_allclose(
        np.linalg.solve(a, b) - np.linalg.solve(*actual[:2]), [-1, 0, 0], atol=1e-10
    )
    np.testing.assert_allclose(
        shifted["lo"] - shifted["hi"], tape["lo"] - tape["hi"], atol=1e-12
    )
