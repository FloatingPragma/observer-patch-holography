"""Cross-check the opening transport and projection on actual deliveries."""

import json
from pathlib import Path
import numpy as np
from . import orientation, transfer


def test_transport():
    key, info, tape, s, c = next(
        orientation.measure.matched(orientation.measure.archives())
    )
    z = tape["lo"] - tape["hi"]
    data = transfer.clock.design(info, z[:52], s[:52])
    first = data[data["write"] == 1]
    coeff, count, y, _ = transfer.prepare(info, tape, s, c)
    np.testing.assert_array_equal(y, first["plus"])
    np.testing.assert_array_equal(count == 0, first["stay"])
    expected = np.column_stack(
        [first["poly"][:, 0], first["poly"][:, 1], first["high"]]
    )
    np.testing.assert_allclose(coeff, expected, atol=1.0e-12)
    rates = np.array([0, 1, transfer.clock.RHO]) * np.pi / 2
    mid = 0.33
    result = transfer.score(coeff, y, rates, mid)

    def positive(h):
        p = transfer.clock.chance(first, h * rates[1], h * rates[2])
        return np.where(y, p, 1 - p)

    w = (positive(mid + 1e-6) - positive(mid - 1e-6)) / (2e-6)
    np.testing.assert_allclose(result["observed"], w @ y, atol=1e-7)
    np.testing.assert_allclose(
        result["expected"], [w @ positive(h) for h in (0, mid, 1 / 3)], atol=1e-7
    )


def test_receipt():
    from . import replay

    saved = json.loads(Path(__file__).with_name("measured.json").read_bytes())
    replay.verify(saved["results"])
    step = saved["results"]["step"]
    assert step["used"] == 384 and not step["omitted"]
    assert step["common"][0][0] < 1 / 9 < step["common"][0][1]
    for size, window in (("3", "rising"), ("2", "rising"), ("2", "falling")):
        row = step[size]["groups"][window]
        assert row["native"] and not row["zero"]
    assert not saved["results"]["orientation"]["first"]["resolved"]
    assert saved["results"]["orientation"]["later"]["resolved"]


def test_hand_transfer_receipt():
    record = json.loads(Path(__file__).with_name("transfer.json").read_bytes())
    for arm in ("spindle", "loom"):
        rows = record[arm]
        assert (
            sum(rows[k]["n"] for k in ("stationary", "one", "several"))
            == rows["all"]["n"]
        )
        for row in rows.values():
            no_turn, mid, law = row["expected"]
            x, limit = row["observed"], row["allowance"]
            assert abs(no_turn - x) > limit
            assert abs(mid - x) < 0.79 * limit and abs(law - x) < limit
            ((lo, hi),) = row["retained"]
            assert 0 < lo < 1 / 3 < record["midpoint"] < hi
