"""Check both local instruments against all three generator registrations."""

from itertools import product
import json
import numpy as np
import pytest

from . import wing_records as w


def test_tomography():
    effects = np.array([[1, 0, 0, 0], *[w.analyzer(p, 0) for p in w.PROGRAMS]])
    np.testing.assert_allclose(w.D @ effects, np.eye(4), rtol=0, atol=1e-14)
    data = w.result()
    old = json.loads(w.OUT.read_text())
    assert data["manifest"] == old["manifest"]
    assert data["holders"] == old["holders"]
    assert set(data["holders"]) == {"1235", "1544", "21352"}
    assert data["conditional"] == np.diag([1, -1, -1, -1]).tolist()
    assert data["conditional_raw"] == np.diag([1, -1, 1, 1]).tolist()
    assert data["marked"] == np.diag([1, 0, 0, -1]).tolist()
    for name in ("conditional", "marked"):
        assert old[name] == data[name] and old[name + "_raw"] == data[name + "_raw"]
        row = data[name + "_data"]
        for k, v in row.items():
            if k in ("conditional_chsh", "predicted"):
                np.testing.assert_allclose(
                    v, old[name + "_data"][k], rtol=0, atol=1e-14
                )
            else:
                assert old[name + "_data"][k] == v
        assert row["occupancies"] == [0.25, 0.5, 0.25, 0] and row["leak"] == 0
        assert row["complete_chsh"] == (37 if name == "conditional" else 27) / 16


@pytest.mark.parametrize("entry", ["1235", "1544", "21352"])
def test_native(entry):
    sheet = w.g.registration()[entry]
    for marked, register in product((False, True), repeat=2):
        actual = w.trials(sheet, marked, native=True, register=register)
        exact = w.trials(sheet, marked, register=register)
        for k in ("leak", "occupancies", "held"):
            np.testing.assert_allclose(actual[k], exact[k], atol=3e-14, rtol=0)
        for program in exact["records"]:
            np.testing.assert_allclose(
                actual["records"][program],
                exact["records"][program],
                atol=3e-14,
                rtol=0,
            )
        if register:
            t = w.D @ w.moments(actual["records"]) @ w.D.T
            np.testing.assert_allclose(
                w.predict(t) / 2, np.array(actual["held"])[:, :4], atol=3e-14, rtol=0
            )


def test_marking_and_orientation():
    rows = w.result()
    # Single-wing hits and all flag weights are insufficient to see the change.
    for a in ("conditional", "marked"):
        r = np.array(rows[a + "_data"]["moments"])
        assert np.array_equal(r[0], [1, 0.5, 0.5, 0.375]) and np.array_equal(
            r[:, 0], r[0]
        )
    assert rows["conditional_data"]["moments"][2][2] == 0
    assert rows["marked_data"]["moments"][2][2] == 0.25
    mismatched = w.predict(np.array(rows["conditional_raw"]))
    assert np.max(abs(mismatched - rows["conditional_data"]["predicted"])) > 0.1
    bad = {k: v.copy() for k, v in rows["conditional_data"]["records"].items()}
    bad["w_2"][4] += 0.001
    with pytest.raises(AssertionError):
        w.moments(bad)
