"""Check the two input endpoints p=0,1 with integer swap products, then physical trials."""

import json

import numpy as np

from . import tag_area as m


def test_integer_coefficients():
    # B pair on 0,16. Scale out all denominators including the 2 per visit.
    ids = np.arange(27).reshape(3, 3, 3)
    eye = np.eye(27)
    swap = [eye[ids.swapaxes(i, i + 1).ravel()] for i in (1, 0)]
    tag = [np.diag((grid.ravel() == 0).astype(int)) for grid in np.indices(ids.shape)]
    for p, den in enumerate((12, 6)):
        # This is 3*den times the difference of the tag and blank preparations.
        r = (eye + (1 - 2 * p) * swap[1]) @ (3 * tag[2] - eye)
        read = []
        for n in range(1, 7):
            u = eye + 1j * swap[(n - 1) % 2]
            r = u @ r @ u.conj().T
            assert np.max(abs(r)) <= 4 * 4**n
            if n == 1:
                assert np.trace(tag[1] @ r) == 2 * den
            if n % 2 == 0:
                read.append(np.trace(tag[0] @ r) / (2 * den * 2**n))
        assert read == [(1 + 3 * p) / 8, (25 + 3 * p) / 32, (85 - 33 * p) / 128]


def test_conditional_control_and_sign():
    record = m.run()
    m.d.check(record, json.loads(m.OUT.read_bytes()))
    baseline = json.loads(m.patch_clock.OUT.read_bytes())["trials"]
    for name, r in record["trials"].items():
        p = r["odd"]
        if name in baseline:
            assert abs(p - (3 - 4 * baseline[name]["repeat"])) < 1e-13
        for arm, prob, rate in [
            ("tag", 2 / 3, [(11 - p) / 16, (1 + p) / 8]),
            ("blank", 1 / 3, [(17 - 3 * p) / 24, (7 + 3 * p) / 48]),
        ]:
            v = r[arm]["marked_yes_no"]
            np.testing.assert_allclose(
                [a["mid"] for a in v], [prob, 1 - prob], rtol=0, atol=1e-13
            )
            np.testing.assert_allclose(
                [a["conditional"] for a in v], rate, rtol=0, atol=1e-13
            )
        assert abs(r["marked_contrast_2"] - 0.25) < 1e-13
        np.testing.assert_allclose(
            r["contrast_2_4_6"],
            [(1 + 3 * p) / 8, (25 + 3 * p) / 32, (85 - 33 * p) / 128],
            rtol=0,
            atol=1e-13,
        )
    a, b = [
        record["trials"][key]["contrast_2_4_6"] for key in ("reference", "more_source")
    ]
    e = 1e-4
    assert b[0] - a[0] > 6 * e and b[1] - a[1] > 6 * e and a[2] - b[2] > 6 * e
    assert 4 * e / (1 / 3 - e) < 0.00121 < (1 - 3 * 0.264) / 48
