"""Independent checks of single-contact aperture calibration on 1235."""

import json
from fractions import Fraction

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from . import reach_light as r


def test_replay():
    data = json.loads((r.d.w.HERE / "reach_light.json").read_text())
    assert json.loads(json.dumps(r.main())) == data
    assert data["delayed"] == ["32-56", "56-Y2", "Y2-W4", "W4-YZ"]
    assert data["missing_exterior_control"] == ["56-YZ"]
    assert data["one_extra_seam"] == [331]
    assert Fraction(data["minimum_nonzero_absolute"]) == Fraction(1, 486)
    assert (
        data["private_turn_checks"][0]["display"]
        == data["private_turn_checks"][1]["display"]
    )


def test_signed_masks():
    read = r.p.space.load("reach_light")["apertures"]
    assert read["first_Y2"] == ["0", "-1/3", "1/3"]
    assert read["second_3X"] == ["-1/27", "1/81", "2/81"]
    assert read["transfer_from_54_5Z"] == ["2/9", "1/6"]
    assert read["third_Y2"] == ["-1/162", "-35/486", "19/243"]
    unit, dark, signed = (read["normalized"][k] for k in (0, 3, 4))
    assert unit["held_Y2_3"] == "-1/162"
    assert dark["pilots"] == ["0", "0"] and dark["held_Y2_3"] == "0"
    assert signed["spread"] == "1/2" and signed["pilots"][0] == "-1/3"
    assert r.recover(Fraction(0), Fraction(-1, 27)) == (1, 0, 0)
    # Without the normalized-sum assumption a shift by the dark mask
    # cannot be observed by either pilot or any later transverse field.
    _, _, _, _, U, _ = r.enrol()
    weights = [r.LABELS.index(s) for s in read["arms"]]
    assert not U[weights].sum(0).any()


def test_independent_update_and_blinding():
    # Direct integer magnetic update. Denominator 60 * 540^n.
    _, C, A, m, U, _ = r.enrol()
    H = csr_matrix(C)
    w = 60 // A
    E = np.zeros((10, len(C)), dtype=np.int64)
    B = U * w
    tx = [r.LABELS.index(x) for x in r.TX]
    target = r.LABELS.index("56")
    tap = m[target, 0]
    stored = r.p.space.load("reach_light")
    prediction = stored["reserved_56"]
    for step in range(3):
        B = 540 * B - 3 * (E @ H) * w
        E = 540 * E + (B // 3) @ H.T
        assert not (E % 180).any()
        signal = E // 180
        if step == 0:
            # Poison *both* reciprocal records. Neither can leak into
            # a predictor that reconstructs both from the other arms.
            masked = signal.copy()
            masked[:, tap] = 119
            masked[target, :] = 321
            assert r.blind(masked, m, C, w) == prediction
            masked2 = masked.copy()
            masked2[tx[0], m[r.LABELS.index("54"), 0]] = 0
            with pytest.raises(AssertionError):
                r.blind(masked2, m, C, w)
        for i in tx:
            row = prediction["launches"][r.LABELS[i]]
            assert row["predicted"][step] == int(signal[i, tap] * m[target, 1])
            if step == 1:
                assert (
                    row["other_stop_two_numerators"]
                    == signal[i, prediction["other_indices"]].tolist()
                )
        np.testing.assert_array_equal(r.entries(signal, m), r.p.stops(C, A, U)[step][0])


def test_private_turns():
    # Permute each receiver's whole menu, including both axes at the
    # held contacts. Corrupting just one side must still be detectable.
    for row in r.p.space.load("pace_turns")["panels"]:
        original = r.pace_band.infer(row)
        ix = np.arange(12)[::-1]
        for key in ("one_pass", "double_pass"):
            row[key] = np.array(row[key])[np.ix_(ix, ix, ix)]
        row["pairs"] = np.array(row["pairs"])[np.ix_(ix, ix)]
        for key in ("contacts", "one_mean", "double_mean"):
            row[key] = np.array(row[key])[:, ix]
        changed = r.pace_band.infer(row)
        np.testing.assert_allclose(
            original["squared_ranges"], changed["squared_ranges"], atol=1e-12, rtol=0
        )
        row["contacts"][0] = r.pace_band.N - row["contacts"][0]
        with pytest.raises(ValueError):
            r.pace_band.infer(row)


def test_electric_alternative():
    # A difference of stopped placement responses on each of the four
    # tree links generates an electric preparation. The first nonzero
    # change on the distant link should agree in stop and polarity.
    _, _, _, slots, _, _ = r.enrol()
    # Translate to original outward slots, no assumed private slot order.
    _, _, _, m, _ = r.d.window()
    steps = r.d.history(radius=1)[3]
    table = r.p.space.load("reach_light")["crossed"]
    for a, x in enumerate(r.TX):
        i, j = (r.N.index(q) for q in x)
        for b, y in enumerate(r.RX):
            k = 3 * r.N.index(y[0])
            (h,) = (
                h
                for h in range(k, k + 3)
                if np.array_equal(m[h], slots[r.LABELS.index(y)])
            )
            t = table["first"][a][b]
            observed = [Fraction(int(P[h, i] - P[h, j]), int(D)) for P, D in steps[:t]]
            assert all(v == 0 for v in observed[:-1])
            assert observed[-1] == -Fraction(
                table["numerators"][t - 1][a][b], 3 * table["denominators"][t - 1]
            )
