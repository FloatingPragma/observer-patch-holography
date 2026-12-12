"""Check the receiver against forward evolution and the independent c5 lift."""

from fractions import Fraction as F
import json
import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.weights import (
    weigh as w,
)
from model.candidate_laws.reciprocal_seam.openwave.row_04.local_copies import (
    read as copies,
)


def receipt():
    return json.loads((w.HERE / "readings.json").read_bytes())


def test_receipt():
    assert json.loads(json.dumps(w.run())) == receipt()


@pytest.mark.collider
def test_catalogue_pair():
    if not w.LDC.is_dir():
        pytest.skip("Large Defect Collider checkout required")
    assert w.preparations(True) == w.preparations()


def test_forward_chart_and_line_work():
    d = receipt()
    t, c, a, _, strict, _ = w.src.chart(1)
    field = copies.loc.Field(c.toarray(), a, t.seams, 1)
    s = t.seams.index(tuple(d["receiver"]))
    e = [t.seams.index(k) for k in sorted(strict)]
    # Displacements from the three write, free-step and reset words. Each
    # oscillator contributes h nu in the conserved work per comparison.
    displacement = 3 * (copies.WORDS @ field.write[:, e].T) * (field.phase - 1)
    cost = abs(displacement) ** 2 @ (field.nu / 3)
    np.testing.assert_allclose(
        cost, list(map(lambda p: float(F(p)), d["opening"])), rtol=0, atol=1e-15
    )
    signed = w.response(d["kicks"], d["slots"]) / w.UNIT
    vs = field.field[s] * field.phase[None, :] ** copies.loc.SLOTS[:, None]
    np.testing.assert_allclose(2 * (vs @ vs.conj().T).imag, signed, atol=1e-11, rtol=0)
    for bank in d["banks"]:
        native = copies.traces(field, e, s, [bank["age"], bank["age"] + 1])
        np.testing.assert_allclose(
            native, np.array(bank["means"]) / w.UNIT, atol=1e-12, rtol=0
        )
        np.testing.assert_allclose(bank["inferred"], cost, atol=d["resolution"], rtol=0)
    # A hidden stationary line cannot be calibrated by an identically silent seam.
    bridge = next(i for i, row in enumerate(field.c) if not row.any())
    k, h = w.receive(field.c, np.rint(6 * a).astype(int).tolist(), bridge, e, 28)
    assert not k.any() and not h.any()
    with pytest.raises(np.linalg.LinAlgError):
        w.weights(w.response(k, [0, 28]), h[:2], h[:2])


def test_different_wait_and_matched_word_controls():
    d = receipt()
    matrix = w.response(d["kicks"], d["slots"])
    a, b = d["banks"][0]["means"]
    reversed_clock = w.weights(matrix, b, a)
    assert all(x < -err for x, err in reversed_clock[1:])
    t, c, area, _, strict, _ = w.src.chart(1)
    f = copies.loc.Field(c.toarray(), area, t.seams, 1)
    s = t.seams.index(tuple(d["receiver"]))
    edges = [t.seams.index(k) for k in sorted(strict)]
    drive = np.zeros((len(t.seams), 8))
    drive[edges] = 3 * copies.WORDS.T
    # Same source and detector schedule. Reduce just the intervening c2
    # advance to 1/4. The detector itself runs at 1/3 again.
    phi = -f.c.T @ drive / 3
    electric = f.c @ (phi / area[:, None]) / 3
    phi -= f.c.T @ electric / 4
    electric += f.c @ (phi / area[:, None]) / 4
    trace = []
    for _ in range(1 + max(d["slots"])):
        trace.append(electric[s].copy())
        phi -= f.c.T @ electric / 3
        electric += f.c @ (phi / area[:, None]) / 3
    altered = np.rint(np.array(trace)[d["slots"]].T * w.UNIT).astype(np.int64)
    changed = w.weights(matrix, a, altered)
    assert all(
        x + err < F(p) - F(str(d["resolution"]))
        for (x, err), p in zip(changed[1:], d["opening"][1:], strict=True)
    )
    # A quadratic meter sees a difference despite identical first moments
    # and equal moving field work. All words have equal preparation weight.
    sums = [0, 0]
    for (i, _, k), p in zip(w.WORDS, d["opening"], strict=True):
        sums[i ^ k] += F(p) / 4
    assert sums[0] == sums[1] == F(d["per_attempt"])
    for record in d["groups"]:
        slot = d["slots"].index(record["count"])
        product = F(a[4][slot] * a[1][slot], w.UNIT**2)
        assert abs(float(product) - record["second_moment_difference"]) < 1e-12
    assert d["groups"][1]["second_moment_difference"] < -1e-3
    assert d["groups"][2]["second_moment_difference"] > 8e-3


def test_no_source_flags_and_one_invisible_mean():
    d = receipt()
    t, c, area, _, _, _ = w.src.chart(1)
    f = copies.loc.Field(c.toarray(), area, t.seams, 1)
    s = t.seams.index(tuple(d["receiver"]))
    v = f.field[s] * f.phase[None, :] ** copies.loc.SLOTS[:, None]
    matrix = w.response(d["kicks"], d["slots"])
    products = np.asarray(d["inclusive"]["products"])
    val, err = w.inclusive(matrix, products)
    assert abs(val - F(d["per_attempt"])) < err
    # Add a number-one input in place of the vacuum on a single line.
    # This leaves every mean unchanged under the same displacements.
    for i in (0, 13, 25):
        change = 2 * (np.outer(v[:, i] * f.phase[i], v[:, i].conj())).real
        value, extra_error = w.inclusive(
            matrix, products + np.rint(change * w.UNIT).astype(np.int64)
        )
        assert abs(float(value - val) - f.nu[i] / 3) < extra_error + err
        assert value - extra_error > val + err
