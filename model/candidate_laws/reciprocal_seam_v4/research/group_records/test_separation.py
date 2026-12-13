"""Test the colour fraction, the two-sided detector and physical electric writes."""

from itertools import permutations, product
from pathlib import Path
import json

import numpy as np

from ....reciprocal_seam.electric import swap_term
from ...runner import check
from ...dynamics import RATE
from ..tie_code.study import camera, prefix
from . import separation as s


def test_reports():
    data = s.read()
    check(data, json.loads(Path(s.__file__).with_suffix(".json").read_text()))
    report = data["records"]
    x = report["2"]["P"]
    assert report["held"]["P"]["zero"] == report["2"]["N"]["zero"] == 0
    assert abs(3 * x["both_odd"] - x["zero"]) < 1e-12
    assert abs(report["8"]["P"]["both_odd"] - report["8"]["P"]["zero"] / 3) > 0.01
    assert report["16"]["N"]["zero"] > 0.1
    assert 0 < x["peak_nine"] < x["zero"]
    ref = json.loads(Path(s.__file__).with_name("ldc.json").read_text())
    assert ref["level202"] == data["manifest_sha256"]
    assert len(ref["rimSlots"]) == 9
    for name, r in ref["results"].items():
        row = report["2"][name]
        for key in ("zero", "both_odd", "peak_nine"):
            assert abs(r[key] - row[key]) < 2e-11
        assert abs(r["plus"] + r["minus"] - row["across"]["nonzero"]) < 2e-11
        assert abs(r["plus"] - r["minus"] - row["across"]["mean"]) < 2e-11
        assert abs(r["after_gap"] - row["across"]["mean"]) < 2e-11
        assert abs(r["marked"]) < 2e-11
    assert x["across"]["mean"] < -0.001


def test_two_determinants():
    # Compose two alternating projectors by summing even and odd permutations.
    a = camera.camera.singlet(((0, 1), (2, 3), (4, 5)))
    perms = list(permutations((1, 2, 3)))

    def parity(w):
        return (-1) ** sum(w[i] > k for j, k in enumerate(w) for i in range(j))

    # Unnormalized product has squared norm 6*6.
    z = {u + v: parity(u) * parity(v) for u, v in product(perms, repeat=2)}
    dot = sum(z.get(w, 0) * x for w, x in a.items())
    assert 3 * dot**2 == 36 * 48


def test_booked_moves():
    # All compressed charge arrangements and all three choices at every colour.
    peaks = set()
    for shape in sorted(set(permutations((1, 1, 1, 4, 4, 5)))):
        for col in product((1, 2, 3), repeat=3):
            c = iter(col)
            word = tuple(next(c) if t == 1 else t for t in shape)
            f = prefix(word)
            assert f[-1] == 0
            links = list(f[:-1])
            tags = [0, *word]
            peak = 0
            for j in range(6):
                term = swap_term(tags[j], tags[j + 1], links[j])
                tags[j : j + 2] = [term.left, term.right]
                links[j] = term.flux
                gain = sum(x * x for x in links) - sum(x * x for x in f)
                assert gain == f[j + 1] ** 2
                peak = max(peak, gain)
            peaks.add(peak)
            assert tags == [*word, 0] and links == list(f[1:])
    assert peaks == {4, 9}


def test_detector_controls():
    words, stride, codes, cuts, _, _ = s.release.setup()
    reader = s.detector(words, stride, codes, cuts)
    # Pick two orders with opposite X and Y labels across the opening.
    # Relative phase is the only change. Sharp alternatives have zero mean.
    w = [1, 1, 3, 4, 4, 5, 2, 2, 3, 5]
    u = w.copy()
    u[0], u[6] = u[6], u[0]
    v = np.zeros(len(words), complex)
    i, j = np.searchsorted(codes, np.array([w, u]) @ stride)
    for a, b, expected in ((1, 0, 0), (0, 1, 0), (1, 1, 0), (1, 1j, -1), (1, -1j, 1)):
        v[[i, j]] = np.array([a, b]) / np.hypot(abs(a), abs(b))
        y = reader(v)["across"]
        np.testing.assert_allclose(
            [y["nonzero"], y["mean"]], [1, expected], rtol=0, atol=1e-13
        )


def test_new_contact_prediction():
    # Only the lower branch can send four thirds back to the sixth link.
    # Reciprocity at the second visit fixes the return probability.
    here = Path(__file__).parent
    record = json.loads((here / "ldc.json").read_text())["results"]["P"]
    local = json.loads((here.parent / "contact_price" / "release.json").read_text())
    lower = local["isolated_predictions"]["registered"]["contacts"][1]
    assert lower["f"] == 4 and lower["weak"] == 5
    expected = (4 / 9) * (1 / 6) * lower["odd_at_7"] * lower["transfer_at_6"] ** 2
    assert abs(record["together"]["four"] - expected) < 2e-12
    assert record["split"]["four"] == 0
    for arm in ("together", "split"):
        assert abs(record[arm]["exchange"] - RATE * record["zero"]) < 2e-12
        assert abs(record[arm]["field"] - record["together"]["field"]) < 2e-12
