"""The other comparisons are held out of the two-price inversion."""

import json

from . import price_transfer as p


def test_held_predictions():
    data = p.read()
    assert data == json.loads(p.OUT.read_text())
    rows = data["results"]
    small = 1e-9
    unit = data["unit"]
    a, b = [v / unit for v in rows["star"]["predicted_outward"]]
    assert a < rows["star"]["measured"][0] / unit < b < 1 / 16 - 2 * 0.00003
    tail = json.loads((p.ROOT / "row_13/open_tail.json").read_bytes())
    for side in ("N", "P"):
        raw = tail[side]
        for suffix, top, bottom, null in [
            ("_pass", "arrival", "candidate", 0.125),
            ("_gap", "escape", "arrival", 0.75),
        ]:
            row = rows[side + suffix]
            a, b = [v / unit for v in row["predicted_outward"]]
            assert b < null or a > null
            for x, y in zip(raw[top], raw[bottom], strict=True):
                den = y / tail["unit"]
                assert den > 0.00199
                assert a < x / y < b
                # Guaranteed against a null ratio with the same absolute
                # measurement allowance on each of two joint frequencies.
                width = small * (1 + max(b, null)) / (den - small)
                assert min(abs(a - null), abs(b - null)) > 2 * width


def test_change_detector():
    # The conditional arrival uses both the charged and zero-price turns.
    for g, r in [(0.48, 0.12), (0.71, 0.08), (0.75, 0.01)]:
        predictions = p.predictions(
            [g - 0.00001, g + 0.00001], [r - 0.00001, r + 0.00001]
        )
        for label, d in (("N", 1), ("P", -5)):
            lo, hi = predictions[label + "_pass"]
            assert lo < p.flip(g, r, d) * p.flip(g, r, 0) ** 2 < hi
            assert hi < p.flip(g, r, d) / 4
