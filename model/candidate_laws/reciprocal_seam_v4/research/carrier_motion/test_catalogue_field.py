"""Falsify the response formula by direct signed electric evolution."""

from fractions import Fraction
from itertools import pairwise

from model.candidate_laws.reciprocal_seam.electric import ElectricField

from . import catalogue_field as cf
from .test_motion import same, saved


def test_footprint_and_reversal():
    data = saved("field_footprints")
    report = cf.make()
    same(report, saved("catalogue_field"))
    for case, row in zip(data["cases"], report["comparisons"], strict=True):
        faces = case["faces"]
        edges = sorted(
            {tuple(sorted(e)) for face in faces for e in pairwise(face + [face[0]])}
        )
        receiver = case["receiver"]
        d = case["charge_thirds"]
        values = [Fraction(i) for i in row["prediction_thirds"]]
        assert values[1] == (Fraction(1, 27) if case["label"] == "signal" else 0)
        assert row["indefinitely_silent"] == (case["label"] != "signal")
        assert (Fraction(row["transverse_norm_squared"]) == 0) == (d == 0)
        for sign in [1, -1]:
            field = ElectricField(
                edges, initial={tuple(case["launch"]): sign * d}, faces=faces
            )
            balance = field.divergence()
            earlier = field.read(*receiver)
            for answer, f in zip(values, row["commutator_over_i_action"], strict=True):
                field.step()
                after = field.read(*receiver)
                assert after == sign * answer == -field.read(*receiver[::-1])
                assert after - earlier == -sign * d * Fraction(f) / 3
                assert field.divergence() == balance
                earlier = after


def test_even_channel_and_reference():
    cases = saved("field_footprints")["cases"]
    pulse = next(row for row in cases if row["label"] == "signal")

    def read(sign):
        return cf.predict(
            pulse["faces"],
            pulse["launch"],
            pulse["receiver"],
            sign * pulse["charge_thirds"],
        )

    plus, minus = read(1), read(-1)
    assert plus["transverse_norm_squared"] == minus["transverse_norm_squared"]
    assert plus["referenced_squares_thirds"] == plus["prediction_thirds"]
    assert minus["referenced_squares_thirds"][1] == "-1/27"
