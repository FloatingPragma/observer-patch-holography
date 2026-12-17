from fractions import Fraction as F

from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skystress import (
    sorter,
)


def test_sorter():
    a, b = sorter.run()["endpoints"]
    assert a["independent_bit"] == "1/128" and b["independent_bit"] == "15/256"
    assert a["D_conditional_AC"] == b["D_conditional_AC"] == "1/16"
    assert F(b["coarse_Fisher_over_q"][-1]) / F(a["coarse_Fisher_over_q"][-1]) == F(
        28, 15
    )
    ref = F(13, 15)
    t = F(1, 16)
    assert a["D_tag_Fisher_over_q"] == b["D_tag_Fisher_over_q"]
    assert 1 / ((1 - t) * (1 - ref * ref)) == F(b["D_tag_Fisher_over_q"][-1])


def test_fixed_word():
    assert [v["residual"] for v in sorter.crossed()] == ["0", "-13/128", "13/128", "0"]
