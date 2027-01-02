"""Regression tests on observer records, using the archived releases only."""

from pathlib import Path
from runpy import run_path

HERE = (
    Path(__file__).parent
    / "experiments/collective_current/phase_transport/half_rate/independent_time"
)


def test_intake_and_spending():
    module = run_path(str(HERE / "purchase_clock.py"))
    base, held, dated = module["check"]()
    assert (len(base), len(held), len(dated)) == (144, 60, 47)
    assert dated[202, False, 0, 1, "base", 0][:5] == "20102"
    assert dated[202, False, 0, 1, "base", 1][:3] == "202"
    assert "0" * (8 * 204) == "".join(
        word[1::2] for word in (*base.values(), *held.values())
    )


def test_same_bits_different_receipt():
    run_path(str(HERE / "joint_choices.py"))["main"]()
    bits, jobs = run_path(str(HERE / "choice_price.py"))["check"]()
    for reverse in (False, True):
        blank, paid = (reverse, 3, 0), (reverse, 5, 1)
        assert bits[blank] == bits[paid] == "01"
        assert jobs[blank] == (14, (65176, 17, 17))
        assert jobs[paid] == (14, (65176, 17, 18))
