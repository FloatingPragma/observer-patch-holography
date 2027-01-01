"""The retained order and later answers are jointly readable."""

from pathlib import Path
from runpy import run_path

HERE = (
    Path(__file__).parent
    / "experiments/particle_identification/families/chiral_count/flavour/product_command/shutter/second_pass/paid_report/order_survival"
)


def test_order_reports():
    test = run_path(str(HERE / "check.py"))
    assert test["verify"]() == dict(read=12, invert=12, blind=12)
    test["control"]()
