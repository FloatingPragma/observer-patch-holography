"""Check the two timing transfers on the marked Y returns."""
from pathlib import Path
from runpy import run_path


def test_leaf_prices():
    reader = Path(__file__).resolve().parent / (
        "experiments/collective_current/phase_transport/paired_clock/"
        "period_bounds/dispatch/rate_error/leaf_prices/read.py"
    )
    assert run_path(str(reader))["check"]() == (115_971, 96, (3, 6))
