"""Check 168 timing controls with repeatable endpoint delays."""

from pathlib import Path
from runpy import run_path


def test_endpoint_delays_on_the_six_link_circuit():
    path = Path(__file__).parent / "openRSI/relay_work/replies.py"
    run_path(str(path))["check"]()
