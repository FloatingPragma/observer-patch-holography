"""Regression tests for the signed forecasts and the clock-report decoder."""

from pathlib import Path
from runpy import run_path

ROOT = (
    Path(__file__).parent
    / "experiments/source_cone_geometry/free_release/ow26_closure"
    / "enclosed_current/free_path/source_cycle/order_entropy/region"
    / "recurrent/clocked_sky/boundary_capacity/area_reading"
    / "survey_geometry/modular_cost"
)


def test_before_launch_and_before_spending(monkeypatch):
    monkeypatch.setattr("sys.argv", ["clear.py"])
    run_path(str(ROOT / "clear.py"), run_name="__main__")


def test_nested_sampling_and_lag_correction(monkeypatch):
    monkeypatch.setattr("sys.argv", ["forks.py"])
    run_path(str(ROOT / "forks.py"), run_name="__main__")


def test_positive_reports_and_latent_opening_weights():
    # Use one measured report table for both probability models.
    read = run_path(str(ROOT / "resolve.py"))
    phase = read["P"]
    rows, answers, _, missing = phase["measure"]()
    reports = phase["reports"](answers)
    codes = read["dictionary"](reports)
    read["hidden_weights"](rows, reports, codes, missing)
    read["correlated"](reports, codes)
    inverse = run_path(str(ROOT / "invert.py"))
    weights = {(s, t): inverse["F"](1, 6) for s in read["S"] for t in read["T"]}
    assert inverse["recover"](reports, inverse["pool"](reports, weights)) == weights


def test_receipt_order_before_the_next_spend(monkeypatch):
    monkeypatch.setattr("sys.argv", ["late.py"])
    run_path(str(ROOT / "late.py"), run_name="__main__")


def test_contact_geometry_and_consecutive_forecasts(monkeypatch):
    for name in ("sections.py", "window.py"):
        monkeypatch.setattr("sys.argv", [name])
        run_path(str(ROOT / name), run_name="__main__")


def test_six_work_ranges_predict_two_independent_return_counts():
    run_path(str(ROOT / "mixed.py"))["check"]()


def test_equal_volume_survey_bounds_pair_entropy():
    run_path(str(ROOT / "equal_volume/gain.py"))["check"]()


def test_one_local_response_word_selects_the_hidden_branch_entropy():
    run_path(str(ROOT / "equal_volume/hidden_branch/local/order.py"))["check"]()
