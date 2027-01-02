"""Reconstruct the exterior work and clock readings from signed records."""

from pathlib import Path
from runpy import run_path

HERE = (
    Path(__file__).resolve().parent
    / "experiments/source_cone_geometry/free_release/ow26_closure/source_normalization/clock_readout"
)


def test_source_and_clock_counts():
    run_path(str(HERE / "read.py"))["check"]()


def test_formation_reports():
    run_path(str(HERE / "reports.py"))["verify"]()


def test_work_from_one_clock():
    run_path(str(HERE / "returns.py"))["check"]()


def test_spherical_binding_controls():
    run_path(str(HERE / "binding.py"))["check"]()
