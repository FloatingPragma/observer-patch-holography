"""Collect each law once and keep local scratch checkouts out of its test suite.

Tests marked ``collider`` read the Large Defect Collider checkout beside this repository. They are skipped where it
is absent, as on the CI runner.
"""

from pathlib import Path

import pytest

COLLIDER = Path(__file__).resolve().parents[1].parent / "large-defect-collider"

collect_ignore = [
    "candidate_laws/n4_register",
    # Ignored working copies of other repositories include unrelated test suites.
    "candidate_laws/reciprocal_seam/openwave/flux_settling_20261203/temp",
    "experiments/n4_register",
    "experiments/n4_register_defect_catalogue",
    "experiments/mamenas_visser_family_measurements/observer_metrology",
]


def pytest_configure(config):
    config.addinivalue_line("markers", "collider: reads the Large Defect Collider checkout beside this repository")


def pytest_collection_modifyitems(config, items):
    if COLLIDER.is_dir():
        return
    skip = pytest.mark.skip(reason="no Large Defect Collider checkout beside this repository")
    for item in items:
        if item.get_closest_marker("collider"):
            item.add_marker(skip)
