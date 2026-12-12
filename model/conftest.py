"""Collect each law once and keep local scratch checkouts out of its test suite.

Tests marked ``collider`` read the Large Defect Collider checkout beside this repository. They are skipped where it
is absent, as on the CI runner.

CI collects with ``consider_namespace_packages``, so every test module gets its full dotted name. A test written as
a script that imports a module of its own folder by bare name is imported again with that folder on ``sys.path``,
as running it in its folder would. The bare modules it loaded are then dropped from ``sys.modules`` so that another
folder's module of the same name is not reused.
"""

import sys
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


class _Module(pytest.Module):
    def _getobj(self):
        try:
            return super()._getobj()
        except self.CollectError as error:
            folder = self.path.parent
            name = (getattr(error.__cause__, "name", None) or "").partition(".")[0]
            if not name or not ((folder / f"{name}.py").is_file() or (folder / name).is_dir()):
                raise
        if str(folder) not in sys.path:
            sys.path.insert(0, str(folder))
        before = set(sys.modules)
        module = super()._getobj()
        for loaded in set(sys.modules) - before:
            source = getattr(sys.modules[loaded], "__file__", None)
            if "." not in loaded and source and Path(source).resolve().parent == folder.resolve():
                del sys.modules[loaded]
        return module


def pytest_pycollect_makemodule(module_path, parent):
    return _Module.from_parent(parent, path=module_path)


def pytest_configure(config):
    config.addinivalue_line("markers", "collider: reads the Large Defect Collider checkout beside this repository")


def pytest_collection_modifyitems(config, items):
    if COLLIDER.is_dir():
        return
    skip = pytest.mark.skip(reason="no Large Defect Collider checkout beside this repository")
    for item in items:
        if item.get_closest_marker("collider"):
            item.add_marker(skip)
