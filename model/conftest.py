"""Collect each law once and keep local scratch checkouts out of its test suite.

Some tests read the Large Defect Collider checkout beside this repository or an external data drive. Where that
resource is absent, as on the CI runner, such a test is reported as skipped: a test marked ``collider`` before it
runs, any other when it fails because a file, module or script of the absent resource is missing.

CI collects with ``consider_namespace_packages``, so every test module gets its full dotted name. A test written as
a script that imports a module of its own folder by bare name is imported again with that folder on ``sys.path``,
as running it in its folder would. The bare modules it loaded are then dropped from ``sys.modules`` so that another
folder's module of the same name is not reused.
"""

import subprocess
import sys
import types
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


def _names_collider(value, depth=0):
    if isinstance(value, (str, Path)):
        return "large-defect-collider" in str(value)
    if depth == 0 and isinstance(value, types.ModuleType):
        return any(_names_collider(member, 1) for member in vars(value).values())
    return False


def _frames_name_collider(excinfo):
    """Whether a failing frame holds a Collider path, directly or as a constant of a module it uses."""
    for entry in excinfo.traceback:
        scopes = (entry.frame.f_locals, entry.frame.f_globals)
        if any(_names_collider(value) for scope in scopes for value in scope.values()):
            return True
    return False


def _absent_resource(excinfo):
    """Name the absent local resource that a failure needs, or return None."""
    error = excinfo.value
    if not isinstance(error, (OSError, ImportError, subprocess.CalledProcessError)):
        return None
    texts = [str(error), str(getattr(error, "filename", "") or "")]
    if isinstance(error, subprocess.CalledProcessError):
        texts += [str(part) for part in error.cmd]
        texts += [Path(part).read_text(errors="replace") for part in error.cmd if Path(str(part)).is_file()]
    text = "\n".join(texts)
    if not COLLIDER.is_dir() and ("large-defect-collider" in text or _frames_name_collider(excinfo)):
        return "the Large Defect Collider checkout beside this repository"
    if isinstance(error, OSError) and str(error.filename or "").startswith("/Volumes/"):
        return f"the external drive of {error.filename}"
    return None


@pytest.hookimpl(wrapper=True)
def pytest_runtest_makereport(item, call):
    report = yield
    if report.failed and call.excinfo is not None:
        resource = _absent_resource(call.excinfo)
        if resource:
            report.outcome = "skipped"
            report.longrepr = (str(item.path), item.location[1] or 0, f"Skipped: needs {resource}")
    return report


def pytest_configure(config):
    config.addinivalue_line("markers", "collider: reads the Large Defect Collider checkout beside this repository")


def pytest_collection_modifyitems(config, items):
    if COLLIDER.is_dir():
        return
    skip = pytest.mark.skip(reason="no Large Defect Collider checkout beside this repository")
    for item in items:
        if item.get_closest_marker("collider"):
            item.add_marker(skip)
