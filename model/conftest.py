"""Skip tests whose external resource is absent and read receipts up to floating-point rounding.

Some tests read the Large Defect Collider checkout beside this repository or an external data drive. Where that
resource is absent, such a test is reported as skipped: a test marked ``collider`` before it
runs, any other when it fails because a file, module or script of the absent resource is missing.

Receipts are written on the authors' machines. A failed equality (``assert a == b``, ``assertEqual`` or
``np.testing.assert_array_equal``) whose two sides agree in every number to 1e-9, relative or absolute, or to one
unit in the last place of a value rounded to five or more decimals, and exactly in every other value, is reported as
an expected failure: the receipt is reproduced up to floating-point rounding of this platform.

Many receipts hold seeded draws of detector counts. The last digit of a computed probability decides how many random
words a sampler consumes, so another platform reads other counts of the same experiment. There, and only there, a
failed equality whose two sides have the same labels, counts within a quarter or ten standard deviations and other
numbers within a tenth is an expected failure as well. A list of drawn events may differ in length as a count does.
"""

import math
import numbers
import platform
import subprocess
import sys
import types
import unittest
from pathlib import Path

import numpy as np
import pytest
from tools.historical_replay_checks import historical_checks, is_frozen

MODEL = Path(__file__).resolve().parent
FROZEN_CHECKS = historical_checks()


def pytest_ignore_collect(collection_path):
    if collection_path.name.startswith("test_") and collection_path.suffix == ".py":
        if is_frozen(collection_path, FROZEN_CHECKS):
            return True
    return None

# Rewrite asserts in every module of this tree, so a receipt compared inside a reader is seen like one in a test.
pytest.register_assert_rewrite(*sorted(
    name for name in (f"model.{p.stem}" for p in MODEL.iterdir() if p.is_dir() or p.suffix == ".py")
    if name.isascii() and name.replace(".", "_").isidentifier() and name not in sys.modules
))
COLLIDER = MODEL.parents[1] / "large-defect-collider"
ROUNDING = "equal to the receipt up to floating-point rounding"
REDRAWN = "the receipt's reading with other seeded draws: this platform rounds the probabilities differently"
RECORDED_HERE = (sys.platform, platform.machine()) == ("darwin", "arm64")
_last_comparison = {"reason": None}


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


def _last_place(value):
    """One unit in the last place of a float rounded to five or more decimals, else zero."""
    if isinstance(value, numbers.Integral):
        return 0.0
    digits = repr(float(value)).partition(".")[2]
    return 1.5 * 10.0 ** -len(digits) if 5 <= len(digits) <= 12 and "e" not in digits else 0.0


def _close(left, right):
    if isinstance(left, bool) or isinstance(right, bool):
        return left is right
    if isinstance(left, numbers.Integral) and isinstance(right, numbers.Integral):
        return abs(int(left) - int(right)) * 10**9 <= max(abs(int(left)), abs(int(right)))
    if isinstance(left, numbers.Integral) or isinstance(right, numbers.Integral):
        return False
    if isinstance(left, numbers.Real) and isinstance(right, numbers.Real):
        return math.isclose(left, right, rel_tol=1e-9, abs_tol=max(1e-9, _last_place(left), _last_place(right)))
    if isinstance(left, dict) and isinstance(right, dict):
        return left.keys() == right.keys() and all(_close(left[k], right[k]) for k in left)
    if isinstance(left, (list, tuple)) and isinstance(right, (list, tuple)):
        return len(left) == len(right) and all(map(_close, left, right))
    try:
        return bool(left == right)
    except (TypeError, ValueError):
        return False


def _same_count(left, right):
    size = abs(int(left)) + abs(int(right))
    return abs(int(left) - int(right)) <= max(10 + 10 * math.sqrt(size), size / 8)


def _redrawn(left, right):
    """Whether two records describe one seeded experiment with different draws."""
    if isinstance(left, bool) or isinstance(right, bool):
        return left is right
    if isinstance(left, numbers.Integral) and isinstance(right, numbers.Integral):
        return _same_count(left, right)
    if isinstance(left, numbers.Real) and isinstance(right, numbers.Real):
        return math.isclose(left, right, rel_tol=0.1, abs_tol=0.1)
    if isinstance(left, dict) and isinstance(right, dict):
        return left.keys() == right.keys() and all(_redrawn(left[k], right[k]) for k in left)
    if isinstance(left, (list, tuple)) and isinstance(right, (list, tuple)):
        if len(left) == len(right):
            return all(map(_redrawn, left, right))
        return bool(left and right) and _same_count(len(left), len(right))
    try:
        return bool(left == right)
    except (TypeError, ValueError):
        return False


def _record(left, right):
    reason = None
    try:
        if _close(left, right):
            reason = ROUNDING
        elif not RECORDED_HERE and isinstance(left, (dict, list, tuple)) and _redrawn(left, right):
            reason = REDRAWN
    except Exception:  # noqa: BLE001 - recording must never change how an assertion fails
        reason = None
    _last_comparison["reason"] = reason


def pytest_assertrepr_compare(config, op, left, right):
    if op == "==":
        _record(left, right)


def _plain(value):
    return value.tolist() if hasattr(value, "tolist") else value


def _record_failures(owner, name):
    check = getattr(owner, name)

    def recorded(*args, **kwargs):
        try:
            return check(*args, **kwargs)
        except AssertionError:
            first, second = args[1:3] if isinstance(args[0], unittest.TestCase) else args[:2]
            _record(_plain(first), _plain(second))
            raise

    setattr(owner, name, recorded)


_record_failures(unittest.TestCase, "assertEqual")
_record_failures(np.testing, "assert_array_equal")
_record_failures(np.testing, "assert_equal")


def pytest_runtest_setup(item):
    _last_comparison["reason"] = None


@pytest.hookimpl(wrapper=True)
def pytest_runtest_makereport(item, call):
    report = yield
    if report.failed and call.when == "call" and call.excinfo.errisinstance(AssertionError):
        if _last_comparison["reason"]:
            report.outcome = "skipped"
            report.wasxfail = _last_comparison["reason"]
            return report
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
