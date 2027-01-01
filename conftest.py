"""Every test starts at the default working precision.

Several calculations set the global precision of python-flint, mpmath or decimal and leave it set. A later
test in the same process would then compute at that precision and read different digits. The fixtures below
reset the three contexts before each test module and before each test.

Test modules carry their full dotted name (pytest.ini), and most experiment folders are namespace packages. Python
works out the path of a namespace package from its parent twice per level, in __iter__ and again in __len__, so the
time to import a test doubles with every folder: 16 seconds at a depth of 20, days at 35. __iter__ always runs first
and stores the fresh path, so __len__ below reads the stored one.
"""

from __future__ import annotations

import decimal
from importlib import _bootstrap_external

import pytest

_namespace_path = getattr(_bootstrap_external, '_NamespacePath', None)
if _namespace_path is not None:
    _namespace_path.__len__ = lambda self: len(self._path)


def _default_precision() -> None:
    try:
        from flint import ctx
    except ImportError:
        pass
    else:
        ctx.prec = 53
    try:
        import mpmath
    except ImportError:
        pass
    else:
        mpmath.mp.prec = 53
    decimal.setcontext(decimal.Context())


@pytest.fixture(autouse=True, scope="module")
def _module_starts_at_default_precision():
    _default_precision()
    yield


@pytest.fixture(autouse=True)
def _test_starts_at_default_precision():
    _default_precision()
    yield
