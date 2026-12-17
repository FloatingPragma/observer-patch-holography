"""Every test starts at the default working precision.

Several calculations set the global precision of python-flint, mpmath or decimal and leave it set. A later
test in the same process would then compute at that precision and read different digits. The fixtures below
reset the three contexts before each test module and before each test.
"""

from __future__ import annotations

import decimal

import pytest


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
