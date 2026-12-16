"""Share the expensive synthetic draws across the point comparisons."""

import pytest

from .__main__ import run


@pytest.fixture(scope="session")
def panels():
    return run(raw=True)
