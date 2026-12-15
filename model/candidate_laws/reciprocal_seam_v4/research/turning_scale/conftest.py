"""Use the same finite trial family for every receiver test."""

import pytest

from .__main__ import replay


@pytest.fixture(scope="session")
def turning_report():
    return replay()
