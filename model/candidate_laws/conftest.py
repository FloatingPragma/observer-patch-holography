"""Use the published numerical operations for bytewise archive replays."""

import os

import pytest


@pytest.fixture(scope="module")
def archive_arithmetic():
    """Only readers of the original archives opt in. Native runs keep NumPy."""
    root = os.environ.get("OPH_REPLAY_KERNEL")
    if not root:
        yield
        return

    from model.candidate_laws.unison_loom.archive_math import arithmetic

    with arithmetic(root):
        yield
