"""Use the original numerical operations for complete Latch archive replays."""

import os
from unittest.mock import patch

import numpy as np
import pytest

from model.candidate_laws.unison_latch import law
from model.candidate_laws.unison_loom import archive_math
from model.candidate_laws.unison_shuttle.archive_draws import ArchiveNumpy


@pytest.fixture(scope="module")
def latch_archive_replay():
    root = os.environ.get("OPH_REPLAY_KERNEL")
    if not root:
        yield
        return

    native_simulate = law.simulate

    def simulate(*args, **kwargs):
        kwargs.setdefault("source", ArchiveNumpy.default_rng)
        return native_simulate(*args, **kwargs)

    # The ordinary law's default source was bound at definition time.
    # Controlled sources allocate their own generators and retain every
    # recorded intervention on the independent original draw stream.
    with (
        archive_math.arithmetic(root),
        patch.object(np.random, "default_rng", ArchiveNumpy.default_rng),
        patch.object(law, "simulate", simulate),
    ):
        yield
