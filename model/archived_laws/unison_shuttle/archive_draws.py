"""Reproduce the original normal sampler on ordinary Shuttle and Thread runs."""

from contextlib import contextmanager
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from ..unison_loom import archive_math
from . import law


class Draws(np.random.Generator):
    def normal(self, *, size):
        before = self.bit_generator.state["state"]
        native = super().normal(size=size)
        return archive_math.current.get().normal(
            before, native, self.bit_generator.state["state"]
        )


class ArchiveNumpy:
    """Keep the original NumPy module and other experiments' streams untouched."""

    @staticmethod
    def default_rng(seed):
        return Draws(np.random.PCG64(seed))

    def __init__(self):
        self.random = SimpleNamespace(default_rng=self.default_rng)

    def __getattr__(self, name):
        return getattr(np, name)


@contextmanager
def replay(root):
    # Shuttle's source bytes are part of the archive manifest. As with the
    # controlled openings, scope the input provider to that module only.
    with archive_math.arithmetic(root), patch.object(law, "np", ArchiveNumpy()):
        yield
