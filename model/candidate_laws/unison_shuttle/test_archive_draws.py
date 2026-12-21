"""Verify ordinary meter draws before checking the downstream seals."""

import os

import numpy as np
import pytest

from ..unison_loom import archive_math
from . import archive_draws, law


def test_normal_stream(archive_arithmetic):
    rng = law.np.random.default_rng(1892002)
    native = np.random.default_rng(1892002)
    for generator in (rng, native):
        generator.integers(7, size=320)
        generator.permutation(320)
    batch = rng.normal(size=(60, 2088))
    control = native.standard_normal(batch.shape)
    np.testing.assert_array_max_ulp(batch, control, maxulp=2)
    assert rng.bit_generator.state == native.bit_generator.state
    assert rng.random() == native.random()
    if os.environ.get("OPH_REPLAY_KERNEL"):
        assert isinstance(rng, archive_draws.Draws)
        assert type(native) is np.random.Generator
        assert batch[42, 856].hex() == "0x1.e6ab541722518p+1"
        worker = archive_math.current.get()
        before = native.bit_generator.state["state"]
        z = native.normal(size=16)
        after = native.bit_generator.state["state"]
        with pytest.raises(ArithmeticError, match="different PCG64"):
            worker.normal(before, z, before)
        z[0] = 0.0
        with pytest.raises(ArithmeticError, match="beyond tail rounding"):
            worker.normal(before, z, after)
    else:
        np.testing.assert_array_equal(batch, control)
