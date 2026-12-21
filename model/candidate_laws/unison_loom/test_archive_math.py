"""Verify the archive arithmetic interface independently of any archive."""

from io import BytesIO
from hashlib import sha256
import os
from types import SimpleNamespace

import numpy as np
import pytest

from ..chime import sphere
from ..unison_spindle import trial_booking
from . import archive_math as backend, connection


def test_untrusted_or_truncated_kernel(tmp_path):
    with pytest.raises(ValueError, match="Collider docs/kernel"):
        with backend.arithmetic(tmp_path):
            pytest.fail("unverified kernel")
    assert backend.current.get() is None
    pipe = SimpleNamespace(stdout=BytesIO(b"\0" * 399), stdin=BytesIO())
    worker = backend.Operations(pipe)
    with pytest.raises(EOFError, match="short reply"):
        worker.matrices(1)
    for bad in ([256], [-1], [1.5], [[1, 2]]):
        with pytest.raises(ValueError, match="port number"):
            worker.turns(bad, np.ones(1))
    with pytest.raises(ValueError, match="contrast"):
        worker.turns([0, 1], np.ones(1))
    with pytest.raises(ValueError, match="five by five"):
        backend.matrices(np.zeros((1, 4, 5)), 1)
    assert pipe.stdin.getvalue() == b""


def step(level):
    faces = sphere.sphere(level).tolist()
    mesh = connection.Mesh(
        dict(
            faces=faces,
            neighbors=sphere.adjacency(faces),
            ballots=list(range(len(faces))),
            level=level,
        )
    )
    n = len(mesh.ends)
    d = np.linspace(-2, 2, n)
    link = connection.turns(np.arange(n) % 12, d)
    loops, gradient = mesh.evaluate(link)
    np.testing.assert_array_equal(mesh.loops(link), loops)
    new, electric = mesh.step(link, np.zeros_like(link), np.sin(d))
    return link, loops, gradient, new, electric


def test_port_rotations_rings_and_updates():
    levels = (1, 2, 1)
    native = [step(level) for level in levels]
    root = os.environ.get("OPH_REPLAY_KERNEL")
    if root:
        with backend.arithmetic(root):
            assert backend.current.get() is not None
            for level, expected in zip(levels, native, strict=True):
                for a, b in zip(step(level), expected, strict=True):
                    np.testing.assert_allclose(a, b, atol=1e-13, rtol=0)
    assert backend.current.get() is None


def test_native_receipt_source_identities(tmp_path, monkeypatch):
    for name, (reviewed, original) in trial_booking.NATIVE_SOURCE_IDENTITIES.items():
        source = trial_booking.loom.HERE / name
        assert sha256(source.read_bytes()).hexdigest() == reviewed
        assert trial_booking.digest(source) == original
        other = tmp_path / name
        other.write_bytes(source.read_bytes())
        assert trial_booking.digest(other) == reviewed
        with monkeypatch.context() as patch:
            patch.setattr(trial_booking.loom, "HERE", tmp_path)
            other.write_bytes(other.read_bytes() + b"\n")
            assert trial_booking.digest(other) == sha256(other.read_bytes()).hexdigest()
        token = backend.current.set(object())
        try:
            assert trial_booking.digest(source) == reviewed
        finally:
            backend.current.reset(token)
