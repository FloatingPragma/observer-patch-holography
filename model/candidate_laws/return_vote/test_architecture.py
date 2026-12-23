"""Native incidence, orientation and observer-readout controls."""

import pytest

from ...executable_model import carrier
from . import architecture as arch
from . import frames
from .screen import screens


@pytest.fixture(scope="module")
def levels():
    source = screens()
    old = arch.bridge(next(source))
    fine = arch.bridge(next(source), old.desk)
    return old, fine


def test_native_bridge_and_refinement(levels):
    old, fine = levels
    assert old.counts == dict(
        homes=20,
        inner=600,
        external=30,
        corners=12,
        nerve=302,
        flags=120,
        ordered_triples=720,
    )
    assert fine.counts == dict(
        homes=80,
        inner=2400,
        external=120,
        corners=42,
        nerve=1982,
        flags=480,
        ordered_triples=4320,
    )
    assert arch.refinement(old, fine) == dict(
        naive_errors=120, surviving_flags=120, inherited_addresses=60
    )


def test_naive_projection_control(levels):
    old, fine = levels
    # Two corner children of the first parent meet only at a new midpoint.
    pair = frozenset([0, 1])
    (m,) = fine.common[pair]
    assert m not in old.mesh[3][0]
    naive = frozenset(i // 4 for i in pair)
    closed = fine.coarsen(pair)
    assert len(old.common[naive]) == 3
    assert len(old.common[closed]) == 2
    assert old.common[closed] < old.common[naive]
    with pytest.raises(ValueError, match="sharing a corner"):
        fine.coarsen(range(80))
    with pytest.raises(ValueError, match="80-home"):
        old.coarsen([0])


def test_gateway_control(levels):
    old, _ = levels
    native = carrier.federation(0)
    # Keep the same neighbouring homes. Move one endpoint to an unused port.
    x, y = native.external[0]
    h = x // 12
    new = next(p for p in frames.ports if (h, p) not in old.gateway)
    native.seams[native.seams.index((x, y))] = 12 * h + new, y
    with pytest.raises(AssertionError, match="Gateway mismatch"):
        arch.seams(old.mesh, old.desk, native)


def test_internal_control(levels):
    old, _ = levels
    native = carrier.federation(0)
    native.seams.remove((0, 1))
    with pytest.raises(AssertionError, match="Internal seam mismatch"):
        arch.seams(old.mesh, old.desk, native)


def test_checkpoint_and_reads(levels):
    assert [
        arch.archive_check(data, seed) for data in levels for seed in arch.SEEDS
    ] == [120, 120, 920, 920]
    # The addition number remains local even when there is a gap in delivery.
    log = [(0, {"a": 1}), (4, {"b": 2})]
    assert arch.checkpoint(log, 1) == {"a": 1}
    assert arch.checkpoint(log, 2) == {"a": 1, "b": 2}
    with pytest.raises(ValueError, match="outside"):
        arch.checkpoint(log, 3)


def test_page_leak_control(levels, monkeypatch):
    old, _ = levels
    read = arch.readback

    def leaky(data, home, port, book):
        if book and (home, port) not in data.gateway:
            return book
        return read(data, home, port, book)

    monkeypatch.setattr(arch, "readback", leaky)
    with pytest.raises(AssertionError, match="Port readback mismatch"):
        arch.archive_check(old, arch.SEEDS[0])
