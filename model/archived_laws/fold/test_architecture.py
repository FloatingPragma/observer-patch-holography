"""Native incidence, orientation and observer-readout controls."""

import pytest

from ...executable_model import carrier
from . import architecture as arch
from . import frames, law, run, instrument
import gzip
import json


@pytest.fixture(scope="module")
def levels():
    return tuple(arch.bind().values())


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


def test_all_corner_sources(levels):
    # Exercise every directed address in one independent wiring test.
    pulse = (1,) + (0,) * 11
    for g in levels:
        commands = {k: (pulse, pulse) for k in g.desk}
        readings, history = law.publish(g.mesh, commands, instrument.P)
        assert set(readings) == set(g.desk)
        for h, log in history.items():
            assert set(law.read(log, 2)) == {k for k in g.desk if k[0] in g.mesh[3][h]}
            assert set(law.read(log)) == set(g.desk)
        bad = {law.key: (pulse, law.scale(-1, pulse))}
        with pytest.raises(ValueError, match="disagree"):
            law.publish(g.mesh, bad, instrument.P)


def test_checkpoints_and_pages(levels):
    for g in levels:
        n = len(g.desk) // 3
        trials = json.loads(
            gzip.decompress((run.HERE / f"homes{n}.json.gz").read_bytes())
        )
        for _, _, _, packet in trials:
            pages = [
                (
                    tuple(k),
                    q,
                    {
                        h: [(wave, {tuple(k): pair})]
                        for h, (wave, pair) in enumerate(all_homes)
                    },
                )
                for k, q, all_homes in packet
            ]
            for home in g.mesh[3]:
                log = arch.journal(pages, home)
                assert len(log) == 5
                for tick in range(6):
                    book = arch.checkpoint(log, tick)
                    assert len(book) == tick
                    for p in frames.ports:
                        peer = g.gateway.get((home, p))
                        shared = g.mesh[3][peer] if peer is not None else ()
                        expected = {
                            (i, key): pair
                            for i, (key, pair) in enumerate(log[:tick], 1)
                            if key[0] in shared and key[0] in g.mesh[3][home]
                        }
                        assert arch.readback(g, home, p, book) == expected
    with pytest.raises(ValueError, match="outside"):
        arch.checkpoint(log, 6)
    with pytest.raises(ValueError, match="Unknown home"):
        arch.readback(g, -1, 1, {})
    with pytest.raises(ValueError, match="Unknown port"):
        arch.readback(g, 0, 12, {})
    with pytest.raises(ValueError, match="misaddressed"):
        arch.journal([(law.key, None, {0: []})], 0)


def test_settings_and_words_survive_refinement():
    def packets(n):
        for kind, i, seed, trace in json.loads(
            gzip.decompress((run.HERE / f"homes{n}.json.gz").read_bytes())
        ):
            settings = []
            for address, question, rows in trace:
                # Joint readout names the physical owner. Transport this name too.
                if kind == "joint" and isinstance(question[0], int) and n == 80:
                    question[0] //= 4
                first = rows[0][1]
                assert all(pair == first for _, pair in rows)
                settings.append((address, question, first))
            yield kind, i, seed, settings

    assert list(packets(20)) == list(packets(80))
