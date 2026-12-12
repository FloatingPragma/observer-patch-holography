"""Independent pulse propagation, adverse readings and angular controls."""

from fractions import Fraction as F
import json
from math import sqrt

import pytest
import sympy as sp

from ..echo.read import step
from . import angles, read


@pytest.fixture(scope="module")
def bench():
    packet = json.loads((read.HERE / "record.json").read_bytes())
    p, labels, base, words = read.prepare(read.cuts.source.source_data())
    return packet, p, labels, base, words


def test_receipt_and_scope(bench):
    packet, p, labels, _, (a, b, _) = bench
    assert read.experiment() == packet
    assert packet["original_pairs"]["pairs"] == 1189
    assert len(a) == len(b) == 10 and a[0] == b[0]
    assert set(read.write(p, labels, a + a[::-1])) == {0}
    with pytest.raises(AssertionError):
        read.write(p, labels, a[:-1])
    # A non-twin with the same two closed independent circuits must fail the census.
    changed = dict(p, left=list(p["left"]), right=list(p["right"]))
    changed["right"][0] = 3
    with pytest.raises(AssertionError):
        read.census([changed])


def test_two_free_legs(bench):
    packet, p, labels, base, (a, b, tag) = bench
    n = len(p["ids"])
    assert {j for j in p["right"] if j < 0} == {-1}
    for row in packet["trials"]:
        u, v = row["turns"]
        # Order must be immaterial after the closed word. Reuse the parked charge.
        pulse = read.write(p, labels, read.word(b, v) + read.word(a, u))
        e, f = step(p, [x + y for x, y in zip(base, pulse, strict=True)], [F(0)] * n)
        baseline, _ = step(p, base, [F(0)] * n)
        assert [str(z) for z in read.at(p, baseline, read.RX, read.RECEIVE)] == packet[
            "receiver_blank"
        ]
        changes = [x - y for x, y in zip(e, baseline, strict=True)]
        assert read.at(p, changes, read.RX, read.RECEIVE) == (
            -F(v, 12),
            F(v - 2 * u, 39),
            F(8 * u + 9 * v, 156),
        )
        observed = read.at(p, changes, read.TX, read.SEND)
        assert list(map(str, observed)) == row["launch_after"]
        for wait in (0, 1):
            before, flux = (e, f) if wait == 0 else step(p, e, f)
            # This chart truncation only creates a common exterior on the two trials.
            # Independent added fields also cancel in the difference below.
            common = [x + F(i, 11) for i, x in enumerate(before)]
            echo = read.write(p, labels, tag if row["reply"] else [])
            active = [x + y for x, y in zip(common, echo, strict=True)]
            assert read.at(p, common, read.TX, read.SEND) == read.at(
                p, active, read.TX, read.SEND
            )
            live, _ = step(p, active, flux)
            blank, _ = step(p, common, flux)
            returned = read.at(
                p, [x - y for x, y in zip(live, blank, strict=True)], read.TX, read.SEND
            )
            assert list(map(str, returned)) == row["live_minus_blocked_at_two"]
            assert bool(any(returned)) == bool(u or v)
            assert row["delayed_first" if wait else "prompt_first"] == (
                wait + 2 if any(returned) else None
            )


def test_matrix_and_error(bench):
    packet, *_ = bench
    assert len(packet["five_lines"]) == 6
    for frame in packet["five_lines"]:
        m = sp.Matrix([[sp.Rational(x) for x in row] for row in frame["rows"]])
        assert m.det() == sp.Rational(frame["determinant"])
        assert m.rank() == 5
        assert 4 * max(sum(abs(x) for x in row) for row in m.inv().tolist()) < 324
    with pytest.raises(ValueError):
        angles.coordinates([0, 0, 0])


def test_projected_axis_and_unequal_angle_control():
    # Known axes, launch slopes with five different magnitudes, D=4/9.
    # The radial and tangential axes in each plane have equal Euclidean unit length.
    radial = [1 / sqrt(2), -1 / sqrt(2), 0]
    transverse = [1 / sqrt(6), 1 / sqrt(6), -2 / sqrt(6)]

    def row(sine):
        vec = [
            sqrt(1 - sine**2) * x + sine * y
            for x, y in zip(radial, transverse, strict=True)
        ]
        norm = read.dot(vec, vec)
        u, v = [x * x / norm - 1 / 3 for x in vec[:2]]
        proj = read.dot(radial, vec) ** 2 / norm
        assert proj == pytest.approx(0.5 + 1.5 * (u + v))
        assert 1 - proj == pytest.approx(sine**2)
        return u, v

    for i in range(1, 6):
        s = i / 7
        x, y = row(s)
        u, v = row(s * 2 / 3)
        assert 0.5 - 1.5 * (u + v) == pytest.approx(4 / 9 * (0.5 - 1.5 * (x + y)))
