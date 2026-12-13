"""Independent controls for address ordering, source observations and the readout."""

from gzip import compress
from hashlib import sha256
from io import BytesIO
from math import pi

import numpy as np
import pytest

from ...dynamics import Sector
from . import contact_refine as m


def test_receipt():
    data = m.read()
    groups = data["groups"]
    assert data["bookings"]["count"] == 52699118
    assert data["bookings"]["eligible"] == 29940595
    assert data["strict_and_quiet"]["eligible"] == 215585956
    assert groups["quiet"]["charge"] == 188708265
    assert groups["quiet"]["load_only"] == 14376321
    assert groups["quiet"]["histogram"]["VD"] == groups["quiet"]["histogram"]["DV"] == 0
    assert data["strict_and_quiet"]["count"] == 12501370 + 372440984
    assert data["bookings_in_quiet"]["count"] == 50736745
    assert data["absolute_rest_energy"] is None
    assert groups[m.THIRD]["charge"] >= 45330
    assert groups["held_to_held/0"]["eligible"] == 0
    for name, g in groups.items():
        if name in ("abstained", "boundary"):
            assert not g["eligible"]
            continue
        h = g["histogram"]
        assert g["load_only"] == h["UV"] + h["VU"]
        assert g["eligible"] == sum(
            n for (a, b), n in h.items() if a != b and "D" not in (a, b)
        )
        assert g["charge"] == sum(
            n
            for (a, b), n in h.items()
            if "D" not in (a, b) and m.table.Q[a] != m.table.Q[b]
        )
    assert groups[m.HELD]["load_only"] + groups[m.HELD]["double"] == 2390006
    assert groups[m.NEUTRAL]["histogram"]["LD"] + groups[m.THIRD]["histogram"][
        "UD"
    ] in range(164833, 164893)


@pytest.mark.parametrize(
    "group,reader",
    [
        (m.THIRD, m.third_eligible),
        (m.NEUTRAL, m.neutral_eligible),
        (m.HELD, m.held_eligible),
    ],
)
def test_masks(group, reader):
    bits = m.read_masks()[group]
    n = m.table.COUNTS[group]
    for i in (0, 1, 7, 8, 65535, 65536, n - 1):
        assert reader(i) == bool((bits[i >> 3] >> (i & 7)) & 1)
    for i in (-1, n):
        with pytest.raises(IndexError):
            reader(i)
    bad = m.read_masks()
    bad[group] = bytes([bits[0] ^ 1]) + bits[1:]
    with pytest.raises(ValueError):
        m.verify(m.read(), bad)


def test_descriptor():
    values = [131, 282, 65001, 2**24 + 13]
    raw = b"".join(
        (b - a).to_bytes(4, "little")
        for a, b in zip([0] + values[:-1], values, strict=True)
    )
    blob = compress(b"".join(raw[i::4] for i in range(4)))
    block = [2, len(blob), len(values), sha256(blob).hexdigest()]
    assert m.packet(BytesIO(b"xx" + blob), block).tolist() == values
    with pytest.raises(ValueError, match="digest"):
        m.packet(BytesIO(b"xx" + blob[:-1]), block)


def test_paired_homes():
    rows = np.array([[1, 0], [1, -3], [2, -3], [0, 0], [1, 1]], "i1")
    assert "".join(m.CODES[i] for i in m.label(rows, np.arange(5))) == "ULDVC"
    rows[0, 0] = 2
    with pytest.raises(ValueError):
        m.label(rows, np.array([0]))


def test_load_contrast_independent_of_electric_record():
    for field in (-33, 0, 10):
        for launch in ((0, 4), (4, 0)):
            s = Sector(((0, 1),), dict(enumerate(launch)), (field,))
            assert s.fluxes == ((field,), (field,))
            assert abs(s.evolve(1)[1]) ** 2 == pytest.approx(0.5)
            assert abs(s.evolve(2)[1]) ** 2 == pytest.approx(1)
            assert s.hamiltonian[0, 0] - np.linalg.eigvalsh(s.hamiltonian)[
                0
            ] == pytest.approx(pi / 4)
    # A load record loses all colour information, even when the labels swap.
    for labels, excess in (((1, 1), 0), ((1, 2), pi / 4)):
        sector = Sector(((0, 1),), dict(enumerate(labels)), (0,))
        assert all(all(v in (1, 2) for v in w) for w in sector.words)
        h = sector.hamiltonian
        assert h[0, 0] - np.linalg.eigvalsh(h)[0] == pytest.approx(excess)
    assert m.status("CC") == "same_readings"


def test_independent_receiver_load_projection():
    # Separate scalar decoding by int.from_bytes(data[j::n],"little"), applying
    # only the receiver load test 1 on -3 and 0 on either zero booking.
    audit = {
        m.THIRD: (
            127764,
            "be8f5b11df97f5743db28bbc9eeb4e04edbc73eb55f4e79ac2a87665fbe1258a",
        ),
        m.NEUTRAL: (
            82260,
            "ae273edd1a47c14ac547f033281ee4e7b478260608065d31544ed7a5441fe387",
        ),
        m.HELD: (
            1193364,
            "6eb21a441d6eb02c1e710e7a94250cb611eb878b09fc9789f0c2f17fc416a123",
        ),
    }
    for group, blob in m.read_masks().items():
        assert (
            int.from_bytes(blob, "little").bit_count(),
            sha256(blob).hexdigest(),
        ) == audit[group]
