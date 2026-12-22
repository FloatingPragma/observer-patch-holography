"""Check shifted signed boundaries directly on native rail words."""

from itertools import product

import numpy as np
from scipy.linalg import expm, schur

from ..charge_open_tag.test_measure import closed_cycle, full_clock, native_contact
from . import measure


def direct_open_clock(length, width, kind, target):
    guide = measure.Guide(length, "native", 1)
    dwell = guide.period - measure.opened.DELTA
    rails = [
        tuple(port for bit in bits for port in (2 - 2 * bit, 2 * bit))
        for bits in product((0, 1), repeat=length)
    ]
    diag, frame = schur(closed_cycle(rails, dwell, 0), output="complex")
    initial = frame[:, np.argmin(-np.angle(diag.diagonal()))]
    if kind == "parent":
        initial = initial * np.array([row[0] - 1 for row in rails])
    elif kind == "packet":
        initial = initial * np.array([row[2] - 1 for row in rails])
    wave = np.linalg.matrix_power(closed_cycle(rails, dwell, 1), 4 * length) @ initial
    split = 2 * (length - width)
    exposed = rails.copy()
    for word in rails:
        out = list(word)
        out[split - 1 : split + 1] = word[split - 1 : split + 1][::-1]
        if tuple(out) not in rails:
            exposed.append(tuple(out))
    incoming = np.zeros(len(exposed), complex)
    incoming[: len(rails)] = wave
    link = native_contact(exposed, split - 1, split)
    open_exchange = link - np.diag(link.diagonal())
    outgoing = expm(-1j * dwell * open_exchange) @ incoming
    for stock in (incoming, outgoing):
        assert abs(np.vdot(stock, open_exchange @ stock).real) < 3e-14
    index = {word: pos for pos, word in enumerate(exposed)}
    swap = [index[(w[1], w[0], *w[2:])] for w in exposed]
    result = []
    for source in (1, -1, None):
        joint = outgoing if source is None else (outgoing + source * outgoing[swap]) / 2
        slots = []
        for charge in measure.opened.SIGNS:
            sector = [
                i
                for i, row in enumerate(exposed)
                if sum(row[split:]) - 2 * width == charge
            ]
            words = [exposed[i] for i in sector]
            assert all(sum(row[:split]) - split == -charge for row in words)
            clock = full_clock(
                closed_cycle(words, dwell, 1), words, target * guide.period
            )
            prob = np.linalg.norm(clock @ joint[sector]) ** 2
            left = np.linalg.norm(joint[sector]) ** 2
            slots.append([prob, left - prob])
        result.append(slots)
    return np.asarray(result)


def test_both_held_apertures_match_full_native_clock():
    length = 5
    guide = measure.Guide(length, "native", 1)
    dwell = guide.period - measure.opened.DELTA
    for width in (2, 3):
        _, signed = measure.frozen_neighbor_clock(width, 1, dwell, 0.1)
        low = guide.phi[0] / guide.period
        for target in (low, signed["positive_signed_line"]):
            for kind in ("parent", "sham", "packet"):
                exact = direct_open_clock(length, width, kind, target)
                rows = measure.arm(length, width, "native", 1, kind, target, 0.097)
                observed = np.asarray(
                    [
                        r["charge_then_clock_per_original_launch"]
                        for r in rows["record_banks"]
                    ]
                )
                np.testing.assert_allclose(exact, observed, atol=5e-12, rtol=0)
                if target != low:
                    assert np.min(exact[2, [0, 2], 0]) > 1e-10
