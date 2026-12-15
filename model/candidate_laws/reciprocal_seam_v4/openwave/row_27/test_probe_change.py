"""Independent full-word turns for the signed pulse response and controls."""

from functools import cache
import json
from math import pi

import numpy as np
import pytest

from ...dynamics import Sector, RATE
from . import probe_change as p

E, D = (1, 1), (1, 1, -1, -1)


@cache
def sector(marks):
    edges = [(i, i + 1) for a in (0, 1) for i in range(a, p.SIZE - 1, 2)]
    labels = dict.fromkeys(range(p.SIZE), 1)
    labels.update(enumerate(marks))
    s = Sector(edges, labels, [0] * len(edges))
    assert RATE == pi / 4 and not s.electric.any()
    return s


def fly(amps, first, stop):
    # Gaussian dyadic entries throughout, with normalizations applied last.
    key = next(iter(amps))
    s = sector(tuple(x for x in (2, 3) if x in key))
    v = np.array([amps.get(w, 0) for w in s.words], complex)
    for t in range(first, stop):
        for k in s.layers[t % 2]:
            v = ((v + v[s.swaps[k]]) - 1j * (v - v[s.swaps[k]])) / 2
    assert np.vdot(v, v).real == sum((x.conjugate() * x).real for x in amps.values())
    return {w: z for w, z in zip(s.words, v, strict=True) if z}


def add(amps, start, weights, letter):
    result = {}
    for w, z in amps.items():
        for i, d in enumerate(weights, start):
            if w[i] == 1:
                out = w[:i] + (letter,) + w[i + 1 :]
                result[out] = result.get(out, 0) + d * z
    return result


def ordered(profile, marked, first, start, weights, stop, target, analyser):
    wave = {(1,) * p.SIZE: 1}
    if marked:
        wave = add(wave, 10, profile, 2)
    before = fly(wave, 0, first)
    after = fly(before, first, stop)
    branch = fly(add(before, start, weights, 3), first, stop)
    detect = add(after, target, analyser, 3)
    return sum(v.conjugate() * branch.get(w, 0) for w, v in detect.items()) / (
        len(profile) if marked else 1
    )


def test_actual_turns_and_retarded_sign():
    for marked, expect in ((False, 0), (True, 3 / 4096)):
        a, b = [ordered(k, marked, 2, 10, k, 6, 10, k) / len(k) for k in (E, D)]
        assert 2 * (a * b).imag == expect
        assert p.current(p.guide.D, marked) == pytest.approx(b, abs=1e-13)
        assert p.current(p.guide.E, marked) == pytest.approx(a, abs=1e-13)
    for sender, when, phase in [(7, 1, 1), (6, 0, (1 + 1j) / 2)]:
        for marked, expect in ((False, (-1 - 1j) / 8), (True, (-19 - 9j) / 128)):
            raw = ordered(D, marked, when, sender, (1,), 6, 12, (1,))
            assert raw == expect * phase
            x = p.launch(p.guide.D if marked else None)
            read = p.record(x, sender, when, 12, 6)
            assert complex(*read["response"]) == pytest.approx(raw, abs=1e-14)
            assert read["source_at_send"] == read["source_at_end_without_probe"] == 0
            for t in range(when, 6):
                assert p.record(x, sender, when, 12, t)["plus"]["signal"] == 0
            assert read["plus"]["signal"] == pytest.approx(2.0 ** (when - 7))


def test_unprobed_word_and_forced_front():
    # When 3 transfers in every contact it swaps deterministically across the
    # occupied bond. After crossing 2 once it cannot be overtaken.
    start = p.launch(p.guide.D)
    ordinary = p.advance(start, 1, 6)[:, p.EMPTY]
    for z in (1, -1, 1j):
        forced = start[:, p.EMPTY].copy()
        for t in range(1, 6):
            for i in range(t % 2, p.SIZE - 1, 2):
                a, b = forced[i : i + 2]
                if i == 6 + t:
                    assert a == 0
                    forced[i : i + 2] = [z * b, 0]
                else:
                    forced[i : i + 2] = [
                        (a + 1j * b) / (1 + 1j),
                        (b + 1j * a) / (1 + 1j),
                    ]
        front = ((1 + 1j) / 2) ** 5
        assert np.vdot(forced, forced) == 1
        score = front * np.vdot(ordinary, forced)
        assert score == (-8 - 8j - (11 + 1j) * z) / 128
        read = p.record(start, 7, 1, 12, 6, contact=z)
        assert complex(*read["response"]) == pytest.approx(score)
        assert read["minus"]["signal"] == pytest.approx(1 / 64)


def test_detector_controls_and_receipt():
    result = p.report()

    def compare(row, record):
        if isinstance(row, dict):
            assert row.keys() == record.keys()
            for k, v in row.items():
                compare(v, record[k])
        elif isinstance(row, str):
            assert row == record
        else:
            assert row == pytest.approx(record, abs=1e-13)

    compare(result, json.loads(p.OUT.read_text()))
    for name, want in (("E", 0.5), ("D", 0.75)):
        assert sum(result["source_odd_9_11_13"][name]) == pytest.approx(want)
    cases = result["written_at_1_read_at_6"]
    assert cases["translated"] == cases["blank"]
    assert cases["frozen"]["response"] == [0, 0]
    assert cases["pulse"]["plus"]["source"] == pytest.approx(1 / 256)
    assert result["overlap"]["response"] == pytest.approx([0.75, 0])
    assert result["overlap"]["source_at_send"] == 0.25
