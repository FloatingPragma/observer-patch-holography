"""Independent boundary completions, detector gains and matched source cost."""

from fractions import Fraction as F
import json

import sympy as sp

from . import read


def test_replay():
    saved = json.loads((read.HERE / "record.json").read_bytes())
    assert read.experiment() == saved
    assert [
        saved["trials"][mode]["receivers"][str(x)]["first_reply"]
        for mode in ["early", "quiet"]
        for x in (read.A, read.B, read.C)
    ] == [2, 2, 2, 3, 3, 2]
    assert [
        saved["trials"][mode]["receivers"][str(x)]["delayed_reply"]
        for mode in ["early", "quiet"]
        for x in (read.A, read.B, read.C)
    ] == [3, 3, 3, 4, 4, 3]


def advance(p, initial, split):
    # Independently close missing face entries in two different algebraic
    # completions. Neither is used to identify the real exterior.
    m = len(p["ids"])
    n = len(initial)
    c = sp.zeros(n, m + 1 + max(split, 0))
    for i, (lft, rgt) in enumerate(zip(p["left"], p["right"], strict=True)):
        c[i, lft] = 1
        c[i, rgt if rgt >= 0 else m + i % (1 + split)] = -1
    w = sp.diag(
        *(
            sp.Rational(2, 3 * v)
            for v in p["corners"] + [89 + j for j in range(1 + split)]
        )
    )
    v = sp.Matrix(initial)
    last = v
    for _ in range(6):
        v, last = 2 * v - last - c * (w * (c.T * v)), v
        yield v


def test_incoming_cone_and_twin():
    p, labels, _, words = read.prepare()
    packet = json.loads((read.HERE / "record.json").read_bytes())
    for key in ("a", "b", "early", "quiet"):
        _, initial = read.burst(p, labels, words, read.CASES[key])
        for split in (0, 7):
            for j, v in enumerate(advance(p, initial, split)):
                x, y = read.beam.at(p, v, read.STATIONS[read.A], read.A)
                assert read.beam.at(p, v, read.STATIONS[read.B], read.B) == (-x, x + y)
                for station, ix in read.STATIONS.items():
                    if station == read.S:
                        continue
                    recorded = packet["trials"][key]["receivers"][str(station)][
                        "samples"
                    ]
                    if j < len(recorded):
                        assert (
                            read.strings(read.beam.at(p, v, ix, station)) == recorded[j]
                        )


def test_detector_calibration_and_pulse_distortion():
    packet = json.loads((read.HERE / "record.json").read_bytes())
    source_gain = sp.Matrix([[1, 2], [2, 1]])
    output_gain = sp.Matrix([[7, -1], [9, 3]])

    def frame(key):
        return (
            sp.Matrix(packet["controls"][str(key)]["outward_standards"])
            .applyfunc(sp.Rational)
            .T
        )

    def ratio(matrix, gain, station):
        observed = gain * matrix
        refs = frame(station)
        return observed.det() * refs.det() / (gain * refs).det()

    cases = [packet["trials"][key] for key in ("a", "b")]
    src = (
        sp.Matrix([[x["transmitter"][j] for j in (0, 2)] for x in cases])
        .applyfunc(sp.Rational)
        .T
    )
    for station in (read.A, read.B, read.C):
        dst = [x["receivers"][str(station)]["samples"] for x in cases]
        one = sp.Matrix([col[0] for col in dst]).applyfunc(sp.Rational).T
        area = abs(ratio(one, output_gain, station) / ratio(src, source_gain, read.S))
        assert area == sp.Rational(1 if station != read.C else 2, 2106)
        if station != read.C:
            two = sp.Matrix([col[1] for col in dst]).applyfunc(sp.Rational).T
            rel = (output_gain * two * source_gain) * (
                output_gain * one * source_gain
            ).inv()
            assert rel.trace() == sp.Rational(817, 234)
            assert rel.det() == sp.Rational(25573, 8424)
            assert rel.trace() ** 2 - 4 * rel.det() == sp.Rational(2591, 54756)
    # A genuine 90-degree rotation with twice the amplitude passes both tests.
    ideal = 2 * sp.Matrix([[0, -1], [1, 0]])
    rel = output_gain * ideal * output_gain.inv()
    assert rel.trace() ** 2 - 4 * rel.det() < 0
    assert ratio(ideal * src, output_gain, read.A) == 4 * ratio(
        src, source_gain, read.S
    )


def test_cost_and_tag():
    p, labels, base, words = read.prepare()
    for w in (3, -4):
        _, v = read.burst(p, labels, words, (2, 4, w))
        # The signed overlap is one edge per neighboring pair of loops.
        expected = 54 * (2 * 2 + 4 * 4) + 18 * 2 * 4 + 96 * w * w + 24 * 4 * w
        assert (
            sum((s + e) ** 2 - e**2 for s, e in zip(v, base, strict=True))
            == expected
            == 2376
        )
    for owner, tap in read.RETURNS.items():
        _, current = read.single(p, labels, owner, tap)
        reply = next(advance(p, current, 2))
        assert abs(reply[34]) == F(4 if owner == read.B else 1, 117)
        assert reply[36] == reply[34] and reply[134] == 0
