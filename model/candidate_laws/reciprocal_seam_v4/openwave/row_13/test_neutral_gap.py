"""Binary probe control and independent reconstruction of its coherent returns."""

from collections import defaultdict
import cmath
import json
from hashlib import sha256
from math import cos, exp, hypot, pi, sin

import numpy as np

from . import neutral_gap as g


def paths(side, charge, different, n):
    # Merge the neutral tokens when identical, summing interfering paths.
    q = (charge, 0, 0)

    def energy(word):
        a, _, b = word
        return ((q[a] - 3 * (side == "P")) ** 2 + q[b] ** 2) / 108

    def retain(word):
        return word if different else tuple(min(i, 1) for i in word)

    states = {retain((0, 1, 2)): 1}
    for t in range(n):
        result = defaultdict(complex)
        for word, v in states.items():
            a, b, c = word
            other = (a, c, b) if t % 2 == 0 else (b, a, c)
            d = (energy(other) - energy(word)) / 2
            w = hypot(d, pi / 4)
            u = v * cmath.exp(-1j * (energy(word) + d + pi / 4))
            result[word] += u * (cos(w) + 1j * d * sin(w) / w)
            result[other] += u * 1j * pi / 4 * sin(w) / w
        states = result
    return sum(abs(v) ** 2 for word, v in states.items() if word[0] == 0)


def test_two_neutral_controls():
    raw, actual = json.loads(g.OUT.read_text()), g.report(with_lines=False)
    assert raw["contacts"] == [list(p) for p in g.CONTACTS]
    for field in ("manifest", "chart", "ranks", "stops"):
        assert raw[field] == actual[field]
    for side in "NP":
        for label in (1, 2, 3, 5):
            key = "5" if label == 5 else "1"
            for k, n in enumerate(raw["stops"]):
                row = raw[side]["returns"][key][k]
                np.testing.assert_allclose(
                    row, actual[side]["returns"][key][k], atol=1e-12, rtol=0
                )
                expected = [
                    paths(side, g.dynamics.CHARGE_THIRDS[label], i, n) for i in (0, 1)
                ]
                np.testing.assert_allclose(row, expected, atol=1e-12, rtol=0)
                for ref in (0, 4):
                    other = [
                        g.return_rate(g.circuit(side, label, y, ref), n) for y in (0, 4)
                    ]
                    np.testing.assert_allclose(
                        other, row if ref == 0 else row[::-1], atol=1e-12, rtol=0
                    )
                assert abs(row[0] - row[1]) > (0.066 if n == 32 else 0.005)


def test_earliest_exposed_vacancy():
    saved = json.loads(g.OUT.read_text())
    for side, initial, floor in [("N", 0, 0.372), ("P", -3, 0.401)]:
        assert saved[side]["vacancy_floor"] > floor
        assert (
            abs(
                g.report(with_lines=False)[side]["vacancy_floor"]
                - saved[side]["vacancy_floor"]
            )
            < 1e-12
        )
        for label in (1, 5):
            step = g.dynamics.Sector([(g.X, g.Y)], {g.X: 0, g.Y: label}, [initial])
            ix = step.swaps[0, 0]
            assert step.words[ix] == (label, 0) and step.fluxes[ix][0] % 4
            assert abs(step.evolve(1)[ix]) > 0.705


def test_all_attempts_from_four_charge_readings():
    raw = json.loads(g.OUT.read_text())
    early = json.loads(g.OUT.with_name("neutral_return.json").read_text())
    error = 0.000021
    for m, side in enumerate("NP", 1):
        joint = raw[side]["joint4"]
        source = g.pair.N_PHASE if m == 1 else g.pair.P_PHASE
        assert joint["input_sha256"] == sha256(source.read_bytes()).hexdigest()
        probes = np.zeros((3, 4))
        missing = np.ones(4)
        for label, charge in (("1", 1), ("5", -3)):
            start = np.array(joint["charge_at_Y"][label])
            missing -= start
            a = -3 * (m - 1)
            w = hypot(pi / 4, charge * (2 * a + charge) / 216)
            hop = (pi / 4 * sin(w) / w) ** 2
            scores = np.array(
                [1, paths(side, charge, False, 4), paths(side, charge, True, 4)]
            )
            probes += hop * np.outer(scores, start)
        # B9 outer U requires two half-probability hops out of the initial Y.
        np.testing.assert_allclose(
            missing * m / (4 * (m + 1)),
            np.array(early[side]["gap9"]) / early["unit"],
            atol=1e-8,
            rtol=0,
        )
        for key, values in zip(
            ("arrival", "vacancy", "upper", "contrast"),
            [*probes, probes[2] - probes[1]],
            strict=True,
        ):
            a, b, x, y = values
            centre = (a + b) / 2
            radius = hypot((a - b) / 2, x - centre, y - centre)
            np.testing.assert_allclose(
                joint[key], [centre - radius, centre + radius], atol=1e-11, rtol=0
            )
        if side == "N":
            assert joint["vacancy"][1] + error + 0.001 < 0.058
            assert joint["contrast"][0] - 2 * error > 0.0036
        else:
            assert joint["vacancy"][0] - error - 0.001 > 0.058
            assert joint["contrast"][1] + 2 * error < -0.0096
    assert 4 * exp(-2 * 10_000_000 * 0.001**2) < 1e-8
