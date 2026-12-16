"""Independent guide checks using registered words and two fixed pilots."""

import json
from math import pi

import numpy as np

from ...dynamics import Sector
from . import early_ruler as er


def test_ruler_and_held_echo():
    for d in (2, 3, 6):
        for angle in (pi / 6, pi / 4, 0.87):
            tape = er.blank(d, angle)
            e = tape[d:, 0]
            h = tape[d - 1 : d + 1, 1]
            assert not np.any(tape[:d, 0]) and not np.any(tape[: d - 1, 1])
            same = np.cos(angle) * np.exp(-1j * angle)
            swap = 1 - same
            ratio = 2 * same * (swap + d * same)
            assert abs(e[1] / e[0] - ratio) < 1e-13
            assert abs(h[1] / h[0] - ratio + 2 * (swap**2 + same**2)) < 1e-13
            got = er.infer(e * np.array([1j, 1]) * 2, h * np.exp([1j, 3j]) / 4)
            np.testing.assert_allclose(got, [np.cos(angle) ** 2, d], atol=1e-12, rtol=0)
            echo = er.tagged(d, angle)
            assert abs(echo[:-2]).max() < 1e-14
            np.testing.assert_allclose(
                echo[-2:], [e[0] ** 2, 2 * e[0] * e[1]], atol=2e-14, rtol=0
            )


def test_two_marks_with_spectators():
    n = 8
    edges = [(j, j + 1) for p in (0, 1) for j in range(p, n - 1, 2)]
    rng = np.random.default_rng(317)
    v = rng.normal(size=(n, 3)) + 1j * rng.normal(size=(n, 3))
    w = rng.normal(size=(n, n, 3, 2)) + 1j * rng.normal(size=(n, n, 3, 2))
    w[np.diag_indices(n)] = 0
    for phase in (0, 1):
        vv, ww = er.visit(v, w, phase)
        for marked in (False, True):
            labels = dict.fromkeys(range(n), 1)
            labels[2] = 2
            if marked:
                labels[4] = 3
            sector = Sector(edges, labels, [0] * len(edges))
            idx = tuple(
                np.array([z.index(j) for z in sector.words])
                for j in ((3, 2) if marked else (2,))
            )
            x = (w if marked else v)[idx]
            for link in sector.layers[phase]:
                x = (1 - 1j) / 2 * x + (1 + 1j) / 2 * x[sector.swaps[link]]
            np.testing.assert_allclose(
                (ww if marked else vv)[idx], x, rtol=0, atol=4e-15
            )
        v, w = vv, ww


def test_live_reciprocity_and_errors():
    out = er.report()
    assert out == json.loads(er.OUT.read_text())
    held = out["held_outer"]
    assert held["candidates"] == [5, 1] and held["echo_front"] == 10
    a, b = [complex(*p) for p in held["echo_first_two"]]
    assert abs(b / a - 2 * (1 - 5j)) < 1e-6
    assert abs(er.tagged(1, stop=11)[2]) > 0.1
    ranges = {}
    for name, row in out.items():
        if not name.startswith("live"):
            continue
        e, d = (np.array([complex(*p) for p in row[j]]) for j in ("E", "D"))
        length = round(row["cos2_and_distance"][1])
        if length == 2:
            ranges[name] = er.enclosure(e, d)
            assert ranges[name][1] < 1.999
        ref = er.blank(length)
        t = 1e-5
        h = ref[-2:, 0]
        k = ref[-3:-1, 1]
        exposed = er.infer(h + t * (e - h), k + t * (d - k))
        np.testing.assert_allclose(
            (np.array(exposed) - [0.5, length]) / t,
            row["slope_at_blank"],
            rtol=0,
            atol=3e-8,
        )
    assert ranges["live_E_AB"][1] < ranges["live_E_BA"][0]
    assert ranges["live_D_BA"][1] < ranges["live_D_AB"][0]
    x, y, z = out["D_offset_gain_triangle"]
    assert x < -0.00017 and y < -0.00023 and z < -0.008


def test_clock_controls_and_resolution():
    # A larger middle delay can make each direction disagree while passing its cycle.
    skew = np.array([2, 1, -3])
    length = np.array([2, 3, 5])
    assert er.cycle(length + skew, length - skew)[::2] == (0, 0)
    gain = skew * length
    assert er.cycle(length + gain, length - gain)[1:] == (0, 0)
    errors = [
        (1 + abs(2 - d) / d)
        * (1 + d * d)
        / 2
        * np.sqrt(2)
        * 2**d
        * (1 + 1 / np.sqrt(1 + d * d))
        * 1e-8
        for d in length
    ]
    assert 2 * sum(errors) < 3e-5
