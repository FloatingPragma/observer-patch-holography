"""Independent two-step recurrence, exterior completions and phase controls."""

from cmath import exp, phase
from fractions import Fraction as F
import json
from math import acos, pi

import pytest

from . import read


def matrix_stepper(p, split):
    """Difference equation of the detector electric readings on a test exterior."""
    corners = p["corners"].copy()
    outside = len(corners)
    pairs = []
    for i, (a, b) in enumerate(zip(p["left"], p["right"], strict=True)):
        if b < 0:
            b = outside if not split else outside + i % 2
        pairs.append((a, b))
    corners += [sum(j == b for _, b in pairs) for j in range(outside, outside+1+int(split))]

    def wave(e, prev):
        circ = [F(0)]*len(corners)
        for y, (a, b) in zip(e, pairs, strict=True):
            circ[a] += y
            circ[b] -= y
        force = [2*x/(3*n) for x, n in zip(circ, corners, strict=True)]
        return [2*y-v-force[a]+force[b] for y, v, (a, b) in zip(e, prev, pairs, strict=True)]

    return wave


def propagate(wave, e, steps):
    prev = e[:]
    rows = [e]
    for _ in range(steps):
        e, prev = wave(e, prev), e
        rows.append(e)
    return rows


@pytest.mark.parametrize("split", [False, True])
def test_completions(split):
    p, labels, internal = read.direction.prepare()
    saved = json.loads((read.HERE/"record.json").read_bytes())
    assert read.record() == saved
    wave = matrix_stepper(p, split)
    # Test every single interior edge as a signed unit basis vector.
    for tap in internal:
        e = [F(i == tap) for i in range(len(p["taps"]))]
        rows = propagate(wave, e, 4)
        near = [y[37] for y in rows]
        far = [y[68] for y in rows]
        i = read.onset(near)
        assert read.onset(far) == i+1
        assert far[i+1] == -F(5, 18)*near[i]
        assert far[i+2]/far[i+1] - near[i+1]/near[i] == F(23, 15)
    records = {}
    for name, launch in [("six", (6,)), ("seven", (7,)), ("both", (6, 7))]:
        rows = propagate(wave, read.direction.launch(p, labels, launch), 11)
        records[name] = rows
        for key, tap in [("near", 37), ("far", 68)]:
            for i, value in enumerate(saved["pulses"][name][key]):
                assert rows[i][tap] == F(value)
        i = saved["pulses"][name]["predicted_count"]
        u, v, x, y = rows[i-1][37], rows[i][37], rows[i][68], rows[i+1][68]
        eps = F(1, 20000)
        assert eps*sum(map(abs, (u, v, x, y))) + 2*eps**2 < abs(u*y-v*x)
        assert min(abs(u), abs(x)) > 2*eps
    for t in range(1, 11):
        for j, (a, b) in enumerate(zip(p["left"], p["right"], strict=True)):
            if not {a, b}.intersection((0, 1, 3)):
                q = sum(k*records["six"][t+lapse][j] for k, lapse in [(9, -1), (-11, 0), (9, 1)])
                assert 4*records["seven"][t][j] == -3*q
    # The rule fails on the first relay, which directly touches the inside.
    y = [v[23] for v in records["six"]]
    assert read.shifted(y, 1) != records["seven"][1][23]


def test_live_relay_and_phase():
    p, labels, _ = read.direction.prepare()
    wave = matrix_stepper(p, True)
    e = read.direction.launch(p, labels, (6,))
    reply = read.direction.launch(p, labels, (37,))
    blank = propagate(wave, e, 4)
    # Insert the reply into the field while retaining its accumulated magnetic flux.
    post = [x+y for x, y in zip(blank[2], reply, strict=True)]
    prev = [x+y for x, y in zip(blank[1], reply, strict=True)]
    late = wave(post, prev)
    assert late[6] == blank[3][6]
    assert wave(late, post)[6]-blank[4][6] == -F(1, 513)

    def contrast(start):
        angles = (0, pi/2, pi, 3*pi/2)
        visibility = .91
        transfer = float(-F(1, 1539))
        prob = [(1 - visibility*exp(-1j*((6*start+9)/108+angle)).real)/2 for angle in angles]
        return 3*transfer*complex(prob[0]-prob[2], prob[1]-prob[3])/2

    for background in [-42, -.32, 1, 17]:
        assert phase(contrast(background+float(blank[2][37])) / contrast(background)) == pytest.approx(
            -2/13851, abs=1e-14
        )


def test_phases():
    receipt = read.record()
    for key in ("near", "far"):
        x, y = ([float(F(v)) for v in receipt["pulses"][j][key]] for j in ("six", "seven"))
        for row in receipt["finite_phases"][key]:
            z = exp(1j*acos(float(F(row["cosine"]))))
            a, b = (sum(seq[n]*z**n for n in [1, 2, 3]) for seq in (x, y))
            assert abs((b/a).imag) > .01
            endpoints = x[0]*z - x[1] - x[3]*z**4 + x[4]*z**3
            assert (b+6.75*endpoints)/a == pytest.approx(float(F(row["adjusted_ratio"])))
