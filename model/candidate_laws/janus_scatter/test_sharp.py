"""A direction retained within a pair and an exact repeat across a contact."""

from itertools import product
import json
from math import cos, fsum, log, pi, sqrt

import numpy as np
import pytest

from . import law, reader, sharp, trial
from ..janus_turn.reader import dot


D = 1/sqrt(5)
A = (sqrt(5)-1)/8
PORTS = tuple(range(12))


def test_six_axis_bound_and_tight_example():
    m = np.array([1., 0, 0])
    ring = [np.array([D, -2*D*cos(2*pi*j/5), 2*D*np.sin(2*pi*j/5)]) for j in range(5)]
    axes = np.stack([m, *ring])
    gram = np.array([[1, A, 0], [A, 1-3*A/2, 0], [0, 0, 1+A/2]])
    assert np.linalg.eigvalsh(gram).min() > 0
    assert np.allclose((axes @ axes.T)**2, 0.8*np.eye(6)+0.2)
    for i, q in enumerate(ring):
        c = (5*(axes @ m)*(axes @ q)-D)/4
        assert np.allclose(axes.T @ np.diag(c) @ axes, (np.outer(m, q)+np.outer(q, m))/2)
        assert np.max(c) <= D+1e-14 and sum(c) == pytest.approx(D)
        assert q @ gram @ q == pytest.approx(1-2*A if i == 0 else 1)
    assert (1-(m @ gram @ ring[0])/D)/12 == pytest.approx(A/6)


def test_port_response_and_selection():
    for p, m in product(PORTS, repeat=2):
        x = dot(p, m)
        if abs(x) == 1:
            assert sharp.classify(p, m, m) is None
            continue
        scores = []
        # Average the actual conditional flag branches, independently
        # of the three-vector formula for the dipole.
        c = (1-D)/2
        for q in PORTS:
            side, angle = sharp.classify(p, m, q)
            weight = sharp.transverse(angle)
            if angle < 0:
                value = dot(m, q)
            else:
                value = dot(m, q)+c*c*cos(pi*angle/5)/(1+x)
            scores.append(value*weight)
            if side == -1 and angle == 5:
                assert dot(m, q) == pytest.approx(D)
                assert value == pytest.approx((1-2*A)*D)
        expected = A if x < 0 else (sqrt(5)-2)/4
        assert fsum(scores)/12 == pytest.approx(expected)


def test_repeated_axis_from_neighbour_book():
    for level in range(2):
        data = law.turn.record(level, law.settle(level, 32))
        near, books = data["near"], data["books"]
        count = 0
        for h, book in enumerate(books):
            # The reader needs only the author's book. Check the slot
            # independently against what the next author received.
            rows = iter(sharp.readings(near, h, book))
            for i, p in enumerate(reader.turn.inputs(near, h, book[1][1])):
                w = book[1][0]
                m, b = map(reader.turn.signed, w[1+2*i:3+2*i])
                if abs(dot(p, m)) == 1:
                    continue
                j = near[h][(i-w[0]) % 3]
                k = near[j].index(h)
                inputs = tuple(reader.turn.inputs(near, j, books[j][2][1]))
                assert inputs[k] == b
                reply = reader.turn.signed(books[j][2][0][1+2*k])
                _, _, repeat, error = next(rows)
                assert repeat == (abs(dot(reply, b)) == 1)
                assert not error
                count += repeat
            assert list(rows) == []
        assert count


def test_finite_bounds():
    series = json.loads((trial.HERE / "alignment.json").read_text())["runs"]
    rows = json.loads((trial.HERE / "sharp.json").read_text())
    assert [r["digest"] for r in rows] == [r["digest"] for r in series if r["rule"] == "scatter"]
    for row in rows:
        counts = row["counts"]
        negative, positive = sharp.report(counts)
        assert all(r["errors"] == r["reversal"] == 0 for r in (negative, positive))
        plus, minus = [sum(n for side, index, _, _, n in counts if side == -1 and index == k)
                       for k in (5, 0)]
        mu = 2*0.005**(1/negative["axial"])-1
        h = (plus-minus)/(plus+minus)+sqrt(2*log(200)/(plus+minus))
        eta = 1-0.005**(1/negative["repeats"])
        lower = (1-(mu*h+sqrt((1-mu**2)*(1-h**2)))/D)/12
        if row["level"]:
            assert eta < 0.00109 < 0.0031 < lower
        else:
            assert lower < 0


def test_cost_of_preserving_a_certain_answer():
    for p in PORTS:
        change = 0
        for m, q in product(PORTS, repeat=2):
            first = (1+dot(p, m))/12
            if not first:
                continue
            reset = dot(m, q)
            value = reset
            if abs(dot(p, m)) < 1 and abs(reset) < 1:
                c = (1-D)/2
                angle = sharp.classify(p, m, q)[1]
                value += c*c*cos(pi*angle/5)/(1+dot(p, m))
                if dot(p, m) < 0 and angle == 5:
                    assert (reset-value)/2 == pytest.approx(A*D)
            change += first*abs(value-reset)/24
        assert change == pytest.approx(1/(18*(1+sqrt(5))))


def test_same_oblique_request_before_and_after_a_certain_answer():
    rows = json.loads((trial.HERE / "sharp.json").read_text())
    for row in rows:
        counts = row["repeat"]
        assert counts["own_axis"][0] == 0
        gap, variance = 0, 0
        for sign, k in ((1, "delayed"), (-1, "immediate")):
            n = sum(counts[k])
            gap += sign*counts[k][1]/n
            variance += 1/n
        radius = sqrt(log(200)*variance/2)
        assert abs(gap-A*D) < radius
        if row["level"]:
            assert gap > radius
