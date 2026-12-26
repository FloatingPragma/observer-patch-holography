"""Audit the endpoint scores, the adaptive alternative and the compensated count."""

from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import pytest

from ...janus import network
from ..exact import Q
from . import elapsed, law, stopping


def data(name):
    return json.loads(Path(__file__).with_name(name+".json").read_text(encoding="utf-8"))


def test_books():
    assert stopping.collect() == (data("elapsed"), data("stopping"))


def test_registered_intervals():
    mu = sum(abs(elapsed.component(p)) for p in network.ports)/12
    rate = elapsed.RATE
    assert rate**2 == pytest.approx(rate/2+1/6)
    book = data("elapsed")
    n, = {sum(row[0]) for row in book["rows"]}
    assert n == 22894
    readings = [elapsed.means(row) for row in book["rows"]]
    forecast = [(mu*rate**(h-1), .5**(h-1)) for h in elapsed.LENGTHS]
    assert book["transfers"] == list(elapsed.LENGTHS)
    for line in (readings, forecast):
        line.append(elapsed.mixture(line[0], line[3]))
    w = sqrt(2*log(400)/n)

    def fits(means, predicted):
        return abs(means[0]-predicted[0]) <= w and abs(means[1]-predicted[1]) <= 1.5*w

    for a, b in zip(readings, forecast, strict=True):
        assert fits(a, b)
    assert forecast[-1][0] == pytest.approx(forecast[2][0])
    assert readings[-1][1]-readings[2][1] > 3*w
    # Second score excludes every smaller or larger deterministic count.
    lo, hi = readings[2][1]-1.5*w, readings[2][1]+1.5*w
    assert 1/16 < lo < 1/8 < hi < 1/4
    # Finite resolution still allows a mixture with zero mass on four.
    assert fits(readings[2], (.45*mu*rate**2+.55*mu*rate**4, .45/4+.55/16))


def test_endpoint_calibration():
    # Held sharp sources come from an opening weak answer on 1, selecting
    # the next type by a fair pulse independent of the product.
    for p in network.ports:
        x = stopping.component(p)
        assert abs(x) <= Q(3)/5
        sharp = sum(law.inner(law.direction(p), law.direction(q))*stopping.component(q)
                    for q in network.ports)/12
        assert sharp == x/3
        assert stopping.weak(p, 0) == 0
        for k in range(-10, 11):
            a = stopping.advance(p, k)
            assert a == law.inner(law.M, law.responses(p, True, k))
            increment = sum((1+i*a)*(stopping.weak(p, k+i)-1)/4 for i in (-1, 1))
            assert increment == stopping.weak(p, k)+1


def test_selecting_the_delay_preserves_zero_mean():
    for p in network.ports:
        submass = Q()
        mean = [Q()]*6
        for q in network.ports:
            x = stopping.tilt(p, q)
            assert abs(x) < 1
            keep = stopping.fraction(p, q, False)
            assert 0 < keep <= 1
            assert stopping.fraction(p, q, True) == keep/2
            assert (1+x)*keep == 1-abs(x)
            submass += (1+x)*keep/12
            for j, v in enumerate(law.direction(q)):
                mean[j] += (1+x)*keep*v
        assert all(m == 0 for m in mean)
        assert submass >= 1-(1+5*law.G)/6
    assert 0 < stopping.prediction() < Q(3)/8


def test_support_and_variance_bounds():
    for p, side in product(network.ports, (-1, 1)):
        for k in range(4):
            assert 0 <= stopping.weak(p, k*side) < 143
        a = (1+side*stopping.advance(p, side))/2
        b = (1+side*stopping.advance(p, 2*side))/2
        assert a*b > Q(13)/100
        assert stopping.weak(p, 3*side) == 3+Q(18)/(a*b)
    assert 3/8*(2/3*(8.5+81/.13)+8/3) < 160


def test_adaptive_readings():
    row = data("stopping")
    n = sum(v for a, _, _, v in row["bins"] if a == 0)
    assert n == 22894 and all(k <= 3 for _, _, k, _ in row["bins"])
    first = data("elapsed")
    assert row["sha256"] == first["sha256"]
    late = sum(v for a, _, _, v in row["bins"] if a == 1)
    assert late == sum(first["rows"][0][0][2:]) == 11533
    p, before, change, w, sharp, other = [(a+sqrt(5)*b)/d/n for a, b, d in row["sums"]]
    alpha = stopping.prediction()
    assert alpha == Q(345, -37)/1200
    target = float(alpha.a)+sqrt(5)*float(alpha.b)
    factor = sqrt(log(200)/(2*n))
    assert abs(p-target) <= factor
    assert abs(w+sharp/elapsed.RATE) <= 4*factor
    assert abs(other) <= 6*factor

    def radius(variance):
        c = 144*log(200)/(3*n)
        return c+sqrt(c*c+2*variance*log(200)/n)

    assert abs(before-3) <= radius(576)
    assert abs(change-2*target) <= radius(160) < change
