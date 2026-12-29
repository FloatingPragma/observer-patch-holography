"""An opposing pair cancels both of these very different conditional rules."""

from itertools import product
from math import log, sqrt
import json
from pathlib import Path

from ..janus import network
from ..janus_balance import menu
from ..janus_balance.exact import Q
from . import law, twist


def rotate(n, y):
    # To rotate the response forward, use the inverse on each requested port.
    return tuple(
        law.inner(law.axis(twist.next_port(network.opp[n], i)), y) for i in menu.AXES
    )


def test_native_orientation():
    for n in network.ports:
        for i, j in product(network.ports, repeat=2):
            f = twist.next_port
            assert f(network.opp[n], f(n, i)) == i
            assert menu.dot(f(n, i), f(n, j)) == menu.dot(i, j)
            if i not in (n, network.opp[n]):
                assert menu.dot(f(n, i), i) == law.G


def test_reversal_does_not_decide_the_turn():
    for p, n in product(network.ports, repeat=2):
        y = rotate(n, law.update(law.axis(p), n, 1))
        assert rotate(network.opp[n], law.update(y, n, -1)) == law.axis(p)
        if menu.dot(n, p) != -law.G:
            continue
        means = [Q(), Q(), Q()]
        for i in network.ports:
            change = law.inner(y, law.axis(i))
            for j, u in enumerate(twist.projections(n, p, i)):
                means[j] += 3 * u * change / 12
        assert means == [0, twist.COS, 1 - twist.COS * twist.COS]


def test_hidden_detector():
    got = twist.survey()
    assert got == json.loads(
        Path(__file__).with_name("twist.json").read_text(encoding="utf-8")
    )

    def real(triple):
        a, b, d = triple
        return (a + sqrt(5) * b) / d

    u, v, w = map(real, got["means"])
    c = (sqrt(5) - 1) / 4
    s = sqrt(1 - c * c)
    r = 6 * sqrt(log(120) / (2 * got["count"]))
    assert max(abs(u), abs(v - 1), abs(w / s)) <= r
    assert v - r > c and w / s + r < s
