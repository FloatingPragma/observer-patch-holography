"""Independent release using the full word and transported link basis."""

import json
from itertools import product

import numpy as np
from flint import ctx
from scipy.linalg import expm

from . import transmission as t

law = t.law


def replay(label, source, initial_question=True, reverse=False):
    word = t.protocol(label)[source]
    edges = (*t.EDGES[:2], *t.EDGES[-1:0:-1][:2]) if reverse else t.EDGES
    f = law.Sector(edges, dict(enumerate(word)), [0] * 4)
    assert len(f.words) == 20 and f.layers == ((0,), (1,), (2, 3))
    assert f.exterior == (0, 0, 0, 0, law.Q[label])
    home = np.array([w.index(label) for w in f.words])
    inside = np.isin(home, [t.B, t.D])
    cut = np.array([e[1] for e in f.fluxes])
    assert np.array_equal(cut, -law.Q[label] * inside)
    first, cross, split = [expm(-1j * f._generator(layer)) for layer in f.layers]
    v = first @ f.launch()
    if initial_question:
        at_e = home == t.E
        v = np.stack((v * at_e, v * (1 - at_e)), axis=1)
    else:
        v = v[:, None]
    v = cross @ v
    first_hit = np.linalg.norm(v[inside]) ** 2
    incoming = first @ split @ v
    pre = np.array([np.linalg.norm(incoming[home == i]) ** 2 for i in range(5)])
    second = cross @ incoming
    counted = np.linalg.norm(second[inside]) ** 2
    # Reading AB immediately before its second activation erases cross terms
    # between its two flux sectors without changing the incident probabilities.
    blind = sum(
        np.linalg.norm((cross @ (incoming * col[:, None]))[inside]) ** 2
        for col in [inside, ~inside]
    )
    remote = np.linalg.norm((split @ second)[home == t.D]) ** 2
    return pre, first_hit, counted, blind, remote


def test_release():
    with ctx.workprec(192):
        for label, source, rev in product((1, 2, 3, 5), range(4), (False, True)):
            pre, early, hit, blind, _ = replay(label, source, reverse=rev)
            expected, first, erased, rate = t.coefficients(law.Q[label])
            assert np.max(abs(pre - list(map(float, expected)))) < 1e-13
            assert abs(early - float(first)) < 1e-13
            assert abs(hit - float(rate[source])) < 1e-13
            assert abs(blind - float(erased)) < 1e-13


def test_mark_and_remote_control():
    # No first question permits source-dependent incident intensity.
    p = [replay(1, k, False)[0][t.A] for k in range(4)]
    assert max(p) - min(p) > 0.13
    terminal = [replay(1, k)[-1] for k in range(4)]
    assert abs(np.mean(terminal[::2]) - 0.2997280663) < 1e-10
    assert abs(np.mean(terminal[1::2]) - 0.2607020087) < 1e-10


def test_two_pilot_inference():
    data = t.run()
    assert data == json.loads((t.HERE / "result.json").read_text())
    a = data["two_detector_comparison"]
    w = a["weight_positive_outside"]
    beta = a["conditional_ABCD"][0]
    slope = a["response_per_unit_x"]
    held = np.array([[replay(k, h)[2] for h in range(4)] for k in t.LABELS])
    for weights in [
        [0.12, 0.18, 0.59, 0.11],
        [0.3, 0.29, 0.41, 0],
        [0.15, 0.45, 0.2, 0.2],
    ]:
        x, y = held @ weights
        inferred = (w * (1 - x) + (1 - w) * y - beta) / slope
        assert abs(inferred - weights[1] - weights[3]) < 2e-10
