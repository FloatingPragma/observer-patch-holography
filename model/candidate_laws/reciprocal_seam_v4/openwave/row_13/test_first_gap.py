"""Test the earliest route against direct, unrestricted propagation."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import first_gap as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_receipt():
    check(m.read(), DATA)
    assert DATA["higher"]["rows"] == 384
    assert DATA["higher"]["lower_1e16"] > 4599 * 10**6
    assert min(b["lower_1e16"] for b in DATA["ladder"].values()) == 2300
    steps = list(DATA["ladder"].items())
    for (q, entry), (next_q, _) in zip(steps, steps[1:]):
        assert entry["ceiling_1e4"] >= int(next_q) * 10000 + 50
    assert steps[-1][1]["multiplier_1e12"] == 0
    assert DATA["rival"]["through_28"] < 1e-19
    assert DATA["rival"]["through_29"] > 2e-6


def test_path_and_analytic_bounds():
    # Independent bidirectional reach sets. Every intermediate pair is forced.
    def step(previous, t):
        out = set(previous)
        for k in DATA["layers"][t % 4]:
            out |= {
                tuple(sorted(k + 1 if j == k else k if j == k + 1 else j for j in pair))
                for pair in out
            }
        return out

    before = [{(0, 11)}]
    for t in range(12):
        before.append(step(before[-1], t))
    after = {(5, 6)}
    for t in reversed(range(13)):
        assert before[t] & after == {tuple(DATA["vacancy_route"][t])}
        if t:
            after = step(after, t - 1)
    x = (F(31416, 40000)) ** 2 + F(1, 64)
    p = (F(31415, 40000) * (1 - x / 6 + x**2 / 120 - x**3 / 5040)) ** 2
    assert p**10 > F(924, 10**6)
    assert DATA["gap"][1] < 1 / 1024


def test_full_propagation_and_rival():
    # Propagate two arbitrary coherent superpositions and the deliberately
    # tuned rival with all possible vacancy routes retained until the end.
    e = m.e
    _, v, neutral, cost, alt, six, h = m.propagate(
        DATA["layers"], m.path(DATA["layers"])
    )
    data, spaces, ids = e.m.sector(12)
    w, _, _, cuts = data
    start = np.flatnonzero((spaces == np.arange(1, 11)).all(1)).item()
    x = np.zeros((162, 3), complex)
    rng = np.random.default_rng(16212)
    x[:, 0] = six @ (rng.normal(size=6) + 1j * rng.normal(size=6))
    x[:, 1] = rng.normal(size=162) + 1j * rng.normal(size=162)
    for j, re, im in DATA["rival"]["coefficients"]:
        x[j, 2] = re + 1j * im
    x /= np.linalg.norm(x, axis=0)
    z = np.zeros((len(w), 5, 3), complex)
    z[ids[start].ravel(), 0, :] = x
    swaps, d = e.projection()
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    gates = [e.m.gate(k, data, turns) for k in range(11)]
    phase = np.exp(-1j * (cuts**2).sum(1) / 108)[:, None, None]
    for layer in DATA["layers"] * 3:
        z *= phase
        for k in layer:
            gates[k](z)
    pair = z[(w[:, 5] == 0) & (w[:, 6] == 0)]
    np.testing.assert_allclose(pair, v @ x, atol=2e-14, rtol=0)
    for q in (28, 29):
        last = pair[neutral & (cost <= q), :, 2] @ d
        assert np.linalg.norm(last) ** 2 == pytest.approx(
            DATA["rival"]["through_" + str(q)], abs=1e-18
        )
    # A possible split cost band missed by the tuned rival cannot
    # certify a uniform lower bound of the 29-detector size.
    with pytest.raises(np.linalg.LinAlgError):
        m.certify(alt[neutral & (cost <= 28)], h, 0, 0, 2000000000)


def test_same_six_and_price_reader():
    old = json.loads(Path(m.e.__file__).with_suffix(".json").read_bytes())
    stop = next(t for t in old["release"] if t["count"] == 12)
    assert old["layers"] == DATA["layers"]
    check(stop["gap"]["extremes"], DATA["gap"])
    assert max(old["blocked"][-1]["gap"]["extremes"]) == 0
    gram = m.e.certify(DATA["six_higher"]["trillionths"], 23500000)
    assert np.linalg.eigvalsh(gram)[0] > 2.39e-5
    assert 12 + 2 * 27 * 3.1415 > 46


def test_conserved_price_transfer():
    # On the actual split subspace S, the least coverage implied by E >= W P W*
    # is B B*, with B = S W P in the two detector bases.
    _, _, neutral, cost, alt, six, _ = m.propagate(
        DATA["layers"], m.path(DATA["layers"])
    )
    b = alt[neutral & (cost > 12)] @ six
    assert b.shape == (384, 6)
    gram = b.conj().T @ b
    p = np.linalg.eigvalsh(gram)[0]
    c, tol = 23e-6, 1e-8
    assert p > c
    rates = np.array(DATA["six_higher"]["trillionths"][:6]) / 1e12
    np.testing.assert_allclose(gram.diagonal(), rates, atol=5.1e-13, rtol=0)
    assert (rates - tol).sum() / len(b) > 2.69e-6
    assert np.sum(abs(b) ** 2, axis=1).max() >= rates.sum() / len(b)

    # Saturate both bounds in a plane using a conserved binary price.
    # Coordinates are taken at the stop, before and after the yes projection.
    delta = 1e-6

    def lower(prob):
        return max(0.0, np.sqrt(prob * (1 - delta)) - np.sqrt(delta * (1 - prob))) ** 2

    z = lower(p)
    assert z > lower(c) > 14.4e-6
    before = np.sqrt([1 - delta, delta])
    after = np.sqrt([z, 1 - z])
    assert before @ after == pytest.approx(np.sqrt(p), abs=1e-14)
    sigma = np.prod(before) + np.prod(after)
    assert abs(1 - delta - z) * np.sqrt(p) == pytest.approx(
        sigma * np.sqrt(1 - p), abs=1e-14
    )
