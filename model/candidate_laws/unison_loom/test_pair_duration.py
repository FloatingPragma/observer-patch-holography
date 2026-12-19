"""Independent relay and two-clock controls on the four delivered openings."""

from itertools import product
import json
from math import acosh, log, pi

import numpy as np
import pytest

from ..chime import sphere
from ..unison import versions
from ..unison.candidate import appointments
from . import pair_duration as pair, relay_words as rw
from .remote_trips import HERE, KEYS, Visits


def relay(stock, peers, rounds):
    """Run all three incoming words without taking shortest paths."""
    words = (stock == 0).astype(np.uint8) + 2*(stock == 2).astype(np.uint8)
    changed = np.zeros_like(stock, bool)
    for _ in range(rounds):
        incoming = words[:, peers]
        changed |= (incoming != incoming[:1]).any(axis=2)
        words |= np.bitwise_or.reduce(incoming, axis=2)
    assert np.all(words == 3)
    return changed


@pytest.mark.parametrize("key", KEYS)
def test_incoming_words(key):
    info, tape, *_ = pair.cc.packet(key)
    b = Visits(key, reverse=True)
    spec = json.loads((HERE/"relay_cuts.json").read_bytes())[key]
    hops, dist, fixed, uniform = rw.certified(info, b, spec)
    expected = json.loads((HERE/"pair_duration.json").read_bytes())["runs"][key]
    assert pair.digest(fixed) == expected["fixed_sha256"]
    assert pair.digest(uniform) == expected["uniform_sha256"]
    with pytest.raises(ValueError, match="missing kind"):
        rw.certified(info, b, [row for row in spec if row[1] == 1])
    with pytest.raises(ValueError, match="unverified radius"):
        j, s, r, k, bits = spec[0]
        rw.certified(info, b, [[j, s, r, k+1, bits]])

    # Apply the choices directly to parallel disjoint layers in the other order.
    peers = np.array(info["neighbors"])
    sites, contacts, ids, *_ = appointments(info)
    layers = sphere._layers(contacts, sites, True)
    flips, rows = rw.reversals(info, b)
    votes = np.tile(tape["lo"][0] > tape["hi"][0], (len(flips)+1, 1))
    votes[np.arange(1, len(flips)+1), np.array(b.edge)[flips]] ^= True
    stock = np.tile(info["initial_loads"], (len(votes), 1))
    for ix, a, c, *_ in layers:
        total = stock[:, a]+stock[:, c]
        stock[:, a] = (total+votes[:, ids[ix]])//2
        stock[:, c] = total-stock[:, a]
    np.testing.assert_array_equal(stock[0], b.ends[0])
    np.testing.assert_array_equal(stock[1:], rows)
    changed = relay(stock, peers, int(hops.max()))[1:]
    a, c = np.array(b.pair)[flips].T
    for home in (a, c):
        assert not np.any(changed & (fixed | uniform)[:, home].T)
    ctl = expected["controls"]
    assert changed.sum() == ctl["changed"]
    far = np.minimum(dist[:, a], dist[:, c]).T > 2
    assert (changed & far).sum() == ctl["beyond_two"] > 0
    hit = ctl["example"]
    ix = list(np.array(b.edge)[flips]).index(hit["seam"])
    assert changed[ix, hit["listener"]]
    assert np.all(np.isin(pair.witnesses(fixed, dist), pair.WITNESSES))


@pytest.mark.parametrize("key", KEYS)
def test_invisible_common_sign(key):
    info, tape, signs, *_ = pair.cc.packet(key)
    lo, hi = tape["lo"][0], tape["hi"][0]
    codes = sphere._codes(info)[:, :3]
    book = Visits(key)
    def commitment(left, right):
        writer = versions.Versions(info, info["stop_flags"][0], signs)
        writer.repair(codes, left, right, tape["rate"][0], tape["close"][0],
                      info["stop_flags"][1])
        return writer.root
    before = commitment(lo, hi)
    for seam, (a, b) in zip(book.edge, book.pair, strict=True):
        left, right = lo.copy(), hi.copy()
        left[seam], right[seam] = -hi[seam], -lo[seam]
        assert (left[seam]+right[seam])*(lo[seam]+hi[seam]) < 0
        np.testing.assert_array_equal(left-right, lo-hi)
        touched = (commitment(left, right) != before).any(axis=1)
        assert set(np.flatnonzero(touched)) == {a, b}


def test_endpoint_bound():
    # The proper length of the timelike geodesic between two events upper
    # bounds that of a causal curve. Evaluate its chord independently of z'.
    rng = np.random.default_rng(907)
    start, end = np.exp(rng.uniform(-4, 4, (2, 100000)))
    x = rng.uniform(-5., 5., (2, len(start)))
    ok = (start-end > abs(x[0]-x[1])) & (abs(x[0]) > abs(start-1))
    ok &= (abs(x[1]) > abs(end-1)) & (abs(x[1]) < 1+end)
    assert ok.sum() > 10
    z = 1+((start-end)**2-(x[0]-x[1])**2)/(2*start*end)
    assert np.all(z[ok] < 1+2/end[ok])
    assert np.any(z[ok] > 3)
    for ratio in np.geomspace(.01, 100, 31):
        a, b = [acosh(1+2*r)*log(3)/(2*pi) for r in (ratio, 1/ratio)]
        assert pair.partner_cap(a) == pytest.approx(b, abs=1.e-12)


def test_envelope_on_all_signs():
    # For each true admissible triple, sum the lower score over all eight
    # outcomes. The two outer vertices need not obey a constraint together.
    d = np.zeros(3, dtype=pair.cc.clock_fit.FIELDS+[("plus", bool)])
    d["age"], d["origin"] = 1, np.arange(3)
    d["offset"], d["cross"] = .5, [.4j, .42-.13j, -.47j]
    graph = np.abs(np.subtract.outer(d["origin"], d["origin"])) == 1
    theta = .53
    table = np.array(list(product([0, 1], repeat=3)), bool)
    logs = []
    for row in table:
        d["plus"] = row
        logs.append(pair.test_graph(d, graph, theta, step=.01)["log_e"])
        assert pair.test_graph(d, np.zeros_like(graph), theta, step=.01)["log_e"] <= 0
    for mid in np.linspace(.001, pi, 51):
        cap = min(pi, pair.partner_cap(mid))
        for phases in ([cap, -mid, -cap], [-cap, mid, cap], [0, -mid, .45*cap]):
            q = pair.cc.clock_fit.plus(d, np.asarray(phases))
            probabilities = np.where(table, q, 1-q).prod(axis=1)
            assert probabilities@np.exp(logs) <= 1+1.e-12


def test_results():
    doc = json.loads((HERE/"pair_duration.json").read_bytes())
    result = pair.run()
    assert result["manifest_sha256"] == doc["manifest_sha256"]
    assert result["phase"] == doc["phase"]
    for key, actual in result["runs"].items():
        expected = doc["runs"][key].copy()
        comparisons = expected.pop("scores")
        for name, row in actual.pop("scores").items():
            ref = comparisons[name]
            assert row["log_e"] == pytest.approx(ref["log_e"], abs=1.e-6)
            assert row["edges"] == ref["edges"]
            assert row["least_favorable"] == pytest.approx(ref["least_favorable"])
        assert actual == expected
    assert result["pair_totals"] == pytest.approx(doc["pair_totals"], abs=1.e-6)
    for name, row in result["central"].items():
        for k, v in row.items():
            assert v == pytest.approx(doc["central"][name][k], abs=1.e-6)
    assert result["pair_totals"]["fixed"] > log(20) > result["pair_totals"]["spare"]
    assert result["central"]["all_first"]["n"] == 623
