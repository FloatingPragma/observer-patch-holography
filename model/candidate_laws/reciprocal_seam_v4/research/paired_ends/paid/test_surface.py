"""Check the first arrivals, the curvature ambiguity and both boundary reconstructions."""

from copy import deepcopy
from math import exp, log, pi, sin, sqrt

import numpy as np
import pytest
from scipy.optimize import brentq

from . import interior, relay as r, surface as s


def directions():
    _, ports = r.registration()
    p = r.ruler.COLOUR
    return {"G": np.zeros((3, 3), complex),
            **{a: p[n]-p[n].conj() for a, n in ports.items()}}


def test_paths_by_uniform_bystanders_and_booked_calibration():
    # A first response on these paths sees one live input per encounter.
    # An independent scalar propagation keeps all branches until reception.
    layers, ports = r.registration()
    assert layers == [["DG"], ["GH"], ["BC", "GI"], ["CD", "BF"], ["DE", "AB"]]
    assert ports == dict(D=8, H=0, I=2, C=3, E=1, F=10)
    p = r.ruler.COLOUR
    for a, b in ("CH", "EI", "FD"):
        assert r.reg.PAIR[ports[a]] == ports[b]
        assert np.allclose(p[ports[a]], p[ports[b]].conj()) == (a != "F")
    np.testing.assert_allclose(p[11], p[8].conj(), atol=1e-14)
    for angle in (pi/4, pi/6):
        move = sin(angle)**2
        for a, b in r.PAIRS:
            stop, path = r.first_path(layers, a, b)
            weight = dict.fromkeys(r.ADDRESSES, 0.)
            weight[a] = 1.
            for layer in (layers*3)[:stop]:
                assert weight[b] == 0.
                for i, j in layer:
                    change = move*(weight[i]-weight[j])
                    weight[i] -= change
                    weight[j] += change
            assert weight[b] > 0
            raw = r.frequencies(path, r.ruler.turns(ports, 0), a, b, angle)
            assert raw[0]-raw[1] == pytest.approx(weight[b], abs=2e-14)
    with pytest.raises(ValueError, match="joint"):
        r.first_path([["GD"], ["GD"], ["DH"]], "G", "H")


def test_four_holders_by_full_guide_and_sphere():
    layers, ports = r.registration()
    for a, b in s.FIRST:
        _, path = r.first_path(layers, a, b)
        for t in (0., pi/2, pi):
            turns = r.ruler.turns(ports, t)
            original = r.ruler.frequencies(r.ruler.invariant(1/3), a, b, turns)
            np.testing.assert_allclose(r.frequencies(path, turns, a, b, pi/4),
                                       original, atol=1e-14, rtol=0)
    # Construct the spherical alternative explicitly in ambient coordinates.
    length = sqrt(2+2/sqrt(5))
    k = brentq(lambda x: sin(length*x/2)-sqrt(3)*sin(x)/2, .61, .62)
    circle = 2*pi*np.arange(3)/3
    tips = np.column_stack((sin(k)*np.cos(circle), sin(k)*np.sin(circle),
                            np.full(3, np.cos(k))))
    np.testing.assert_allclose(np.arccos(tips[:, 2])/k, 1, atol=1e-13)
    np.testing.assert_allclose(np.arccos((tips @ tips.T)[np.triu_indices(3, 1)])/k,
                               length, rtol=0, atol=1e-13)
    assert 2*1.04*1.69 > 2.01*1.72
    assert 1.72 < sqrt(3)
    assert (1.72/1.69)*exp(.015*log(2)/.135) < sqrt(2)


def test_full_embedding_two_gluings_and_falsifiers():
    axes = directions()
    true = {a+b: np.linalg.norm(axes[a]-axes[b])**2/2 for a, b in r.PAIRS}
    truth = (1+1/sqrt(5))*sqrt(1-2/sqrt(5))/6
    panels = s.replay()
    for label, panel in panels.items():
        assert panel["matches"] == ["same"]
        for interval in (panel["first_volume"], panel["second_volume"]):
            assert interval[0] < truth < interval[1]
        assert panel["compatible_volumes"]
        if label == "reversed":
            assert panel["misses"] == ["DC", "DF", "HC", "IC", "CE", "CF"]
            assert not panel["excludes_plane"]
            continue
        assert panel["misses"] == ["DF"]
        assert panel["excludes_plane"]
        for pair, (lo, hi) in panel["squared"].items():
            assert lo < true[pair] < hi
        a, b = panel["alternatives"]["opposite"]
        assert a < 4 < b
        assert panel["alternatives"]["same"][1] < a
        centre, _ = s.matrix({k: np.full(2, v) for k, v in true.items()}, "DHICEF")
        eig = np.linalg.eigvalsh(centre)
        assert np.max(abs(eig[:3])) < 1e-13 < eig[3]


def test_can_the_other_side_win_with_identical_face_lengths():
    axes = directions()
    for flip in (False, True):
        if flip:
            axes["F"] = -axes["D"]
        sq = {a+b: np.full(2, np.linalg.norm(axes[a]-axes[b])**2/2) for a, b in r.PAIRS}
        training = {pair: sq[pair] for pair in (*s.FIRST, "GF", "HF", "IF")}
        if flip:
            for k in training:
                np.testing.assert_allclose(training[k], original[k], atol=1e-14, rtol=0)
        else:
            original = training
        a, b = s.folds(training)["opposite" if flip else "same"]
        assert a < sq["DF"][0] < b
        with pytest.raises(ValueError):
            s.folds(sq)
        with pytest.raises(ValueError):
            s.predict(training)


def test_missing_records_and_unresolved_references():
    trial = r.survey(np.random.default_rng(r.SEED))
    bad = deepcopy(trial)
    bad["HF"]["stop"] -= 1
    with pytest.raises(ValueError, match="stop"):
        s.analyse(bad)
    bad = deepcopy(trial)
    bad["CF"]["counts"][1][-1] -= 1
    with pytest.raises(ValueError, match="every"):
        s.analyse(bad)
    bad = deepcopy(trial)
    bad["CF"]["counts"][0] = [0, 0, r.TRIALS]
    with pytest.raises(ValueError, match="reference"):
        s.analyse(bad)
    lengths = s.analyse(trial)["squared"]
    lengths["GC"] = np.array([.96, 1.04])
    assert not s.excludes_plane(lengths)
    lengths["GH"] = np.array([0., 2.])
    with pytest.raises(ValueError, match="volume"):
        s.volume(lengths, "DHI")


def test_two_panels_decode_and_holdout():
    result = interior.replay(raw=True)
    assert result["hits"].all()
    target = np.arange(1, 5)/10
    for item in ("left", "right"):
        fit = result[item]
        assert fit["least_singular"] > .24
        assert np.all(abs(fit["weights"]-target) < fit["errors"])
        assert np.max(fit["errors"]) < .0005
    # Independent formula from the axes. Mean squared distance differs
    # from the squared distance to the barycentre by the signal variance.
    axes = directions()
    centre = sum(w*axes[i] for i, w in zip(interior.VERTICES, target, strict=True))
    penalty = 1-np.linalg.norm(centre)**2/2
    assert penalty > .5
    for i, tip in enumerate("CEF"):
        d = np.linalg.norm(axes[tip]-centre)**2/2
        for field in ("observed", "prediction"):
            lo, hi = result[field][i]
            assert d < lo < d+penalty < hi
    # The complete records contain another observable.
    for pairs in result["opposite_mixtures"]:
        assert all(lo < 2 < hi for lo, hi in pairs)
    np.testing.assert_allclose(result["quarter_at_H"], [1/12, 1/60],
                               atol=interior.ERROR, rtol=0)


def test_decoder_needs_a_full_rank_table_and_rejects_an_outside_point():
    mixed = np.zeros((3, 2))
    with pytest.raises(ValueError, match="dimension"):
        interior.decode(np.ones((3, 4, 2)), mixed)
    columns = np.column_stack((np.eye(3), np.zeros(3)))
    with pytest.raises(ValueError, match="Outside"):
        interior.decode(np.stack((columns, columns), axis=2), np.ones((3, 2)))
